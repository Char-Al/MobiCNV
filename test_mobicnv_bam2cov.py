import importlib
import io
import os
import signal
import subprocess
import sys
import tempfile
import threading
import time
import unittest
from concurrent.futures import Future, ThreadPoolExecutor
from unittest.mock import patch


with patch.dict(sys.modules, {"pysam": unittest.mock.MagicMock()}):
    bam2cov = importlib.import_module("mobicnv_bam2cov")


class CoverageOutputTests(unittest.TestCase):
    def test_colliding_samples_run_in_order_and_other_samples_run_in_parallel(self):
        region = ("chr1", 0, 10, "target")
        first_started = threading.Event()
        other_started = threading.Event()
        calls = []
        timeouts = []
        groups = []

        class RecordingExecutor(ThreadPoolExecutor):
            def submit(self, fn, *args, **kwargs):
                groups.append(args[0])
                return super().submit(fn, *args, **kwargs)

        def coverage(path, bed_path, mapq, reference):
            name = os.path.basename(path)
            calls.append(name)
            if name == "sample.bam":
                first_started.set()
                if not other_started.wait(5):
                    timeouts.append(name)
            elif name == "other.bam":
                if not first_started.wait(5):
                    timeouts.append(name)
                other_started.set()
            return {region: 20 if name == "sample_S2.CRAM" else 10}

        with tempfile.TemporaryDirectory() as root:
            bams = os.path.join(root, "bams")
            out = os.path.join(root, "out")
            os.mkdir(bams)
            for name in ("sample.bam", "sample_S2.CRAM", "other.bam"):
                open(os.path.join(bams, name), "w").close()
            bed = os.path.join(root, "regions.bed")
            with open(bed, "w") as fh:
                fh.write("chr1\t0\t10\ttarget\n")
            argv = ["mobicnv_bam2cov.py", "--bed", bed, "--bams-dir", bams,
                    "--out-dir", out, "--jobs", "3"]
            with patch.object(sys, "argv", argv), \
                    patch.object(bam2cov, "coverage", side_effect=coverage), \
                    patch.object(bam2cov, "ProcessPoolExecutor", RecordingExecutor):
                bam2cov.main()
            with open(os.path.join(out, "sample_coverage.tsv")) as fh:
                self.assertEqual(fh.read(), "chr1\t0\t10\ttarget\t2.00\t+\t+\n")
            self.assertTrue(os.path.exists(os.path.join(out, "other_coverage.tsv")))
        self.assertEqual(timeouts, [])
        self.assertEqual(groups, [["other.bam"], ["sample.bam", "sample_S2.CRAM"]])
        self.assertLess(calls.index("sample.bam"), calls.index("sample_S2.CRAM"))

    def test_failed_input_does_not_prevent_later_matching_input(self):
        region = ("chr1", 0, 10, "target")

        def coverage(path, bed_path, mapq, reference):
            if path.endswith("sample.bam"):
                raise ValueError("invalid alignment")
            return {region: 20}

        for jobs in ("1", "2"):
            with self.subTest(jobs=jobs), tempfile.TemporaryDirectory() as root:
                bams = os.path.join(root, "bams")
                out = os.path.join(root, "out")
                os.mkdir(bams)
                for name in ("sample.bam", "sample_S2.cram"):
                    open(os.path.join(bams, name), "w").close()
                bed = os.path.join(root, "regions.bed")
                with open(bed, "w") as fh:
                    fh.write("chr1\t0\t10\ttarget\n")
                argv = ["mobicnv_bam2cov.py", "--bed", bed, "--bams-dir", bams,
                        "--out-dir", out, "--jobs", jobs]
                output = io.StringIO()
                with patch.object(sys, "argv", argv), \
                        patch.object(bam2cov, "coverage", side_effect=coverage), \
                        patch.object(bam2cov, "ProcessPoolExecutor", ThreadPoolExecutor), \
                        patch("sys.stdout", output):
                    bam2cov.main()
                with open(os.path.join(out, "sample_coverage.tsv")) as fh:
                    self.assertEqual(fh.read(), "chr1\t0\t10\ttarget\t2.00\t+\t+\n")
                self.assertIn("Done: 1 converted, 1 skipped", output.getvalue())

    def test_parallel_failure_retries_only_unhandled_inputs(self):
        class FailingExecutor:
            def __init__(self, max_workers):
                pass

            def __enter__(self):
                return self

            def __exit__(self, *args):
                pass

            def submit(self, fn, group, *args):
                future = Future()
                if group[0] == "a.bam":
                    future.set_result([(True, "converted a"), (False, "skipped a_S2")])
                elif group[0] == "b.bam":
                    future.set_exception(RuntimeError("worker failed"))
                else:
                    future.set_result([(True, "unhandled c")])
                return future

        with tempfile.TemporaryDirectory() as root:
            bams = os.path.join(root, "bams")
            os.mkdir(bams)
            for name in ("a.bam", "a_S2.bam", "b.bam", "c.bam"):
                open(os.path.join(bams, name), "w").close()
            bed = os.path.join(root, "regions.bed")
            with open(bed, "w") as fh:
                fh.write("chr1\t0\t10\ttarget\n")
            argv = ["mobicnv_bam2cov.py", "--bed", bed, "--bams-dir", bams,
                    "--out-dir", os.path.join(root, "out"), "--jobs", "2"]
            output = io.StringIO()
            with patch.object(sys, "argv", argv), \
                    patch.object(bam2cov, "ProcessPoolExecutor", FailingExecutor), \
                    patch.object(bam2cov, "as_completed", side_effect=lambda futures: iter(futures)), \
                    patch.object(bam2cov, "convert_one",
                                 side_effect=lambda fname, *args: (True, f"retried {fname}")) as convert, \
                    patch("sys.stdout", output):
                bam2cov.main()
            self.assertEqual([call.args[0] for call in convert.call_args_list], ["b.bam", "c.bam"])
            self.assertIn("Done: 3 converted, 1 skipped", output.getvalue())
            self.assertNotIn("unhandled c", output.getvalue())

    @unittest.skipUnless(os.name == "posix", "requires POSIX signals")
    def test_interrupt_stops_workers_and_queued_conversions(self):
        with tempfile.TemporaryDirectory() as root:
            bams = os.path.join(root, "bams")
            out = os.path.join(root, "out")
            os.mkdir(bams)
            for name in ("a.bam", "b.bam", "c.bam", "d.bam"):
                open(os.path.join(bams, name), "w").close()
            bed = os.path.join(root, "regions.bed")
            with open(bed, "w") as fh:
                fh.write("chr1\t0\t10\ttarget\n")
            code = """
import multiprocessing, os, sys, time
from unittest.mock import MagicMock
multiprocessing.set_start_method("fork")
sys.modules["pysam"] = MagicMock()
import mobicnv_bam2cov
root = sys.argv[1]
def coverage(path, bed_path, mapq, reference):
    with open(os.path.join(root, os.path.basename(path) + ".started"), "w") as fh:
        fh.write(str(os.getpid()))
    time.sleep(30)
    return {("chr1", 0, 10, "target"): 10}
mobicnv_bam2cov.coverage = coverage
sys.argv = ["mobicnv_bam2cov.py", "--bed", sys.argv[2], "--bams-dir", sys.argv[3],
            "--out-dir", sys.argv[4], "--jobs", "2"]
mobicnv_bam2cov.main()
"""
            process = subprocess.Popen([sys.executable, "-c", code, root, bed, bams, out],
                                       stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                                       start_new_session=True)
            try:
                deadline = time.monotonic() + 10
                while len([f for f in os.listdir(root) if f.endswith(".started")
                           and os.path.getsize(os.path.join(root, f))]) < 2:
                    if process.poll() is not None or time.monotonic() >= deadline:
                        self.fail("workers did not start")
                    time.sleep(0.01)
                started = [f for f in os.listdir(root) if f.endswith(".started")]
                pids = []
                for name in started:
                    with open(os.path.join(root, name)) as fh:
                        pids.append(int(fh.read()))
                os.killpg(process.pid, signal.SIGINT)
                stdout, stderr = process.communicate(timeout=5)
                self.assertEqual(process.returncode, 130, (stdout, stderr))
                self.assertEqual(sorted(started),
                                 sorted(f for f in os.listdir(root) if f.endswith(".started")))
                self.assertEqual(os.listdir(out), [])
                for pid in pids:
                    with self.assertRaises(ProcessLookupError):
                        os.kill(pid, 0)
            finally:
                if process.poll() is None:
                    os.killpg(process.pid, signal.SIGKILL)
                    process.communicate()


if __name__ == "__main__":
    unittest.main()
