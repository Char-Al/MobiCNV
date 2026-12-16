import importlib
import io
import os
import sys
import tempfile
import threading
import unittest
from concurrent.futures import ThreadPoolExecutor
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


if __name__ == "__main__":
    unittest.main()
