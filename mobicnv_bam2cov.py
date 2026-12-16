#!/usr/bin/env python3
import argparse
import os
import re
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed

import pysam


def read_bed(path):
    regions = []
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 3:
                sys.exit(f"Error with bed with line: {line}")
            name = cols[3] if len(cols) > 3 else f"{cols[0]}_{cols[1]}-{cols[2]}"
            regions.append((cols[0], int(cols[1]), int(cols[2]), name))
    if not regions:
        sys.exit(f"Error with bed (empty or corrupted file): {path}")
    return regions


def coverage(path, bed_path, mapq, reference):
    args = ["-Q", str(mapq)]
    if reference:
        args += ["--reference", reference]
    args += [bed_path, path]
    out = pysam.bedcov(*args)
    if isinstance(out, bytes):
        out = out.decode()
    regions = read_bed(bed_path)
    sums = {}
    for region, line in zip(regions, out.strip().split("\n")):
        sums[region] = int(line.rsplit("\t", 1)[1])
    return sums


def sample_name(fname):
    sample = re.sub(r"\.(bam|cram)$", "", fname, flags=re.I)
    return sample.rsplit("_S", 1)[0] if "_S" in sample else sample


def convert_one(fname, bams_dir, out_dir, bed_path, mapq, reference, regions):
    path = os.path.join(bams_dir, fname)
    sample = sample_name(fname)

    try:
        sums = coverage(path, bed_path, mapq, reference)
    except Exception as exc:
        return False, f"File ignored {fname} ({exc})"

    lines = []
    for (chrom, start, end, name) in regions:
        mean = sums[(chrom, start, end, name)] / float(end - start)
        lines.append("\t".join([chrom, str(start), str(end), name, f"{mean:.2f}" , "+", "+"]))

    out = os.path.join(out_dir, f"{sample}_coverage.tsv")
    with open(out, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    return True, f"[pysam-bedcov] {out}"


def convert_group(fnames, bams_dir, out_dir, bed_path, mapq, reference, regions):
    return [convert_one(fname, bams_dir, out_dir, bed_path, mapq, reference, regions)
            for fname in fnames]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bed", required=True, help="BED file")
    ap.add_argument("--bams-dir", required=True, help="bams/crams directory")
    ap.add_argument("--out-dir", default="cov", help="output dir (default: cov)")
    ap.add_argument("--mapq", type=int, default=30, help="MAPQ min (default 30)")
    ap.add_argument("--reference", help="FASTA (needed for cram files)")
    ap.add_argument("--jobs", type=int, default=os.cpu_count(),
                    help="number of samples processed in parallel (default: all cores, 1 = sequential)")
    args = ap.parse_args()

    if not os.path.isdir(args.bams_dir):
        sys.exit(f"Directory not found : {args.bams_dir}")
    os.makedirs(args.out_dir, exist_ok=True)

    regions = read_bed(args.bed)
    fnames = [f for f in sorted(os.listdir(args.bams_dir))
              if f.lower().endswith((".bam", ".cram"))]
    if not fnames:
        sys.exit("No alignment files.")

    n_ok = n_skip = 0

    def handle(ok, msg):
        nonlocal n_ok, n_skip
        print(msg, flush=True)
        if ok:
            n_ok += 1
        else:
            n_skip += 1

    if args.jobs == 1 or len(fnames) == 1:
        for fname in fnames:
            handle(*convert_one(fname, args.bams_dir, args.out_dir,
                                args.bed, args.mapq, args.reference, regions))
    else:
        handled = set()
        try:
            groups = {}
            for fname in fnames:
                groups.setdefault(sample_name(fname), []).append(fname)
            with ProcessPoolExecutor(max_workers=args.jobs) as ex:
                futures = {}
                try:
                    for group in groups.values():
                        fut = ex.submit(convert_group, group, args.bams_dir, args.out_dir,
                                        args.bed, args.mapq, args.reference, regions)
                        futures[fut] = group
                    for fut in as_completed(futures):
                        for fname, result in zip(futures[fut], fut.result()):
                            handle(*result)
                            handled.add(fname)
                except KeyboardInterrupt:
                    for fut in futures:
                        fut.cancel()
                    # Python 3.9 has no public executor API to terminate active workers.
                    for process in list(ex._processes.values()):
                        try:
                            process.terminate()
                        except ProcessLookupError:
                            pass
                    raise
        except KeyboardInterrupt:
            sys.exit(130)
        except Exception as exc:
            print(f"Parallel execution failed ({exc}), running sequentially.", flush=True)
            for fname in fnames:
                if fname not in handled:
                    handle(*convert_one(fname, args.bams_dir, args.out_dir,
                                        args.bed, args.mapq, args.reference, regions))

    print(f"Done: {n_ok} converted, {n_skip} skipped", flush=True)


if __name__ == "__main__":
    main()
