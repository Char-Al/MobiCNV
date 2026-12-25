#!/usr/bin/env python3
import argparse
import bisect
import os
import re
import sys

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


def read_gtf(path, feature, attribute):
    """Reads a GTF -> {chrom: (starts, [(gstart, gend, value)...], max_feature_len)}.

    GTF coordinates are 1-based inclusive, stored here as 0-based half-open
    like the BED. Features of another type and records without the attribute
    are skipped.
    """
    index = {}
    attr_re = re.compile(attribute + r' "([^"]+)"')
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9 or cols[2] != feature:
                continue
            match = attr_re.search(cols[8])
            if not match:
                continue
            chrom, start, end = cols[0], int(cols[3]) - 1, int(cols[4])
            index.setdefault(chrom, []).append((start, end, match.group(1)))
    indexed = {}
    for chrom, feats in index.items():
        feats.sort()
        max_len = max(gend - gstart for gstart, gend, _ in feats)
        indexed[chrom] = ([gstart for gstart, _, _ in feats], feats, max_len)
    if not indexed:
        sys.exit(f"No {feature} records with attribute {attribute} in {path}")
    return indexed


def annotate_regions(regions, gtf):
    """Replaces each region name with the comma-joined attribute values of the
    overlapping GTF features (chromosome prefix chr-alias tolerant). Regions
    without overlap keep their BED name."""
    annotated = []
    for (chrom, start, end, name) in regions:
        if chrom.startswith("chr"):
            chroms = [chrom, chrom[3:]]
        else:
            chroms = [chrom, "chr" + chrom]
        values = set()
        for key in chroms:
            entry = gtf.get(key)
            if not entry:
                continue
            starts, feats, max_len = entry
            lo = bisect.bisect_left(starts, start - max_len)
            hi = bisect.bisect_left(starts, end)
            for (gstart, gend, value) in feats[lo:hi]:
                if gstart < end and gend > start:
                    values.add(value)
        annotated.append((chrom, start, end, ",".join(sorted(values)) if values else name))
    return annotated


def coverage(path, bed_path, mapq, reference, regions):
    args = ["-Q", str(mapq)]
    if reference:
        args += ["--reference", reference]
    args += [bed_path, path]
    out = pysam.bedcov(*args)
    if isinstance(out, bytes):
        out = out.decode()
    lines = out.strip().split("\n")
    if len(lines) != len(regions):
        sys.exit(f"bedcov returned {len(lines)} lines for {len(regions)} BED regions, check {path}")
    sums = {}
    for region, line in zip(regions, lines):
        sums[region] = int(line.rsplit("\t", 1)[1])
    return sums


def build_parser():
    ap = argparse.ArgumentParser(description="Generate MobiCNV coverage TSV files from BAM/CRAM files")
    ap.add_argument("--bed", required=True, help="BED file")
    ap.add_argument("--bams-dir", required=True, help="bams/crams directory")
    ap.add_argument("--out-dir", default="cov", help="output dir (default: cov)")
    ap.add_argument("--mapq", type=int, default=30, help="MAPQ min (default 30)")
    ap.add_argument("--reference", help="FASTA (needed for cram files)")
    ap.add_argument("--gtf", help="GTF used to fill the Annotation column (comma-joined attribute values of overlapping features) instead of the BED name column; regions without overlap keep their BED name")
    ap.add_argument("--gtf-feature", default="exon", help="GTF feature type used for the annotation (default: exon)")
    ap.add_argument("--gtf-attribute", default="gene_name", help="GTF attribute used for the annotation (default: gene_name)")
    return ap


def main(argv=None):
    run(build_parser().parse_args(argv))


def run(args):
    if not os.path.isdir(args.bams_dir):
        sys.exit(f"Directory not found : {args.bams_dir}")
    os.makedirs(args.out_dir, exist_ok=True)

    regions = read_bed(args.bed)
    if args.gtf:
        gtf = read_gtf(args.gtf, args.gtf_feature, args.gtf_attribute)
        regions = annotate_regions(regions, gtf)
    fnames = [f for f in sorted(os.listdir(args.bams_dir))
              if f.lower().endswith((".bam", ".cram"))]
    if not fnames:
        sys.exit("No alignment files.")

    n_ok = n_skip = 0
    for fname in fnames:
        path = os.path.join(args.bams_dir, fname)
        sample = re.sub(r"\.(bam|cram)$", "", fname, flags=re.I)
        sample = re.sub(r"_S\d{1,2}$", "", sample)

        try:
            sums = coverage(path, args.bed, args.mapq, args.reference, regions)
        except Exception as exc:
            print(f"File ignored {fname} ({exc})")
            n_skip += 1
            continue

        lines = []
        for (chrom, start, end, name) in regions:
            mean = sums[(chrom, start, end, name)] / float(end - start)
            lines.append("\t".join([chrom, str(start), str(end), name, f"{mean:.2f}" , "+", "+"]))

        out = os.path.join(args.out_dir, f"{sample}_coverage.tsv")
        with open(out, "w") as fh:
            fh.write("\n".join(lines) + "\n")
        print(f"[pysam-bedcov] {out}")
        n_ok += 1


if __name__ == "__main__":
    main()