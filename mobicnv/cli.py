"""Command line interface for MobiCNV."""
import argparse

from mobicnv import __version__
from mobicnv import bam2cov, core


def main():
    parser = argparse.ArgumentParser(
        prog="mobicnv",
        description="CNV analysis based on the depth of coverage for gene panels and exomes.")
    parser.add_argument("--version", action="version", version="%(prog)s " + __version__)
    sub = parser.add_subparsers(dest="command", metavar="{coverage,calling}", required=True)

    coverage = sub.add_parser("coverage", parents=[bam2cov.build_parser()], add_help=False,
                              description="Generate MobiCNV coverage TSV files from BAM/CRAM files")
    coverage.set_defaults(func=bam2cov.run)

    calling = sub.add_parser("calling", parents=[core.build_parser()], add_help=False,
                             description="Compute CNV predictions from coverage files")
    calling.set_defaults(func=core.run)

    args = parser.parse_args()
    args.func(args)
