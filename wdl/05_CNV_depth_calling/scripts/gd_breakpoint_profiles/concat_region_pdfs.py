#!/usr/bin/env python3
"""Concatenate per-region profile PDFs into one PDF, in the order they are given.

Each shard of PlotRegionDepthProfiles writes a one-region PDF; this joins them back into the single
document the per-region scatter replaced. Pages are copied as they are, so the regions keep the page size
the plot script chose for them.
"""
import argparse
import sys

from pypdf import PdfWriter


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-i", "--input", required=True,
                    help="file listing the PDFs to join, one path per line, in output order")
    ap.add_argument("-o", "--output", required=True, help="merged PDF")
    args = ap.parse_args()

    paths = [line.strip() for line in open(args.input) if line.strip()]
    if not paths:
        sys.exit("no PDFs listed in %s" % args.input)

    writer = PdfWriter()
    pages = 0
    for path in paths:
        writer.append(path)
        pages = len(writer.pages)
    with open(args.output, "wb") as out:
        writer.write(out)

    sys.stderr.write("%d PDFs, %d pages -> %s\n" % (len(paths), pages, args.output))


if __name__ == "__main__":
    main()
