#!/usr/bin/env python3
"""Paste per-sample binned mosdepth TSVs into one cohort matrix.

Each input is a binned depth file with a header and four columns:

    #Chr    Start   End     <sample>

as written by the BinSampleRegions task of CreateRegionDepthMatrix, by
region_cohort_bincov_from_mosdepth.py run one sample at a time, or by any binning that keeps the same grid.
All inputs must share the same bins, in the same order; the output is

    #Chr    Start   End     <sample1>       <sample2>       ...

with the samples in the order they were given, ready for plotting.

Files are merged a batch at a time, so neither the number of samples nor the number of bins is limited by the
open-file limit or by memory.
"""
import argparse
import gzip
import os
import sys
import tempfile


def open_text(path, mode="rt"):
    return gzip.open(path, mode) if path.endswith(".gz") else open(path, mode)


def read_list(path):
    """One path per line, or a TSV whose first column is the path; '#' lines skipped."""
    paths = []
    for line in open_text(path):
        line = line.strip()
        if line and not line.startswith("#"):
            paths.append(line.split("\t")[0])
    return paths


def merge(left, right_paths, out_path):
    """Write `left` (a matrix, or None for the first batch) with each right file's depth column appended."""
    rights = [open_text(p) for p in right_paths]
    try:
        headers = [next(h).rstrip("\n").split("\t") for h in rights]
        for path, header in zip(right_paths, headers):
            if len(header) != 4:
                sys.exit("%s: expected 4 columns, found %d" % (path, len(header)))
        left_fh = open_text(left) if left else None
        with open_text(out_path, "wt") as out:
            if left_fh:
                out.write(next(left_fh).rstrip("\n") + "\t" + "\t".join(h[3] for h in headers) + "\n")
            else:
                out.write("\t".join(headers[0][:3] + [h[3] for h in headers]) + "\n")
            n = 0
            while True:
                rows = [h.readline() for h in rights]
                done = [r == "" for r in rows]
                left_row = left_fh.readline() if left_fh else None
                if all(done) and (left_row is None or left_row == ""):
                    break
                if any(done) or (left_fh and left_row == ""):
                    sys.exit("inputs have different numbers of bins (first mismatch at data line %d)" % (n + 1))
                fields = [r.rstrip("\n").split("\t") for r in rows]
                coords = fields[0][:3]
                for path, f in zip(right_paths, fields):
                    if f[:3] != coords:
                        sys.exit("%s: bin %s differs from %s at data line %d"
                                 % (path, ":".join(f[:3]), ":".join(coords), n + 1))
                if left_fh:
                    stem = left_row.rstrip("\n").split("\t")
                    if stem[:3] != coords:
                        sys.exit("%s: bin %s differs from %s at data line %d"
                                 % (right_paths[0], ":".join(coords), ":".join(stem[:3]), n + 1))
                else:
                    stem = coords
                out.write("\t".join(stem + [f[3] for f in fields]) + "\n")
                n += 1
        if left_fh:
            left_fh.close()
        return n
    finally:
        for h in rights:
            h.close()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("columns", nargs="*", help="per-sample binned depth TSVs, in the order they should appear")
    ap.add_argument("--file-list", help="file of paths instead of (or in addition to) the positional ones: "
                                        "one per line, or a TSV whose first column is the path")
    ap.add_argument("--batch-size", type=int, default=200,
                    help="sample files merged per pass; keep well under the open-file limit [200]")
    ap.add_argument("-o", "--out", required=True, help="output matrix, gzipped if the name ends in .gz")
    args = ap.parse_args()

    paths = list(args.columns) + (read_list(args.file_list) if args.file_list else [])
    if not paths:
        ap.error("give at least one per-sample file, positionally or with --file-list")
    missing = [p for p in paths if not os.path.exists(p)]
    if missing:
        sys.exit("not found: %s" % ", ".join(missing[:5]))

    tmpdir = tempfile.mkdtemp(prefix="paste_binned_depth.", dir=os.path.dirname(os.path.abspath(args.out)))
    current, n_bins = None, 0
    try:
        batches = [paths[i:i + args.batch_size] for i in range(0, len(paths), args.batch_size)]
        for i, batch in enumerate(batches):
            target = args.out if i == len(batches) - 1 else os.path.join(tmpdir, "merged_%05d.tsv" % i)
            n_bins = merge(current, batch, target)
            if current and current.startswith(tmpdir):
                os.remove(current)
            current = target
    finally:
        if os.path.isdir(tmpdir) and not os.listdir(tmpdir):
            os.rmdir(tmpdir)

    sys.stderr.write("wrote %s: %d bins x %d samples\n" % (args.out, n_bins, len(paths)))


if __name__ == "__main__":
    main()
