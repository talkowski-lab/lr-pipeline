#!/usr/bin/env python3
"""Cohort binned-coverage matrix over a few regions, read straight from per-base mosdepth BEDs.

For every sample the per-base BED is sliced by tabix to each target region plus a flank (local paths or gs://
URIs, read remotely, nothing is downloaded), binned at --bin-size by taking the median depth per bin, and all
samples are pasted into one matrix:

    #Chr    Start   End     <sample1>       <sample2>       ...

Bins are anchored at multiples of --bin-size and coordinates are 0-based half-open, so the output has the same
grid and the same binning rule (median per bin) as the cohort matrix CreateCohortDepthFiles builds, and can be
used wherever that matrix is used. Bases not covered by a run in the per-base BED count as depth 0.
"""
import argparse
import csv
import gzip
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor


def refresh_token():
    out = subprocess.run(["gcloud", "auth", "print-access-token"], capture_output=True, text=True, check=True)
    os.environ["GCS_OAUTH_TOKEN"] = out.stdout.strip()


def tabix(path, region, workdir, tries=3):
    """Slice `region` out of `path` (local or gs://). Remote index caching is kept inside workdir."""
    for attempt in range(tries):
        if path.startswith("gs://") and (attempt > 0 or "GCS_OAUTH_TOKEN" not in os.environ):
            refresh_token()
        run = subprocess.run(["tabix", path, region], capture_output=True, text=True, cwd=workdir)
        if run.returncode == 0:
            return run.stdout
    sys.exit("tabix failed on %s %s: %s" % (path, region, run.stderr.strip()))


def weighted_median(pairs, total):
    """Median of a stretch of `total` bases given as (depth, number of bases) runs; the rest count as 0."""
    seen_bases = sum(n for _, n in pairs)
    if seen_bases < total:
        pairs = pairs + [(0.0, total - seen_bases)]
    pairs.sort()
    half = total / 2.0
    seen = 0
    for depth, n in pairs:
        seen += n
        if seen >= half:
            return depth
    return pairs[-1][0]


def read_regions(path, flank, bin_size):
    """Target windows, flanked, snapped out to bin boundaries and merged where they overlap."""
    windows = []
    with open(path) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 3 or not f[1].strip().lstrip("-").isdigit():
                continue
            chrom, start, end = f[0], int(f[1]), int(f[2])
            start = max(0, (start - flank) // bin_size * bin_size)
            end = -(-(end + flank) // bin_size) * bin_size
            windows.append((chrom, start, end))
    if not windows:
        sys.exit("no regions read from " + path)
    windows.sort()
    merged = [list(windows[0])]
    for chrom, start, end in windows[1:]:
        last = merged[-1]
        if chrom == last[0] and start <= last[2]:
            last[2] = max(last[2], end)
        else:
            merged.append([chrom, start, end])
    return [tuple(w) for w in merged]


def source(row):
    """The path tabix is given: htslib's path##idx##index form when the manifest names an index."""
    if row.get("index"):
        return row["per_base_bed"] + "##idx##" + row["index"]
    return row["per_base_bed"]


def bin_sample(path, windows, bin_size, workdir):
    """Median depth per bin for one sample, keyed by (chrom, bin start)."""
    binned = {}
    for chrom, win_start, win_end in windows:
        runs = {}
        text = tabix(path, "%s:%d-%d" % (chrom, win_start + 1, win_end), workdir)
        for line in text.splitlines():
            f = line.split("\t")
            start, end, depth = max(int(f[1]), win_start), min(int(f[2]), win_end), float(f[3])
            pos = start
            while pos < end:
                b = pos // bin_size
                stop = min((b + 1) * bin_size, end)
                runs.setdefault(b, []).append((depth, stop - pos))
                pos = stop
        for b in range(win_start // bin_size, win_end // bin_size):
            binned[(chrom, b * bin_size)] = weighted_median(runs.get(b, []), bin_size)
    return binned


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--samples", required=True,
                    help="TSV with a header and columns sample, per_base_bed (local path or gs:// URI), and "
                         "optionally index; without an index column tabix uses the index beside the BED")
    ap.add_argument("--regions", required=True,
                    help="BED/TSV of target regions: chrom, start, end (further columns ignored, '#' lines skipped)")
    ap.add_argument("--flank-bp", type=int, default=0, help="flank added to each side of every region [%(default)s]")
    ap.add_argument("--bin-size", type=int, default=100, help="bin width, bp [%(default)s]")
    ap.add_argument("--threads", type=int, default=8, help="samples fetched in parallel [%(default)s]")
    ap.add_argument("--workdir", default=".",
                    help="directory tabix runs in, where remote indexes are cached [%(default)s]")
    ap.add_argument("-o", "--out", required=True, help="output matrix, gzipped if the name ends in .gz")
    a = ap.parse_args()

    windows = read_regions(a.regions, a.flank_bp, a.bin_size)
    with open(a.samples) as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    samples = [r["sample"] for r in rows]
    os.makedirs(a.workdir, exist_ok=True)
    if any(r["per_base_bed"].startswith("gs://") for r in rows):
        refresh_token()

    total_bins = sum((e - s) // a.bin_size for _, s, e in windows)
    print("%d samples, %d windows, %d bins of %d bp"
          % (len(samples), len(windows), total_bins, a.bin_size), file=sys.stderr)

    with ThreadPoolExecutor(a.threads) as pool:
        per_sample = list(pool.map(lambda r: bin_sample(source(r), windows, a.bin_size, a.workdir), rows))

    opener = gzip.open if a.out.endswith(".gz") else open
    with opener(a.out, "wt") as out:
        out.write("#Chr\tStart\tEnd\t" + "\t".join(samples) + "\n")
        for chrom, win_start, win_end in windows:
            for start in range(win_start, win_end, a.bin_size):
                vals = []
                for binned in per_sample:
                    v = binned[(chrom, start)]
                    vals.append("%d" % v if float(v).is_integer() else "%.2f" % v)
                out.write("%s\t%d\t%d\t%s\n" % (chrom, start, start + a.bin_size, "\t".join(vals)))
    print("wrote", a.out, file=sys.stderr)


if __name__ == "__main__":
    main()
