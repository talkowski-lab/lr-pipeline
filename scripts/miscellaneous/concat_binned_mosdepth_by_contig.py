#!/usr/bin/env python3
"""Concatenate per-sample binned mosdepth coverage into one cohort matrix per contig.

Each input is a mosdepth `--by <bin>` regions BED, bgzipped and tabix indexed, with four columns:

    <chrom>  <start>  <end>  <depth>

The samples are read in lockstep over one contig at a time and written as

    #Chr    Start   End     <sample1>       <sample2>       ...

one bgzipped, tabix indexed file per contig, so a cohort of any size is streamed rather than held in memory:
only one row is ever materialised. Bins are 0-based half-open and must be aligned to --bin-size, which is
checked rather than assumed, so the output shares the grid of the matrices CreateCohortDepthFiles and
CreateRegionDepthMatrix build and can be used wherever those are used.

The bin grid is taken from the first sample in the manifest, or from --fai when given. A bin a sample does
not cover is written as 0.
"""
import argparse
import os
import sys

import pysam


def read_manifest(path):
    """Manifest of sample_id and file path, tab separated, '#' lines ignored."""
    samples = []
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 2:
                sys.exit("manifest needs two tab separated columns, sample_id and path: %s" % line.rstrip())
            samples.append((f[0], f[1]))
    if not samples:
        sys.exit("no samples read from %s" % path)
    ids = [s for s, _ in samples]
    if len(set(ids)) != len(ids):
        sys.exit("duplicate sample IDs in %s" % path)
    return samples


def grid_from_fai(fai, contig, bin_size):
    """Every bin of a contig, from its length in the .fai, so the grid does not depend on sample content."""
    for line in open(fai):
        f = line.split("\t")
        if f[0] == contig:
            length = int(f[1])
            return [(b * bin_size, min((b + 1) * bin_size, length)) for b in range(-(-length // bin_size))]
    sys.exit("contig %s is not in %s" % (contig, fai))


def grid_from_sample(path, contig, bin_size):
    """Every bin of a contig as the reference sample reports it."""
    bins = []
    with pysam.TabixFile(path) as tbx:
        for row in tbx.fetch(contig, parser=pysam.asTuple()):
            start, end = int(row[1]), int(row[2])
            if start % bin_size:
                sys.exit("%s: bin %s:%d-%d is not aligned to --bin-size %d" % (path, contig, start, end, bin_size))
            bins.append((start, end))
    return bins


def format_depth(value):
    return "%d" % value if float(value).is_integer() else "%.2f" % value


def write_contig(samples, contig, bin_size, grid, out_path, missing):
    """One contig of the cohort matrix, streamed: each sample's rows are advanced alongside the grid."""
    handles = [pysam.TabixFile(path) for _, path in samples]
    try:
        iters = []
        for tbx, (sample, path) in zip(handles, samples):
            if contig in tbx.contigs:
                iters.append(tbx.fetch(contig, parser=pysam.asTuple()))
            else:
                missing.setdefault(contig, []).append(sample)
                iters.append(iter(()))
        cur = [next(it, None) for it in iters]
        n = 0
        with pysam.BGZFile(out_path, "wb") as out:
            out.write(("#Chr\tStart\tEnd\t%s\n" % "\t".join(s for s, _ in samples)).encode())
            for start, end in grid:
                values = []
                for k, it in enumerate(iters):
                    while cur[k] is not None and int(cur[k][1]) < start:
                        cur[k] = next(it, None)
                    if cur[k] is not None and int(cur[k][1]) == start:
                        if int(cur[k][2]) - int(cur[k][1]) != bin_size and int(cur[k][2]) != end:
                            sys.exit("%s: bin %s:%s-%s does not match --bin-size %d"
                                     % (samples[k][1], contig, cur[k][1], cur[k][2], bin_size))
                        values.append(format_depth(float(cur[k][3])))
                        cur[k] = next(it, None)
                    else:
                        values.append("0")
                out.write(("%s\t%d\t%d\t%s\n" % (contig, start, end, "\t".join(values))).encode())
                n += 1
        return n
    finally:
        for tbx in handles:
            tbx.close()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--manifest", required=True,
                    help="TSV of sample_id and path to that sample's binned mosdepth BED (bgzipped, tabix indexed)")
    ap.add_argument("--out-dir", required=True, help="directory the per-contig matrices are written to")
    ap.add_argument("--prefix", required=True, help="output files are <prefix>.<contig>.RD.txt.gz")
    ap.add_argument("--contigs", help="comma separated contigs to write [every contig of the first sample]")
    ap.add_argument("--bin-size", type=int, default=100, help="bin width, bp; inputs must be aligned to it [%(default)s]")
    ap.add_argument("--fai", help="reference .fai used to build the bin grid [the first sample's own bins]")
    ap.add_argument("--no-index", action="store_true", help="skip tabix indexing of the outputs")
    args = ap.parse_args()

    samples = read_manifest(args.manifest)
    for sample, path in samples:
        if not os.path.exists(path):
            sys.exit("%s: %s does not exist" % (sample, path))
        if not (os.path.exists(path + ".tbi") or os.path.exists(path + ".csi")):
            sys.exit("%s: %s has no .tbi or .csi index" % (sample, path))

    if args.contigs:
        contigs = [c.strip() for c in args.contigs.split(",") if c.strip()]
    else:
        with pysam.TabixFile(samples[0][1]) as tbx:
            contigs = list(tbx.contigs)
    if not contigs:
        sys.exit("no contigs to write")

    os.makedirs(args.out_dir, exist_ok=True)
    missing = {}
    for contig in contigs:
        grid = grid_from_fai(args.fai, contig, args.bin_size) if args.fai \
            else grid_from_sample(samples[0][1], contig, args.bin_size)
        if not grid:
            print("%s: no bins in the reference sample, skipped" % contig, file=sys.stderr)
            continue
        out_path = os.path.join(args.out_dir, "%s.%s.RD.txt.gz" % (args.prefix, contig))
        n = write_contig(samples, contig, args.bin_size, grid, out_path, missing)
        if not args.no_index:
            pysam.tabix_index(out_path, preset="bed", force=True)
        print("%s: %d bins x %d samples -> %s" % (contig, n, len(samples), out_path), file=sys.stderr)

    for contig, absent in sorted(missing.items()):
        print("warning: %s absent from %d sample(s), written as 0: %s"
              % (contig, len(absent), ",".join(absent[:5]) + ("..." if len(absent) > 5 else "")), file=sys.stderr)


if __name__ == "__main__":
    main()
