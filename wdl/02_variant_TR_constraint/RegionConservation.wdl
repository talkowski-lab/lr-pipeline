version 1.0

# Per-base conservation and deleteriousness scores for genomic intervals, e.g. the known genomic-disorder regions and the
# segmental-duplication pairs of the NAHR analyses.
# Each row of region_table is split into the parts named by parts: left_SD (outer_start..inner_start), inner
# (inner_start..inner_end) and right_SD (inner_end..outer_end); a table without outer_start / outer_end can only use inner.
# 1. SplitRegions: shards the table into shard_size regions per job.
# 2. ScoreShard (one job per shard): phyloP and phastCons summarised over every base of each part from the bigWigs
#    (pyBigWig, read remotely over https so the 5-10 GB tracks are never localised), and CADD whole_genome_SNVs PHRED over
#    cadd_windows evenly spaced windows of cadd_window_bp per part (pysam tabix, also remote); a part shorter than
#    cadd_windows * cadd_window_bp is read whole. Every ALT allele at a sampled position contributes.
# 3. MergeScores: concatenates the shard tables.
# Output: one row per region part with n_bases / n_sites scored, mean, sd, max and the fraction over a per-track cutoff.

import "../utils/Structs.wdl"

workflow RegionConservation {
    input {
        File region_table
        String prefix

        String parts = "left_SD,inner,right_SD"
        Int shard_size = 10
        Int cadd_windows = 10
        Int cadd_window_bp = 1000
        Float phylop_thresh = 2.0
        Float phastcons_thresh = 0.8
        Float cadd_thresh = 20.0

        String phylop_bw = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/phyloP100way/hg38.phyloP100way.bw"
        String phastcons_bw = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/phastCons100way/hg38.phastCons100way.bw"
        String cadd_tsv = "https://kircherlab.bihealth.org/download/CADD/v1.7/GRCh38/whole_genome_SNVs.tsv.gz"

        Int threads = 8

        String utils_docker
        String conservation_docker

        RuntimeAttr? runtime_attr_split_regions
        RuntimeAttr? runtime_attr_score_shard
        RuntimeAttr? runtime_attr_merge_scores
    }

    parameter_meta {
        region_table: "Region table (gzipped TSV) with region_id, chrom, inner_start, inner_end and, for the SD parts, outer_start and outer_end"
        prefix: "Prefix for output files"
        parts: "Comma-separated region parts to score (left_SD, inner, right_SD)"
        shard_size: "Regions per scoring job"
        cadd_windows: "Evenly spaced windows sampled per region part for CADD"
        cadd_window_bp: "Width of each sampled CADD window"
        phylop_bw: "phyloP bigWig URL, read remotely (not localised)"
        phastcons_bw: "phastCons bigWig URL, read remotely (not localised)"
        cadd_tsv: "CADD whole_genome_SNVs tabix URL, read remotely (not localised)"
        threads: "Region parts scored in parallel within a job"
        utils_docker: "Image with python3 (e.g. gd-breakpoint-profiles)"
        conservation_docker: "Image built from dockerfiles/Dockerfile.RegionConservation"
    }

    call SplitRegions {
        input:
            region_table = region_table,
            shard_size = shard_size,
            prefix = prefix,
            docker = utils_docker,
            runtime_attr_override = runtime_attr_split_regions
    }

    scatter (shard in SplitRegions.shards) {
        call ScoreShard {
            input:
                region_table = shard,
                parts = parts,
                cadd_windows = cadd_windows,
                cadd_window_bp = cadd_window_bp,
                phylop_thresh = phylop_thresh,
                phastcons_thresh = phastcons_thresh,
                cadd_thresh = cadd_thresh,
                phylop_bw = phylop_bw,
                phastcons_bw = phastcons_bw,
                cadd_tsv = cadd_tsv,
                threads = threads,
                prefix = basename(shard, ".tsv"),
                docker = conservation_docker,
                runtime_attr_override = runtime_attr_score_shard
        }
    }

    call MergeScores {
        input:
            scores = ScoreShard.scores,
            prefix = prefix,
            docker = utils_docker,
            runtime_attr_override = runtime_attr_merge_scores
    }

    output {
        File conservation = MergeScores.merged
    }
}

task SplitRegions {
    input {
        File region_table
        Int shard_size
        String prefix
        String docker
        RuntimeAttr? runtime_attr_override
    }

    command <<<
        set -euo pipefail

        python3 <<'EOF'
import gzip

opener = gzip.open if "~{region_table}".endswith(".gz") else open
with opener("~{region_table}", "rt") as f:
    header = f.readline()
    rows = [line for line in f if line.strip()]
for k in range(0, len(rows), ~{shard_size}):
    with open(f"~{prefix}.shard_{k // ~{shard_size}:04d}.tsv", "w") as out:
        out.write(header)
        out.writelines(rows[k:k + ~{shard_size}])
print(f"{len(rows)} regions in {(len(rows) + ~{shard_size} - 1) // ~{shard_size}} shards")
EOF
    >>>

    output {
        Array[File] shards = glob("~{prefix}.shard_*.tsv")
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 1,
        mem_gb: 4,
        disk_gb: 3 * ceil(size(region_table, "GB")) + 10,
        boot_disk_gb: 10,
        preemptible_tries: 2,
        max_retries: 0
    }
    RuntimeAttr runtime_attr = select_first([runtime_attr_override, default_attr])
    runtime {
        cpu: select_first([runtime_attr.cpu_cores, default_attr.cpu_cores])
        memory: select_first([runtime_attr.mem_gb, default_attr.mem_gb]) + " GiB"
        disks: "local-disk " + select_first([runtime_attr.disk_gb, default_attr.disk_gb]) + " HDD"
        bootDiskSizeGb: select_first([runtime_attr.boot_disk_gb, default_attr.boot_disk_gb])
        docker: docker
        preemptible: select_first([runtime_attr.preemptible_tries, default_attr.preemptible_tries])
        maxRetries: select_first([runtime_attr.max_retries, default_attr.max_retries])
    }
}

task ScoreShard {
    input {
        File region_table
        String parts
        Int cadd_windows
        Int cadd_window_bp
        Float phylop_thresh
        Float phastcons_thresh
        Float cadd_thresh
        String phylop_bw
        String phastcons_bw
        String cadd_tsv
        Int threads
        String prefix
        String docker
        RuntimeAttr? runtime_attr_override
    }

    command <<<
        set -euo pipefail

        python3 <<'EOF'
import gzip
import threading
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pyBigWig
import pysam

PARTS = ["left_SD", "inner", "right_SD"]
CHUNK = 1000000
_local = threading.local()
parts = "~{parts}".split(",")


def bw_summary(url, chrom, start, end, thresh, key):
    handles = getattr(_local, "bw", None)
    if handles is None:
        handles = _local.bw = {}
    if key not in handles:
        handles[key] = pyBigWig.open(url)
    bw = handles[key]
    if chrom not in bw.chroms():
        return dict(n=0, mean=None, sd=None, max=None, frac=None)
    end = min(end, bw.chroms()[chrom])
    n, s, ss, above = 0, 0.0, 0.0, 0
    mx = None
    for a in range(start, end, CHUNK):
        v = bw.values(chrom, a, min(a + CHUNK, end), numpy=True)
        v = v[~np.isnan(v)]
        if v.size == 0:
            continue
        n += int(v.size)
        s += float(v.sum())
        ss += float((v.astype(np.float64) ** 2).sum())
        mx = float(v.max()) if mx is None else max(mx, float(v.max()))
        above += int((v >= thresh).sum())
    if n == 0:
        return dict(n=0, mean=None, sd=None, max=None, frac=None)
    mean = s / n
    return dict(n=n, mean=mean, sd=max(0.0, ss / n - mean * mean) ** 0.5, max=mx, frac=above / n)


def cadd_summary(url, chrom, start, end):
    tb = getattr(_local, "cadd", None)
    if tb is None:
        tb = _local.cadd = pysam.TabixFile(url)
    contig = chrom[3:] if chrom.startswith("chr") and chrom[3:] in tb.contigs else chrom
    if contig not in tb.contigs:
        return dict(n=0, bp=0, mean=None, sd=None, max=None, frac=None)
    size = end - start
    if size <= ~{cadd_windows} * ~{cadd_window_bp}:
        wins = [(start, end)]
    else:
        step = size / ~{cadd_windows}
        wins = [(int(start + i * step), min(int(start + i * step) + ~{cadd_window_bp}, end))
                for i in range(~{cadd_windows})]
    vals = []
    for a, b in wins:
        if b <= a:
            continue
        try:
            for line in tb.fetch(contig, a, b):
                vals.append(float(line.rsplit("\t", 1)[1]))
        except ValueError:
            continue
    bp = sum(b - a for a, b in wins)
    if not vals:
        return dict(n=0, bp=bp, mean=None, sd=None, max=None, frac=None)
    v = np.asarray(vals, dtype=np.float64)
    return dict(n=int(v.size), bp=bp, mean=float(v.mean()), sd=float(v.std()), max=float(v.max()),
                frac=float((v >= ~{cadd_thresh}).mean()))


def fmt(x, nd=4):
    return "NA" if x is None else (f"{x:.{nd}f}" if isinstance(x, float) else str(x))


opener = gzip.open if "~{region_table}".endswith(".gz") else open
rows = []
with opener("~{region_table}", "rt") as f:
    h = f.readline().rstrip("\n").lstrip("#").split("\t")
    i = {k: n for n, k in enumerate(h)}
    for line in f:
        r = line.rstrip("\n").split("\t")
        rows.append({k: (r[i[k]] if k in i else "") for k in
                     ("set", "region_id", "name", "chrom", "inner_start", "inner_end", "outer_start", "outer_end")})

jobs = []
for r in rows:
    try:
        istart, iend = int(r["inner_start"]), int(r["inner_end"])
    except ValueError:
        continue
    try:
        ostart, oend = int(r["outer_start"]), int(r["outer_end"])
    except ValueError:
        ostart, oend = istart, iend
    coords = {"left_SD": (ostart, istart), "inner": (istart, iend), "right_SD": (iend, oend)}
    for part in parts:
        jobs.append((r, part) + coords[part])


def run(job):
    r, part, s, e = job
    if e <= s:
        return (r, part, s, e, None, None, None)
    pp = bw_summary("~{phylop_bw}", r["chrom"], s, e, ~{phylop_thresh}, "phylop")
    pc = bw_summary("~{phastcons_bw}", r["chrom"], s, e, ~{phastcons_thresh}, "phastcons")
    cd = cadd_summary("~{cadd_tsv}", r["chrom"], s, e)
    return (r, part, s, e, pp, pc, cd)


with ThreadPoolExecutor(max_workers=~{threads}) as ex:
    out = list(ex.map(run, jobs))

head = ["set", "region_id", "name", "chrom", "part", "start", "end", "size_kb",
        "phyloP_n_bases", "phyloP_mean", "phyloP_sd", "phyloP_max", "phyloP_frac_ge_thresh",
        "phastCons_n_bases", "phastCons_mean", "phastCons_sd", "phastCons_max", "phastCons_frac_ge_thresh",
        "CADD_n_sites", "CADD_sampled_bp", "CADD_PHRED_mean", "CADD_PHRED_sd", "CADD_PHRED_max",
        "CADD_frac_ge_thresh"]
blank = dict(n=0, mean=None, sd=None, max=None, frac=None, bp=0)
with open("~{prefix}.conservation.tsv", "w") as o:
    o.write("\t".join(head) + "\n")
    for r, part, s, e, pp, pc, cd in sorted(out, key=lambda x: (x[0]["region_id"], PARTS.index(x[1]))):
        pp, pc, cd = pp or blank, pc or blank, cd or blank
        o.write("\t".join([r["set"], r["region_id"], r["name"], r["chrom"], part, str(s), str(e),
                           fmt((e - s) / 1000.0, 3),
                           str(pp["n"]), fmt(pp["mean"]), fmt(pp["sd"]), fmt(pp["max"]), fmt(pp["frac"]),
                           str(pc["n"]), fmt(pc["mean"]), fmt(pc["sd"]), fmt(pc["max"]), fmt(pc["frac"]),
                           str(cd["n"]), str(cd["bp"]), fmt(cd["mean"]), fmt(cd["sd"]), fmt(cd["max"]),
                           fmt(cd["frac"])]) + "\n")
print(f"{len(rows)} regions, {len(out)} region parts scored")
EOF
    >>>

    output {
        File scores = "~{prefix}.conservation.tsv"
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 4,
        mem_gb: 16,
        disk_gb: 20,
        boot_disk_gb: 10,
        preemptible_tries: 2,
        max_retries: 0
    }
    RuntimeAttr runtime_attr = select_first([runtime_attr_override, default_attr])
    runtime {
        cpu: select_first([runtime_attr.cpu_cores, default_attr.cpu_cores])
        memory: select_first([runtime_attr.mem_gb, default_attr.mem_gb]) + " GiB"
        disks: "local-disk " + select_first([runtime_attr.disk_gb, default_attr.disk_gb]) + " HDD"
        bootDiskSizeGb: select_first([runtime_attr.boot_disk_gb, default_attr.boot_disk_gb])
        docker: docker
        preemptible: select_first([runtime_attr.preemptible_tries, default_attr.preemptible_tries])
        maxRetries: select_first([runtime_attr.max_retries, default_attr.max_retries])
    }
}

task MergeScores {
    input {
        Array[File] scores
        String prefix
        String docker
        RuntimeAttr? runtime_attr_override
    }

    command <<<
        set -euo pipefail

        head -1 ~{scores[0]} > ~{prefix}.conservation.tsv
        for f in ~{sep=" " scores}; do
            tail -n +2 "$f" >> ~{prefix}.conservation.tsv
        done
        bgzip ~{prefix}.conservation.tsv
    >>>

    output {
        File merged = "~{prefix}.conservation.tsv.gz"
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 1,
        mem_gb: 4,
        disk_gb: 2 * ceil(size(scores, "GB")) + 10,
        boot_disk_gb: 10,
        preemptible_tries: 2,
        max_retries: 0
    }
    RuntimeAttr runtime_attr = select_first([runtime_attr_override, default_attr])
    runtime {
        cpu: select_first([runtime_attr.cpu_cores, default_attr.cpu_cores])
        memory: select_first([runtime_attr.mem_gb, default_attr.mem_gb]) + " GiB"
        disks: "local-disk " + select_first([runtime_attr.disk_gb, default_attr.disk_gb]) + " HDD"
        bootDiskSizeGb: select_first([runtime_attr.boot_disk_gb, default_attr.boot_disk_gb])
        docker: docker
        preemptible: select_first([runtime_attr.preemptible_tries, default_attr.preemptible_tries])
        maxRetries: select_first([runtime_attr.max_retries, default_attr.max_retries])
    }
}
