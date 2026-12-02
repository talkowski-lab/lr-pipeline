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
#    Each track reports min, mean, sd, max and the exact fraction of scored positions over each of its thresholds; phyloP
#    also reports the score at each decile, read off a fixed-width histogram accumulated as the track is streamed, so
#    memory does not scale with the region (hist_bin sets the decile resolution).
# 3. MergeScores: concatenates the shard tables.
# Output: one row per region part with n_bases / n_sites saying how much of it carried a score.

import "../utils/Structs.wdl"

workflow RegionConservation {
    input {
        File region_table
        String prefix

        String parts = "left_SD,inner,right_SD"
        Int shard_size = 20
        Int cadd_windows = 10
        Int cadd_window_bp = 1000
        String phylop_thresholds = "0,2"
        String phastcons_thresholds = "0.8"
        String cadd_thresholds = "5,10,20,30"
        Float hist_bin = 0.01

        String phylop_bw = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/phyloP100way/hg38.phyloP100way.bw"
        String phastcons_bw = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/phastCons100way/hg38.phastCons100way.bw"
        String cadd_tsv = "https://kircherlab.bihealth.org/download/CADD/v1.7/GRCh38/whole_genome_SNVs.tsv.gz"

        Int threads = 4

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
        phylop_thresholds: "Comma-separated phyloP cutoffs for the fraction-above columns"
        phastcons_thresholds: "Comma-separated phastCons cutoffs for the fraction-above columns"
        cadd_thresholds: "Comma-separated CADD PHRED cutoffs for the fraction-above columns"
        hist_bin: "Histogram bin width behind the phyloP deciles"
        phylop_bw: "phyloP bigWig URL, read remotely (not localised)"
        phastcons_bw: "phastCons bigWig URL, read remotely (not localised)"
        cadd_tsv: "CADD whole_genome_SNVs tabix URL, read remotely (not localised)"
        threads: "Region parts scored in parallel within a job"
        utils_docker: "Image with python3 and tabix (e.g. gd-breakpoint-profiles)"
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
                phylop_thresholds = phylop_thresholds,
                phastcons_thresholds = phastcons_thresholds,
                cadd_thresholds = cadd_thresholds,
                hist_bin = hist_bin,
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
        String phylop_thresholds
        String phastcons_thresholds
        String cadd_thresholds
        Float hist_bin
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
DECILES = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9]
CHUNK = 1000000
HIST_BIN = ~{hist_bin}
_local = threading.local()
parts = "~{parts}".split(",")
PP_T = [float(x) for x in "~{phylop_thresholds}".split(",")]
PC_T = [float(x) for x in "~{phastcons_thresholds}".split(",")]
CD_T = [float(x) for x in "~{cadd_thresholds}".split(",")]


class Acc:
    def __init__(self, lo, hi, bin_width, thresholds):
        self.edges = np.arange(lo, hi + bin_width, bin_width, dtype=np.float64)
        self.hist = np.zeros(self.edges.size - 1, dtype=np.int64)
        self.thresholds = list(thresholds)
        self.above = [0] * len(self.thresholds)
        self.n, self.s, self.ss = 0, 0.0, 0.0
        self.mn, self.mx = None, None

    def add(self, v):
        if v.size == 0:
            return
        v = v.astype(np.float64)
        self.n += int(v.size)
        self.s += float(v.sum())
        self.ss += float((v ** 2).sum())
        lo, hi = float(v.min()), float(v.max())
        self.mn = lo if self.mn is None else min(self.mn, lo)
        self.mx = hi if self.mx is None else max(self.mx, hi)
        for i, t in enumerate(self.thresholds):
            self.above[i] += int((v > t).sum())
        self.hist += np.histogram(np.clip(v, self.edges[0], self.edges[-1] - 1e-12), bins=self.edges)[0]

    def quantiles(self, qs):
        if self.n == 0:
            return [None] * len(qs)
        cum = np.cumsum(self.hist)
        out = []
        for q in qs:
            target = q * self.n
            i = min(int(np.searchsorted(cum, target, side="left")), self.hist.size - 1)
            before = cum[i - 1] if i > 0 else 0
            frac = (target - before) / self.hist[i] if self.hist[i] > 0 else 0.0
            out.append(float(self.edges[i] + frac * (self.edges[i + 1] - self.edges[i])))
        return out

    def stats(self):
        if self.n == 0:
            return dict(n=0, mean=None, sd=None, min=None, max=None, frac=[None] * len(self.thresholds))
        mean = self.s / self.n
        return dict(n=self.n, mean=mean, sd=max(0.0, self.ss / self.n - mean * mean) ** 0.5,
                    min=self.mn, max=self.mx, frac=[a / self.n for a in self.above])


def bw_acc(url, chrom, start, end, key, acc):
    handles = getattr(_local, "bw", None)
    if handles is None:
        handles = _local.bw = {}
    if key not in handles:
        handles[key] = pyBigWig.open(url)
    bw = handles[key]
    if chrom not in bw.chroms():
        return
    end = min(end, bw.chroms()[chrom])
    for a in range(start, end, CHUNK):
        v = bw.values(chrom, a, min(a + CHUNK, end), numpy=True)
        acc.add(v[~np.isnan(v)])


def cadd_acc(url, chrom, start, end, acc):
    tb = getattr(_local, "cadd", None)
    if tb is None:
        tb = _local.cadd = pysam.TabixFile(url)
    contig = chrom[3:] if chrom.startswith("chr") and chrom[3:] in tb.contigs else chrom
    if contig not in tb.contigs:
        return 0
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
    acc.add(np.asarray(vals, dtype=np.float64))
    return sum(b - a for a, b in wins)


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
    pp = Acc(-20.0, 10.0, HIST_BIN, PP_T)
    pc = Acc(0.0, 1.0, min(HIST_BIN, 0.01), PC_T)
    cd = Acc(0.0, 100.0, HIST_BIN, CD_T)
    bp = 0
    if e > s:
        bw_acc("~{phylop_bw}", r["chrom"], s, e, "phylop", pp)
        bw_acc("~{phastcons_bw}", r["chrom"], s, e, "phastcons", pc)
        bp = cadd_acc("~{cadd_tsv}", r["chrom"], s, e, cd)
    return (r, part, s, e, pp, pc, cd, bp)


with ThreadPoolExecutor(max_workers=~{threads}) as ex:
    out = list(ex.map(run, jobs))

head = (["set", "region_id", "name", "chrom", "part", "start", "end", "size_kb",
         "phyloP_n_bases", "phyloP_min", "phyloP_mean", "phyloP_sd", "phyloP_max"]
        + [f"phyloP_d{int(q * 100)}" for q in DECILES]
        + [f"phyloP_frac_gt{t:g}" for t in PP_T]
        + ["phastCons_n_bases", "phastCons_min", "phastCons_mean", "phastCons_sd", "phastCons_max"]
        + [f"phastCons_frac_gt{t:g}" for t in PC_T]
        + ["CADD_n_sites", "CADD_sampled_bp", "CADD_PHRED_min", "CADD_PHRED_mean", "CADD_PHRED_sd", "CADD_PHRED_max"]
        + [f"CADD_frac_gt{t:g}" for t in CD_T])
with open("~{prefix}.conservation.tsv", "w") as o:
    o.write("\t".join(head) + "\n")
    for r, part, s, e, pp, pc, cd, bp in sorted(out, key=lambda x: (x[0]["region_id"], PARTS.index(x[1]))):
        sp, sc, sd_ = pp.stats(), pc.stats(), cd.stats()
        o.write("\t".join(
            [r["set"], r["region_id"], r["name"], r["chrom"], part, str(s), str(e), fmt((e - s) / 1000.0, 3),
             str(sp["n"]), fmt(sp["min"]), fmt(sp["mean"]), fmt(sp["sd"]), fmt(sp["max"])]
            + [fmt(q) for q in pp.quantiles(DECILES)]
            + [fmt(x) for x in sp["frac"]]
            + [str(sc["n"]), fmt(sc["min"]), fmt(sc["mean"]), fmt(sc["sd"]), fmt(sc["max"])]
            + [fmt(x) for x in sc["frac"]]
            + [str(sd_["n"]), str(bp), fmt(sd_["min"]), fmt(sd_["mean"]), fmt(sd_["sd"]), fmt(sd_["max"])]
            + [fmt(x) for x in sd_["frac"]]) + "\n")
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
