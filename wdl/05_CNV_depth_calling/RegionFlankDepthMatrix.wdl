version 1.0

# Per-sample median read depth inside each region and in each of its two flanks, as one region-by-sample
# table. The cohort RD matrix ('#Chr Start End <samples>', bgzipped + tabix-indexed) is read in place over
# gs:// with pysam (OAuth token from the VM metadata server) and sliced to one region plus a flank, so a
# genome-wide matrix is never localized. Depth is divided by each sample's genome-wide median coverage
# unless normalize is false, so 1.0 is diploid, 0.5 a heterozygous deletion and 1.5 a heterozygous
# duplication.
# Regions are scattered one per shard, so a cohort-wide run costs one slice per region instead of one pass
# over the whole matrix, and each shard holds only its own bins in memory.

import "../utils/Structs.wdl"

workflow RegionFlankDepthMatrix {
    input {
        String rd_matrix
        File median_coverages
        File regions_bed
        String prefix

        Int flank_bp = 50000
        Boolean normalize = true
        Int precision = 3
        File? samples

        String docker

        RuntimeAttr? runtime_attr_split
        RuntimeAttr? runtime_attr_depth
        RuntimeAttr? runtime_attr_concat
    }

    parameter_meta {
        rd_matrix: "Cohort RD matrix ('#Chr Start End <samples>', bgzipped + tabix-indexed), a gs:// path read in place"
        median_coverages: "Genome-wide median coverage: two rows, sample IDs then medians, one column per sample"
        regions_bed: "Regions to summarize: chrom, start, end, name, svtype, samples in the first six columns"
        flank_bp: "Base pairs each side of a region summarized as its left and right flank"
        normalize: "Divide each median by the sample's genome-wide median coverage instead of reporting raw depth"
        precision: "Decimal places written for every median"
        samples: "Optional file of sample IDs, one per line: only these columns are reported"
    }

    call SplitRegions {
        input:
            regions_bed = regions_bed,
            prefix = prefix,
            docker = docker,
            runtime_attr_override = runtime_attr_split
    }

    scatter (region in SplitRegions.region_files) {
        call RegionFlankDepth {
            input:
                rd_matrix = rd_matrix,
                median_coverages = median_coverages,
                region_bed = region,
                prefix = basename(region, ".region.bed"),
                flank_bp = flank_bp,
                normalize = normalize,
                precision = precision,
                samples = samples,
                docker = docker,
                runtime_attr_override = runtime_attr_depth
        }
    }

    call ConcatRegionDepths {
        input:
            region_tables = RegionFlankDepth.region_table,
            prefix = prefix,
            docker = docker,
            runtime_attr_override = runtime_attr_concat
    }

    output {
        File depth_table = ConcatRegionDepths.depth_table
        Array[File] region_tables = RegionFlankDepth.region_table
        Array[File] region_logs = RegionFlankDepth.log
    }
}

task SplitRegions {
    input {
        File regions_bed
        String prefix
        String docker
        RuntimeAttr? runtime_attr_override
    }

    command <<<
        set -euo pipefail

        python3 <<CODE
import gzip
import re

# One file per region, carrying that region's first six columns. The index prefix keeps the shards in the
# order of the input file so the concatenated table matches it, and the name is made safe for a file name.
path = "~{regions_bed}"
opener = gzip.open if open(path, "rb").read(2) == b"\x1f\x8b" else open
with opener(path, "rt") as handle:
    rows = [l.rstrip("\n") for l in handle if l.strip() and not l.startswith("#")]
if not rows:
    raise SystemExit("no records read from ~{regions_bed}")
for i, line in enumerate(rows, start=1):
    f = line.split("\t")
    if len(f) < 6:
        raise SystemExit("record %d has %d columns, need at least 6" % (i, len(f)))
    name = re.sub(r"[^A-Za-z0-9._-]", "_", f[3])
    with open("~{prefix}.%04d_%s.region.bed" % (i, name), "w") as out:
        out.write("\t".join(f[:6]) + "\n")
print("%d regions" % len(rows))
CODE
    >>>

    output {
        Array[File] region_files = glob("*.region.bed")
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 1,
        mem_gb: 2,
        disk_gb: 10,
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

task RegionFlankDepth {
    input {
        String rd_matrix
        File median_coverages
        File region_bed
        String prefix
        Int flank_bp
        Boolean normalize
        Int precision
        File? samples
        String docker
        RuntimeAttr? runtime_attr_override
    }

    command <<<
        set -euo pipefail

        export GCS_OAUTH_TOKEN=$(curl -sS -H "Metadata-Flavor: Google" \
            http://metadata.google.internal/computeMetadata/v1/instance/service-accounts/default/token \
            | python3 -c 'import json,sys; print(json.load(sys.stdin)["access_token"])')

        # The region's bins are fetched once over the window, then split into the region itself and the two
        # flanks by bin midpoint, so a bin straddling a breakpoint lands on one side only.
        python3 <<CODE 2>&1 | tee ~{prefix}.depth.log
import gzip
import sys
import time
import numpy as np
import pysam

fields = open("~{region_bed}").readline().rstrip("\n").split("\t")
chrom, start, end = fields[0], int(fields[1]), int(fields[2])
flank = ~{flank_bp}
lo = max(0, start - flank)
hi = end + flank
print("region %s:%d-%d; window %s:%d-%d" % (chrom, start, end, chrom, lo, hi))

tbx = pysam.TabixFile("~{rd_matrix}")
for attempt in range(5):
    try:
        rows = list(tbx.fetch(chrom, lo, hi))
        break
    except (OSError, ValueError):
        time.sleep(5 * (attempt + 1))
else:
    sys.exit("could not fetch %s:%d-%d from ~{rd_matrix}" % (chrom, lo, hi))

header = tbx.header[-1].lstrip("#").rstrip("\n").split("\t")
all_samples = [s.strip() for s in header[3:]]
keep = None
if "~{default="" samples}":
    wanted = {l.strip() for l in open("~{default="" samples}") if l.strip()}
    keep = [i for i, s in enumerate(all_samples) if s in wanted]
    all_samples = [all_samples[i] for i in keep]
print("%d bins fetched; %d samples reported" % (len(rows), len(all_samples)))

medians = {}
cov_path = "~{median_coverages}"
cov_opener = gzip.open if open(cov_path, "rb").read(2) == b"\x1f\x8b" else open
with cov_opener(cov_path, "rt") as handle:
    lines = [l.rstrip("\n").split("\t") for l in handle if l.strip()]
for name, value in zip(lines[0], lines[1]):
    name = name.lstrip("#").strip()
    if name:
        medians[name] = float(value)
if ~{true="True" false="False" normalize}:
    scale = np.array([medians.get(s, np.nan) for s in all_samples])
    scale[scale == 0] = np.nan
    absent = int(np.isnan(scale).sum())
    if absent:
        print("warning: %d samples have no usable genome-wide median, reported as NA" % absent)
else:
    scale = np.ones(len(all_samples))

# side 0 the region, 1 the left flank, 2 the right flank
sides = ([], [], [])
for line in rows:
    f = line.rstrip("\n").split("\t")
    mid = (int(f[1]) + int(f[2])) // 2
    values = np.array([np.nan if v in ("", ".", "NA", "nan") else float(v)
                       for v in f[3:]], dtype=np.float32)
    if keep is not None:
        values = values[keep]
    sides[0 if start <= mid < end else (1 if mid < start else 2)].append(values)
print("bins: region %d, left %d, right %d" % (len(sides[0]), len(sides[1]), len(sides[2])))

per_side = []
for side in sides:
    if side:
        with np.errstate(invalid="ignore"):
            per_side.append(np.nanmedian(np.vstack(side), axis=0) / scale)
    else:
        per_side.append(np.full(len(all_samples), np.nan))

cells = []
for col in range(len(all_samples)):
    cells.append(",".join("NA" if np.isnan(s[col]) else "%.~{precision}f" % s[col] for s in per_side))
with open("~{prefix}.region_depth.tsv", "w") as out:
    out.write("#" + "\t".join(["chrom", "start", "end", "name", "svtype", "samples"] + all_samples) + "\n")
    out.write("\t".join(fields[:6] + cells) + "\n")
CODE
    >>>

    output {
        File region_table = "~{prefix}.region_depth.tsv"
        File log = "~{prefix}.depth.log"
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 1,
        mem_gb: 16,
        disk_gb: 10,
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

task ConcatRegionDepths {
    input {
        Array[File] region_tables
        String prefix
        String docker
        RuntimeAttr? runtime_attr_override
    }

    command <<<
        set -euo pipefail

        python3 <<CODE
# The shard file names carry the index given by SplitRegions, so sorting them restores the input BED's
# order. Every shard writes the same sample columns, so the first shard's header is the table's header.
import gzip

paths = sorted(l.strip() for l in open("~{write_lines(region_tables)}") if l.strip())
if not paths:
    raise SystemExit("no region tables to concatenate")
header = None
with gzip.open("~{prefix}.region_flank_depth.tsv.gz", "wt") as out:
    for path in paths:
        lines = [l for l in open(path) if l.strip()]
        if lines[0] != header:
            if header is None:
                header = lines[0]
                out.write(header)
            else:
                raise SystemExit("sample columns differ in %s" % path)
        for line in lines[1:]:
            out.write(line)
print("%d regions concatenated" % len(paths))
CODE
    >>>

    output {
        File depth_table = "~{prefix}.region_flank_depth.tsv.gz"
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 1,
        mem_gb: 4,
        disk_gb: 2 * ceil(size(region_tables, "GB")) + 10,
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
