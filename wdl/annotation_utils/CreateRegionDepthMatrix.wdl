version 1.0

# Cohort binned-coverage matrix restricted to a list of target regions, built straight from per-base mosdepth
# BEDs. Each sample's BED is read over every region plus a flank -- by tabix when an index is given, else in a
# single streaming pass that keeps only the target rows -- and binned at bin_size by taking the median depth
# per bin, unless it is already binned; the per-sample columns are then pasted into one matrix:
#   #Chr  Start  End  <sample1>  <sample2>  ...
# Bins are anchored at multiples of bin_size and coordinates are 0-based half-open, so the matrix has the same
# grid and the same binning rule as the whole-genome one CreateCohortDepthFiles builds, and can be used wherever
# that matrix is used. Only the target windows are read, so the cost scales with the regions, not the genome.
# Pasting is done in two stages, paste_batch_size samples per shard and then once across the shards, so a cohort
# of any size stays within the open-file limit and the per-sample column extraction runs in parallel.

import "../utils/Structs.wdl"

workflow CreateRegionDepthMatrix {
    input {
        Array[File] per_base_beds
        Array[File] per_base_bed_idxs = []
        Array[String] sample_ids
        File regions_bed
        String prefix

        Int flank_bp = 0
        Int bin_size = 100
        Boolean pre_binned = false
        Int paste_batch_size = 100

        String utils_docker

        RuntimeAttr? runtime_attr_bin
        RuntimeAttr? runtime_attr_paste_batch
        RuntimeAttr? runtime_attr_paste
    }

    parameter_meta {
        per_base_beds: "Per-sample mosdepth coverage, one bgzipped BED per sample, same order as sample_ids: per-base, or already binned at bin_size when pre_binned is set"
        per_base_bed_idxs: "The tabix index (.csi or .tbi) of each BED, same order; left empty, the BED is streamed once and only the target regions are kept, with no index built"
        sample_ids: "Sample IDs, in the order of per_base_beds; they become the matrix columns"
        regions_bed: "Target regions: chrom, start, end, 0-based half-open. Further columns and '#' lines are ignored"
        flank_bp: "Flank added to each side of every region before binning"
        bin_size: "Bin width, bp; windows are snapped out to bin boundaries and overlapping windows merged"
        pre_binned: "The input BEDs are already binned at bin_size (mosdepth --by), so depths are taken as they are instead of re-binned"
        paste_batch_size: "Samples pasted per shard before the shards are pasted together; keep well under 1000"
    }

    Int n_samples = length(per_base_beds)
    Int n_batches = (n_samples + paste_batch_size - 1) / paste_batch_size

    scatter (i in range(n_samples)) {
        if (length(per_base_bed_idxs) > 0) {
            File sample_bed_idx = per_base_bed_idxs[i]
        }
        call BinSampleRegions {
            input:
                per_base_bed = per_base_beds[i],
                per_base_bed_idx = sample_bed_idx,
                sample_id = sample_ids[i],
                regions_bed = regions_bed,
                flank_bp = flank_bp,
                bin_size = bin_size,
                pre_binned = pre_binned,
                prefix = prefix + "." + sample_ids[i],
                docker = utils_docker,
                runtime_attr_override = runtime_attr_bin
        }
    }

    scatter (b in range(n_batches)) {
        scatter (i in range(n_samples)) {
            if (i / paste_batch_size == b) {
                File batch_member = BinSampleRegions.binned_depth[i]
            }
        }
        call PasteBatch {
            input:
                sample_columns = select_all(batch_member),
                prefix = prefix + ".batch_" + b,
                docker = utils_docker,
                runtime_attr_override = runtime_attr_paste_batch
        }
    }

    call PasteColumns {
        input:
            coordinates = BinSampleRegions.binned_depth[0],
            depth_columns = PasteBatch.depth_columns,
            prefix = prefix,
            docker = utils_docker,
            runtime_attr_override = runtime_attr_paste
    }

    output {
        File region_depth_matrix = PasteColumns.matrix
        File region_depth_matrix_idx = PasteColumns.matrix_idx
    }
}

task BinSampleRegions {
    input {
        File per_base_bed
        File? per_base_bed_idx
        String sample_id
        File regions_bed
        Int flank_bp
        Int bin_size
        Boolean pre_binned
        String prefix
        String docker
        RuntimeAttr? runtime_attr_override
    }

    command <<<
        set -euo pipefail

        ln -s ~{per_base_bed} per_base.bed.gz
        idx="~{default="" per_base_bed_idx}"
        if [ -n "$idx" ]; then
            case "$idx" in
                *.csi) ln -s "$idx" per_base.bed.gz.csi ;;
                *) ln -s "$idx" per_base.bed.gz.tbi ;;
            esac
        fi

        python3 <<CODE
import gzip
import subprocess
import sys

bin_size = ~{bin_size}
flank = ~{flank_bp}
pre_binned = ~{true="True" false="False" pre_binned}
indexed = len("~{default="" per_base_bed_idx}") > 0

def weighted_median(pairs, total):
    """Median of a stretch of total bases given as (depth, number of bases) runs; the rest count as 0."""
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

# Windows: every region flanked, snapped out to bin boundaries, and merged where they overlap, so no bin is
# emitted twice and every emitted bin is read in full.
windows = []
for line in open("~{regions_bed}"):
    if line.startswith("#"):
        continue
    f = line.rstrip("\n").split("\t")
    if len(f) < 3 or not f[1].strip().lstrip("-").isdigit():
        continue
    start = max(0, (int(f[1]) - flank) // bin_size * bin_size)
    end = -(-(int(f[2]) + flank) // bin_size) * bin_size
    windows.append((f[0], start, end))
if not windows:
    sys.exit("no regions read from ~{regions_bed}")
windows.sort()
merged = []
for chrom, start, end in windows:
    if merged and chrom == merged[-1]["chrom"] and start <= merged[-1]["end"]:
        merged[-1]["end"] = max(merged[-1]["end"], end)
    else:
        merged.append({"chrom": chrom, "start": start, "end": end, "runs": {}, "direct": {}})

def add_row(w, start, end, depth, line):
    """Fold one coverage row into window w: kept as it is when already binned, else split across bins."""
    if pre_binned:
        if start % bin_size or end - start != bin_size:
            sys.exit("pre_binned input is not aligned to bin_size: %s" % line)
        if start >= w["start"] and end <= w["end"]:
            w["direct"][start // bin_size] = depth
        return
    pos = max(start, w["start"])
    stop_at = min(end, w["end"])
    while pos < stop_at:
        b = pos // bin_size
        stop = min((b + 1) * bin_size, stop_at)
        w["runs"].setdefault(b, []).append((depth, stop - pos))
        pos = stop

if indexed:
    # An index was supplied, so read only the target windows out of it.
    for w in merged:
        region = "%s:%d-%d" % (w["chrom"], w["start"] + 1, w["end"])
        res = subprocess.run(["tabix", "per_base.bed.gz", region], capture_output=True, text=True)
        if res.returncode:
            sys.exit("tabix failed on %s: %s" % (region, res.stderr.strip()))
        for line in res.stdout.splitlines():
            f = line.split("\t")
            add_row(w, int(f[1]), int(f[2]), float(f[3]), line)
else:
    # No index: stream the BED once and keep only the rows that fall in a target window, instead of paying for
    # a genome-wide tabix index. Rows are position sorted within a contig, so one pointer per contig suffices.
    by_chrom = {}
    for i, w in enumerate(merged):
        by_chrom.setdefault(w["chrom"], []).append(i)
    ptr = dict((chrom, 0) for chrom in by_chrom)
    with gzip.open("per_base.bed.gz", "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            idxs = by_chrom.get(f[0])
            if idxs is None:
                continue
            start, end = int(f[1]), int(f[2])
            p = ptr[f[0]]
            while p < len(idxs) and merged[idxs[p]]["end"] <= start:
                p += 1
            ptr[f[0]] = p
            if p >= len(idxs) or merged[idxs[p]]["start"] >= end:
                continue
            depth = float(f[3])
            j = p
            while j < len(idxs) and merged[idxs[j]]["start"] < end:
                add_row(merged[idxs[j]], start, end, depth, line)
                j += 1

with open("~{prefix}.region_depth.tsv", "w") as out:
    out.write("#Chr\tStart\tEnd\t~{sample_id}\n")
    for w in merged:
        for b in range(w["start"] // bin_size, w["end"] // bin_size):
            value = w["direct"].get(b, 0.0) if pre_binned else weighted_median(w["runs"].get(b, []), bin_size)
            text_value = "%d" % value if float(value).is_integer() else "%.2f" % value
            out.write("%s\t%d\t%d\t%s\n" % (w["chrom"], b * bin_size, b * bin_size + bin_size, text_value))
CODE
    >>>

    output {
        File binned_depth = "~{prefix}.region_depth.tsv"
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 1,
        mem_gb: 4,
        disk_gb: ceil(size(per_base_bed, "GB")) + 10,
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

task PasteBatch {
    input {
        Array[File] sample_columns
        String prefix
        String docker
        RuntimeAttr? runtime_attr_override
    }

    command <<<
        set -euo pipefail

        n=~{length(sample_columns)}
        fields=$(seq 4 4 $((4 * n)) | paste -sd, -)
        paste $(cat ~{write_lines(sample_columns)}) | cut -f"$fields" > ~{prefix}.depth_columns.tsv
    >>>

    output {
        File depth_columns = "~{prefix}.depth_columns.tsv"
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 1,
        mem_gb: 2,
        disk_gb: 3 * ceil(size(sample_columns, "GB")) + 10,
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

task PasteColumns {
    input {
        File coordinates
        Array[File] depth_columns
        String prefix
        String docker
        RuntimeAttr? runtime_attr_override
    }

    command <<<
        set -euo pipefail

        cut -f1-3 ~{coordinates} > coords.tsv
        paste coords.tsv $(cat ~{write_lines(depth_columns)}) > ~{prefix}.region_depth_matrix.bed
        bgzip ~{prefix}.region_depth_matrix.bed
        tabix -p bed ~{prefix}.region_depth_matrix.bed.gz
    >>>

    output {
        File matrix = "~{prefix}.region_depth_matrix.bed.gz"
        File matrix_idx = "~{prefix}.region_depth_matrix.bed.gz.tbi"
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 1,
        mem_gb: 2,
        disk_gb: 3 * ceil(size(depth_columns, "GB")) + 10,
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
