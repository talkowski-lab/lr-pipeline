version 1.0

# Cohort binned-coverage matrix restricted to a list of target regions, built straight from per-base mosdepth
# BEDs. Each sample's BED is sliced by tabix to every region plus a flank and binned at bin_size by taking the
# median depth per bin, unless it is already binned; the per-sample columns are then pasted into one matrix:
#   #Chr  Start  End  <sample1>  <sample2>  ...
# Bins are anchored at multiples of bin_size and coordinates are 0-based half-open, so the matrix has the same
# grid and the same binning rule as the whole-genome one CreateCohortDepthFiles builds, and can be used wherever
# that matrix is used. Only the target windows are read, so the cost scales with the regions, not the genome.
# Pasting is done in two stages, paste_batch_size samples per shard and then once across the shards, so a cohort
# of any size stays within the open-file limit and the per-sample column extraction runs in parallel.
# The target set is given either as contigs, each taken whole from ref_fai, or as a list of regions BEDs, or as
# both; the whole pipeline runs once per contig and once per BED, writing one matrix for each, named after it.

import "../utils/Structs.wdl"

workflow CreateRegionDepthMatrix {
    input {
        Array[File] per_base_beds
        Array[File] per_base_bed_idxs = []
        Array[String] sample_ids
        Array[File] regions_beds = []
        Array[String] contigs = []
        String prefix

        Int flank_bp = 0
        Int bin_size = 100
        Boolean pre_binned = false
        Int paste_batch_size = 100

        File? ref_fai

        String utils_docker

        RuntimeAttr? runtime_attr_make_regions
        RuntimeAttr? runtime_attr_bin
        RuntimeAttr? runtime_attr_paste_batch
        RuntimeAttr? runtime_attr_paste
    }

    parameter_meta {
        per_base_beds: "Per-sample coverage, one file per sample, same order as sample_ids: per-base, or already binned at bin_size when pre_binned is set. A 0-based BED, or a GATK read-counts TSV whose @ headers are dropped and whose 1-based starts are shifted; plain or gzipped, and compressed and indexed in the task unless an index is given"
        per_base_bed_idxs: "The tabix index (.csi or .tbi) of each bgzipped BED, same order; left empty, or for a BED compressed in the task, each BED is indexed in the task"
        sample_ids: "Sample IDs, in the order of per_base_beds; they become the matrix columns"
        regions_beds: "Target regions, one BED per matrix: chrom, start, end, 0-based half-open. Further columns and '#' lines are ignored. One matrix is built per BED, named <prefix>.<bed name>"
        contigs: "Contigs to take whole, from ref_fai: one matrix is built per contig, named <prefix>.<contig>. Combines with regions_beds; set one or both"
        flank_bp: "Flank added to each side of every region before binning"
        bin_size: "Bin width, bp; windows are snapped out to bin boundaries and overlapping windows merged"
        pre_binned: "The input BEDs are already binned at bin_size (mosdepth --by), so depths are taken as they are instead of re-binned"
        paste_batch_size: "Samples pasted per shard before the shards are pasted together; keep well under 1000"
        ref_fai: "Reference index the contig lengths are read from; required when contigs is set"
    }

    Int n_samples = length(per_base_beds)
    Int n_batches = (n_samples + paste_batch_size - 1) / paste_batch_size

    if (length(contigs) > 0) {
        call MakeContigRegions {
            input:
                ref_fai = select_first([ref_fai]),
                contigs = contigs,
                prefix = prefix,
                docker = utils_docker,
                runtime_attr_override = runtime_attr_make_regions
        }
    }
    Array[File] target_beds = flatten([select_first([MakeContigRegions.contig_beds, []]), regions_beds])

    Int n_beds = length(target_beds)

    scatter (bed_i in range(n_beds)) {
        String bed_prefix = prefix + "." + sub(basename(target_beds[bed_i]), "\\.(bed|tsv)$", "")
    }

    scatter (j in range(n_beds * n_samples)) {
        Int bin_bed = j / n_samples
        Int bin_sample = j - bin_bed * n_samples
        if (length(per_base_bed_idxs) > 0) {
            File sample_bed_idx = per_base_bed_idxs[bin_sample]
        }
        call BinSampleRegions {
            input:
                per_base_bed = per_base_beds[bin_sample],
                per_base_bed_idx = sample_bed_idx,
                sample_id = sample_ids[bin_sample],
                regions_bed = target_beds[bin_bed],
                flank_bp = flank_bp,
                bin_size = bin_size,
                pre_binned = pre_binned,
                prefix = bed_prefix[bin_bed] + "." + sample_ids[bin_sample],
                docker = utils_docker,
                runtime_attr_override = runtime_attr_bin
        }
    }

    scatter (k in range(n_beds * n_batches)) {
        Int batch_bed = k / n_batches
        Int batch_index = k - batch_bed * n_batches
        scatter (i in range(n_samples)) {
            Int member_index = batch_bed * n_samples + i
            if (i / paste_batch_size == batch_index) {
                File batch_member = BinSampleRegions.binned_depth[member_index]
            }
        }
        call PasteBatch {
            input:
                sample_columns = select_all(batch_member),
                prefix = bed_prefix[batch_bed] + ".batch_" + batch_index,
                docker = utils_docker,
                runtime_attr_override = runtime_attr_paste_batch
        }
    }

    scatter (b in range(n_beds)) {
        Int coordinates_index = b * n_samples
        scatter (k in range(n_beds * n_batches)) {
            if (k / n_batches == b) {
                File bed_column = PasteBatch.depth_columns[k]
            }
        }
        call PasteColumns {
            input:
                coordinates = BinSampleRegions.binned_depth[coordinates_index],
                depth_columns = select_all(bed_column),
                prefix = bed_prefix[b],
                docker = utils_docker,
                runtime_attr_override = runtime_attr_paste
        }
    }

    output {
        Array[File] region_depth_matrices = PasteColumns.matrix
        Array[File] region_depth_matrix_idxs = PasteColumns.matrix_idx
    }
}

task MakeContigRegions {
    input {
        File ref_fai
        Array[String] contigs
        String prefix
        String docker
        RuntimeAttr? runtime_attr_override
    }

    command <<<
        set -euo pipefail

        mkdir -p ~{prefix}_regions
        awk -v OFS='\t' -v dir="~{prefix}_regions" \
            'NR == FNR {keep[$1]; next} $1 in keep {print $1, 0, $2 > (dir "/" $1 ".bed")}' \
            ~{write_lines(contigs)} ~{ref_fai}
    >>>

    output {
        Array[File] contig_beds = glob("~{prefix}_regions/*.bed")
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 1,
        mem_gb: 1,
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

        idx="~{default="" per_base_bed_idx}"
        case "~{per_base_bed}" in
            *.gz) reader="gzip -dc" ;;
            *) reader="cat"; idx="" ;;
        esac

        if [ -n "$idx" ]; then
            ln -s ~{per_base_bed} per_base.bed.gz
            case "$idx" in
                *.csi) ln -s "$idx" per_base.bed.gz.csi ;;
                *) ln -s "$idx" per_base.bed.gz.tbi ;;
            esac
        else
            $reader ~{per_base_bed} \
                | awk -F'\t' -v OFS='\t' '/^@/ {next} $1 == "CONTIG" {gatk = 1; next}
                    {print $1, gatk ? $2 - 1 : $2, $3, $4}' \
                | bgzip -c > per_base.bed.gz
            tabix -p bed per_base.bed.gz
        fi

        python3 <<CODE
import subprocess
import sys

bin_size = ~{bin_size}
flank = ~{flank_bp}
pre_binned = ~{true="True" false="False" pre_binned}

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

# Only the target windows are read out of the index, so the cost scales with the regions, not the genome.
for w in merged:
    region = "%s:%d-%d" % (w["chrom"], w["start"] + 1, w["end"])
    res = subprocess.run(["tabix", "per_base.bed.gz", region], capture_output=True, text=True)
    if res.returncode:
        sys.exit("tabix failed on %s: %s" % (region, res.stderr.strip()))
    for line in res.stdout.splitlines():
        f = line.split("\t")
        add_row(w, int(f[1]), int(f[2]), float(f[3]), line)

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
        disk_gb: 2 * ceil(size(per_base_bed, "GB")) + 10,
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
