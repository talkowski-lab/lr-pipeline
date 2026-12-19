version 1.0

# Binned read counts for a list of samples in one run. Each sample's combined per-base mosdepth BED is sliced
# by contig with tabix, every contig binned in its own shard, and the shards merged back into that sample's
# GATK-style counts file, so a cohort is processed with one workflow instead of one per sample while the work
# inside each sample still fans out across contigs. Inputs are flat arrays, one entry per sample, because a
# Terra set expression flattens a nested array attribute and cannot supply Array[Array[File]].

import "CreateReadCountsFile.wdl"
import "../utils/Structs.wdl"

workflow CreateSampleReadCountsBatch {
    input {
        Array[File] mosdepth_bed_files
        Array[File] mosdepth_bed_indices
        Array[String] sample_ids
        File ref_dict
        Array[String] contigs
        String prefix

        Int bin_size

        String utils_docker

        RuntimeAttr? runtime_attr_bin
        RuntimeAttr? runtime_attr_merge
    }

    parameter_meta {
        mosdepth_bed_files: "One combined per-base mosdepth BED per sample, bgzipped, same order as sample_ids"
        mosdepth_bed_indices: "The tabix index of each combined BED, same order"
        sample_ids: "Sample IDs, in the order of mosdepth_bed_files"
        ref_dict: "Reference sequence dictionary whose @ lines head every counts file"
        contigs: "Contigs binned for every sample, each in its own shard"
        bin_size: "Bin width, bp"
    }

    scatter (s in range(length(sample_ids))) {
        scatter (contig in contigs) {
            call BinContigCounts {
                input:
                    mosdepth_bed = mosdepth_bed_files[s],
                    mosdepth_bed_idx = mosdepth_bed_indices[s],
                    contig = contig,
                    bin_size = bin_size,
                    prefix = "~{prefix}.~{sample_ids[s]}.~{contig}",
                    docker = utils_docker,
                    runtime_attr_override = runtime_attr_bin
            }
        }

        call CreateReadCountsFile.MergeBinnedCounts {
            input:
                binned_counts = BinContigCounts.binned_counts,
                binned_counts_indices = BinContigCounts.binned_counts_idx,
                ref_dict = ref_dict,
                sample_id = sample_ids[s],
                prefix = "~{prefix}.~{sample_ids[s]}.counts",
                docker = utils_docker,
                runtime_attr_override = runtime_attr_merge
        }
    }

    output {
        Array[File] binned_read_counts = MergeBinnedCounts.merged_counts
    }
}

task BinContigCounts {
    input {
        File mosdepth_bed
        File mosdepth_bed_idx
        String contig
        Int bin_size
        String prefix
        String docker
        RuntimeAttr? runtime_attr_override
    }

    command <<<
        set -euo pipefail

        ln -s ~{mosdepth_bed} per_base.bed.gz
        case "~{mosdepth_bed_idx}" in
            *.csi) ln -s ~{mosdepth_bed_idx} per_base.bed.gz.csi ;;
            *) ln -s ~{mosdepth_bed_idx} per_base.bed.gz.tbi ;;
        esac

        tabix per_base.bed.gz ~{contig} | python3 <<CODE
import sys
from statistics import median

contig = "~{contig}"
bin_size = ~{bin_size}

bins = {}
for line in sys.stdin:
    parts = line.rstrip("\n").split("\t")
    start, end, coverage = int(parts[1]), int(parts[2]), int(float(parts[3]))
    start_bin = (start // bin_size) * bin_size
    end_bin = ((end - 1) // bin_size) * bin_size
    for bin_start in range(start_bin, end_bin + bin_size, bin_size):
        overlap = min(end, bin_start + bin_size) - max(start, bin_start)
        if overlap > 0:
            bins.setdefault(bin_start, []).extend([coverage] * overlap)

with open("~{prefix}.tsv", "w") as out:
    for bin_start in sorted(bins.keys()):
        if len(bins[bin_start]) == bin_size:
            out.write("%s\t%d\t%d\t%d\n" % (contig, bin_start + 1, bin_start + bin_size, int(median(bins[bin_start]))))
CODE

        bgzip ~{prefix}.tsv
        tabix -s 1 -b 2 -e 3 ~{prefix}.tsv.gz
    >>>

    output {
        File binned_counts = "~{prefix}.tsv.gz"
        File binned_counts_idx = "~{prefix}.tsv.gz.tbi"
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 1,
        mem_gb: 8,
        disk_gb: ceil(size(mosdepth_bed, "GB")) + 20,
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
