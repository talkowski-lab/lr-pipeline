version 1.0

import "../utils/Structs.wdl"
import "LRKmer.wdl"

workflow LRKmerSampleSet {
    input {
        Array[File] input_bams
        Array[String] sample_ids
        String prefix

        Int batch_size = 512
        String extra_args = ""

        File lrkmer_script
        File msy_kmers_json
        File cache_tar

        String lrkmer_docker
        Int threads = 4

        RuntimeAttr? runtime_attr_bam_to_fastq
        RuntimeAttr? runtime_attr_run_lrkmer
        RuntimeAttr? runtime_attr_merge_lrkmer_jsons
    }

    scatter (i in range(length(input_bams))) {
        call LRKmer.LRKmer as LRKmerPerSample {
            input:
                input_bam = input_bams[i],
                prefix = sample_ids[i],
                batch_size = batch_size,
                extra_args = extra_args,
                lrkmer_script = lrkmer_script,
                msy_kmers_json = msy_kmers_json,
                cache_tar = cache_tar,
                lrkmer_docker = lrkmer_docker,
                threads = threads,
                runtime_attr_bam_to_fastq = runtime_attr_bam_to_fastq,
                runtime_attr_run_lrkmer = runtime_attr_run_lrkmer
        }
    }

    call MergeLRKmerJsons {
        input:
            lrkmer_jsons = LRKmerPerSample.lrkmer_json,
            prefix = prefix,
            docker = lrkmer_docker,
            runtime_attr_override = runtime_attr_merge_lrkmer_jsons
    }

    output {
        Array[File] lrkmer_jsons = LRKmerPerSample.lrkmer_json
        File lrkmer_summary_tsv = MergeLRKmerJsons.summary_tsv
    }
}

task MergeLRKmerJsons {
    input {
        Array[File] lrkmer_jsons
        String prefix
        String docker
        RuntimeAttr? runtime_attr_override
    }

    command <<<
        set -euo pipefail

        python3 - ~{prefix}.LRKmer_summary.tsv ~{sep=" " lrkmer_jsons} <<'EOF'
import json
import sys

import pandas as pd

rows = []
for path in sys.argv[2:]:
    with open(path) as handle:
        d = json.load(handle)
    for cutoff, est in d["estimates"].items():
        row = {"sample": d["sample"], "cutoff": float(cutoff), "MSY_depth": d["MSY_depth"],
               "FASTQ_records": d["input_statistics"]["FASTQ_records"],
               "FASTQ_bases": d["input_statistics"]["FASTQ_bases"]}
        row.update(est)
        rows.append(row)
pd.DataFrame(rows).sort_values(["sample", "cutoff"]).to_csv(sys.argv[1], sep="\t", index=False, na_rep="NA")
EOF
    >>>

    output {
        File summary_tsv = "~{prefix}.LRKmer_summary.tsv"
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 1,
        mem_gb: 2,
        disk_gb: ceil(size(lrkmer_jsons, "GB")) + 5,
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
