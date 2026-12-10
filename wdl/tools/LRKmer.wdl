version 1.0

import "../utils/Structs.wdl"

workflow LRKmer {
    input {
        File? input_bam
        File? input_fastq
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
    }

    if (defined(input_bam)) {
        call BamToFastq {
            input:
                input_bam = select_first([input_bam]),
                threads = threads,
                prefix = prefix,
                docker = lrkmer_docker,
                runtime_attr_override = runtime_attr_bam_to_fastq
        }
    }

    call RunLRKmer {
        input:
            input_fastq = select_first([BamToFastq.fastq, input_fastq]),
            batch_size = batch_size,
            extra_args = extra_args,
            lrkmer_script = lrkmer_script,
            msy_kmers_json = msy_kmers_json,
            cache_tar = cache_tar,
            threads = threads,
            prefix = prefix,
            docker = lrkmer_docker,
            runtime_attr_override = runtime_attr_run_lrkmer
    }

    output {
        File lrkmer_json = RunLRKmer.lrkmer_json
        File? lrkmer_csv = RunLRKmer.lrkmer_csv
        File? lrkmer_msy_counts = RunLRKmer.lrkmer_msy_counts
    }
}

task BamToFastq {
    input {
        File input_bam
        Int threads
        String prefix
        String docker
        RuntimeAttr? runtime_attr_override
    }

    command <<<
        set -euo pipefail

        samtools fastq \
            -@ ~{threads} \
            -F 0x900 \
            -c 6 \
            -0 ~{prefix}.fastq.gz \
            ~{input_bam}
    >>>

    output {
        File fastq = "~{prefix}.fastq.gz"
    }

    RuntimeAttr default_attr = object {
        cpu_cores: threads,
        mem_gb: 4,
        disk_gb: 3 * ceil(size(input_bam, "GB")) + 10,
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

task RunLRKmer {
    input {
        File input_fastq
        Int batch_size
        String extra_args
        File lrkmer_script
        File msy_kmers_json
        File cache_tar
        Int threads
        String prefix
        String docker
        RuntimeAttr? runtime_attr_override
    }

    command <<<
        set -euo pipefail

        mkdir -p cache tmp
        tar -xf ~{cache_tar} -C cache --strip-components 1
        cp ~{lrkmer_script} LRKmer.py

        python3 LRKmer.py \
            --input ~{input_fastq} \
            --out ~{prefix}.json \
            --sample ~{prefix} \
            --msy-kmers ~{msy_kmers_json} \
            --cache-dir cache \
            --y-specific-mask cache/Y_specific_mask_k24.npy \
            --temp-dir tmp \
            --threads ~{threads} \
            --batch-size ~{batch_size} \
            ~{extra_args}
    >>>

    output {
        File lrkmer_json = "~{prefix}.json"
        File? lrkmer_csv = "~{prefix}.csv"
        File? lrkmer_msy_counts = "~{prefix}.msy_counts.npz"
    }

    RuntimeAttr default_attr = object {
        cpu_cores: threads,
        mem_gb: 16,
        disk_gb: 2 * ceil(size(input_fastq, "GB")) + 2 * ceil(size(cache_tar, "GB")) + 20,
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
