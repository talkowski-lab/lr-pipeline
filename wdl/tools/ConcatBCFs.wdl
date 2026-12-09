version 1.0

import "../utils/Structs.wdl"

workflow ConcatBCFs {
    meta {
        description: "Concatenate an ordered set of per-contig GLNexus BCFs into a single indexed VCF. Recovery/finalize step for a GLNexus run whose per-contig GLNexusJointCall shards already succeeded; skips re-running joint calling."
    }

    parameter_meta {
        bcfs: "Per-contig BCFs to concatenate, already in the desired output (coordinate) order, e.g. the succeeded GLNexusJointCall shard-0..N PacBio.bcf files in shard order."
        prefix: "Prefix for the concatenated VCF and its index."
        glnexus_docker: "Docker image providing bcftools/bgzip/tabix (the GLNexus tasks' image works)."
        runtime_attr_concat: "Override runtime attributes for concatenation."
    }

    input {
        Array[File] bcfs
        String prefix

        String glnexus_docker

        RuntimeAttr? runtime_attr_concat
    }

    call ConcatVariants {
        input:
            variant_files = bcfs,
            num_cpus = 8,
            prefix = prefix,
            docker = glnexus_docker,
            runtime_attr_override = runtime_attr_concat
    }

    output {
        File joint_vcf = ConcatVariants.combined_vcf
        File joint_vcf_idx = ConcatVariants.combined_vcf_tbi
    }
}

task ConcatVariants {
    meta {
        description: "Concatenate VCFs/BCFs into a single .vcf.bgz file and index it."
    }

    input {
        Array[File] variant_files
        Int num_cpus = 8
        String prefix = "out"
        String docker
        RuntimeAttr? runtime_attr_override
    }

    # bgzipped VCF output can exceed the combined BCF input; localized inputs stay on
    # disk during processing, so budget for input + a larger output (~3x total).
    Int disk_size = 1 + 3 * ceil(size(variant_files, "GB"))
    String file_suffix = "vcf.bgz"

    command <<<
        set -euxo pipefail

        bcftools concat -n ~{sep=' ' variant_files} | bcftools view | bgzip -@ ~{num_cpus} -c > ~{prefix}.~{file_suffix}
        tabix -p vcf ~{prefix}.~{file_suffix}
    >>>

    output {
        File combined_vcf = "~{prefix}.~{file_suffix}"
        File combined_vcf_tbi = "~{prefix}.~{file_suffix}.tbi"
    }

    RuntimeAttr default_attr = object {
        cpu_cores: num_cpus,
        mem_gb: 16,
        disk_gb: disk_size,
        boot_disk_gb: 25,
        preemptible_tries: 1,
        max_retries: 1
    }
    RuntimeAttr runtime_attr = select_first([runtime_attr_override, default_attr])
    runtime {
        cpu: select_first([runtime_attr.cpu_cores, default_attr.cpu_cores])
        memory: select_first([runtime_attr.mem_gb, default_attr.mem_gb]) + " GiB"
        disks: "local-disk " + select_first([runtime_attr.disk_gb, default_attr.disk_gb]) + " SSD"
        bootDiskSizeGb: select_first([runtime_attr.boot_disk_gb, default_attr.boot_disk_gb])
        preemptible: select_first([runtime_attr.preemptible_tries, default_attr.preemptible_tries])
        maxRetries: select_first([runtime_attr.max_retries, default_attr.max_retries])
        docker: docker
    }
}
