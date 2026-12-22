version 1.0

# Merges one batch of per-sample TRGT VCFs with `trgt merge`, one job per contig (called by TRGTMerge for each batch).
# TRGTMergeBatchContig (scatter over contigs): extracts the contig from every sample VCF with the index (bcftools view -r),
# replaces the commas inside INFO/TRID with "|" (trgt merge rejects the comma-joined TRIDs TRGT writes for variation
# clusters; TRGTMerge restores them after the final merge) and runs trgt merge --contig -> <prefix>.<contig>.vcf.gz.
# A sample with no record on the contig is still listed in the merged header with missing genotypes.
# TabixVcfs (only when vcf_idxs is not given): indexes every sample VCF of the batch once with tabix, shared by all contig jobs.
# Outputs: Array[File] of per-contig batch VCFs and indexes, in the order of contigs.

import "../utils/Structs.wdl"

workflow TRGTMergeBatch {
    input {
        Array[File] vcfs
        Array[File]? vcf_idxs
        Array[String] contigs
        String prefix

        File ref_fa
        File ref_fai

        String trgt_docker

        RuntimeAttr? runtime_attr_tabix_vcfs
        RuntimeAttr? runtime_attr_merge_batch_contig
    }

    parameter_meta {
        vcfs: "Per-sample TRGT VCFs (bgzipped) of one batch"
        vcf_idxs: "Indexes of vcfs, same order (optional; when omitted every VCF is indexed with tabix)"
        contigs: "Contigs to merge; one output VCF per contig"
        prefix: "Prefix for output files"
        ref_fa: "Reference FASTA the TRGT calls were made on"
        ref_fai: "Index of ref_fa"
        trgt_docker: "Image with trgt, bcftools, bgzip and tabix"
    }

    if (!defined(vcf_idxs)) {
        call TabixVcfs {
            input:
                vcfs = vcfs,
                prefix = prefix,
                docker = trgt_docker,
                runtime_attr_override = runtime_attr_tabix_vcfs
        }
    }

    Array[File] batch_vcf_idxs = select_first([vcf_idxs, TabixVcfs.vcf_idxs])

    scatter (contig in contigs) {
        call TRGTMergeBatchContig {
            input:
                vcfs = vcfs,
                vcf_idxs = batch_vcf_idxs,
                contig = contig,
                ref_fa = ref_fa,
                ref_fai = ref_fai,
                prefix = "~{prefix}.~{contig}",
                docker = trgt_docker,
                runtime_attr_override = runtime_attr_merge_batch_contig
        }
    }

    output {
        Array[File] merged_vcfs = TRGTMergeBatchContig.merged_vcf
        Array[File] merged_vcf_idxs = TRGTMergeBatchContig.merged_vcf_idx
    }
}

task TabixVcfs {
    input {
        Array[File] vcfs
        String prefix
        String docker
        RuntimeAttr? runtime_attr_override
    }

    command <<<
        set -euo pipefail

        # numbered links keep the indexes in input order and apart when VCFs share a file name
        i=0
        while read -r vcf; do
            i=$((i + 1))
            name=$(printf "~{prefix}.sample_%06d.vcf.gz" "${i}")
            ln -s "${vcf}" "${name}"
            printf "%s\t%s\n" "${name}" "${vcf}" >> vcf_names.tsv
            echo "$(pwd)/${name}.tbi" >> vcf_idxs.txt
        done < ~{write_lines(vcfs)}

        xargs -P "$(nproc)" -n 2 sh -c \
            'tabix -f -p vcf "$0" || { echo "ERROR: could not index $1" >&2; exit 255; }' < vcf_names.tsv
        echo "indexed ${i} VCFs" >&2
    >>>

    output {
        Array[File] vcf_idxs = read_lines("vcf_idxs.txt")
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 4,
        mem_gb: 4,
        disk_gb: ceil(size(vcfs, "GB")) + 10,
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

task TRGTMergeBatchContig {
    input {
        Array[File] vcfs
        Array[File] vcf_idxs
        String contig
        File ref_fa
        File ref_fai
        String prefix
        String docker
        RuntimeAttr? runtime_attr_override
    }

    command <<<
        set -euo pipefail

        threads=$(nproc)

        # contig records of every sample VCF (index linked next to each VCF), TRID commas -> "|"
        paste ~{write_lines(vcfs)} ~{write_lines(vcf_idxs)} > vcf_idx_pairs.tsv
        i=0
        while IFS=$'\t' read -r vcf idx; do
            i=$((i + 1))
            ln -s "${vcf}" "sample_${i}.vcf.gz"
            ln -s "${idx}" "sample_${i}.vcf.gz.tbi"
            bcftools view -r ~{contig} "sample_${i}.vcf.gz" \
                | sed -E '/^#/!{:a;s/([\t;]TRID=[^;\t]*),/\1|/;ta}' \
                | bgzip -c > "input_${i}.vcf.gz" \
                || { echo "ERROR: could not read ~{contig} from sample ${i}: ${vcf} (index ${idx})" >&2; exit 1; }
            tabix -p vcf "input_${i}.vcf.gz"
            echo "input_${i}.vcf.gz" >> vcf_list.txt
        done < vcf_idx_pairs.tsv
        echo "~{contig}: ${i} sample VCFs" >&2

        trgt merge \
            --vcf-list vcf_list.txt \
            --contig ~{contig} \
            --genome ~{ref_fa} \
            --threads "${threads}" \
            --output-type z \
            --output ~{prefix}.vcf.gz
        tabix -p vcf ~{prefix}.vcf.gz
        echo "~{contig}: $(bcftools view -H ~{prefix}.vcf.gz | wc -l) merged records" >&2
    >>>

    output {
        File merged_vcf = "~{prefix}.vcf.gz"
        File merged_vcf_idx = "~{prefix}.vcf.gz.tbi"
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 2,
        mem_gb: 8,
        disk_gb: 2 * ceil(size(vcfs, "GB")) + ceil(size(ref_fa, "GB")) + 20,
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
