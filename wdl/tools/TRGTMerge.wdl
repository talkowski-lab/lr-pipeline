version 1.0

# Merges per-sample TRGT VCFs (phased or unphased) into cohort VCFs with `trgt merge`, one VCF per contig (no genome-wide
# concatenation). Revised from archive/wdl/tools/TRGTMerge.wdl.
# TRGTMergeContig (one job per contig): extracts the contig from every sample VCF (bcftools view -r, using its index),
# replaces the commas inside INFO/TRID with "|" (trgt merge rejects the comma-joined TRIDs TRGT writes for variation
# clusters), runs trgt merge on the contig, restores the commas and writes <prefix>.<contig>.trgt_merged.vcf.gz + .tbi.
# A sample with no record on a contig is still listed in the merged header with missing genotypes.
# Outputs: Array[File] of per-contig merged VCFs and indexes, in the order of contigs.

import "../utils/Structs.wdl"

workflow TRGTMerge {
    input {
        Array[File] vcfs
        Array[File] vcf_idxs
        Array[String] contigs
        String prefix

        File ref_fa
        File ref_fai

        String trgt_docker

        RuntimeAttr? runtime_attr_merge
    }

    parameter_meta {
        vcfs: "Per-sample TRGT VCFs (bgzipped), phased or unphased"
        vcf_idxs: "Indexes of vcfs, same order"
        contigs: "Contigs to merge; one output VCF per contig"
        prefix: "Prefix for output files"
        ref_fa: "Reference FASTA the TRGT calls were made on"
        ref_fai: "Index of ref_fa"
        trgt_docker: "Image with trgt, bcftools, bgzip and tabix"
    }

    scatter (contig in contigs) {
        call TRGTMergeContig {
            input:
                vcfs = vcfs,
                vcf_idxs = vcf_idxs,
                contig = contig,
                ref_fa = ref_fa,
                ref_fai = ref_fai,
                prefix = "~{prefix}.~{contig}.trgt_merged",
                docker = trgt_docker,
                runtime_attr_override = runtime_attr_merge
        }
    }

    output {
        Array[File] trgt_merged_vcfs = TRGTMergeContig.merged_vcf
        Array[File] trgt_merged_vcf_idxs = TRGTMergeContig.merged_vcf_idx
    }
}

task TRGTMergeContig {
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

        # index of each VCF next to it, so bcftools view -r can use it whatever directory the files were localized to
        paste ~{write_lines(vcfs)} ~{write_lines(vcf_idxs)} > vcf_idx_pairs.tsv
        i=0
        while IFS=$'\t' read -r vcf idx; do
            i=$((i + 1))
            ln -s "${vcf}" "sample_${i}.vcf.gz"
            ln -s "${idx}" "sample_${i}.vcf.gz.$( [[ "${idx}" == *.csi ]] && echo csi || echo tbi )"
            bcftools view -r ~{contig} "sample_${i}.vcf.gz" \
                | sed -E '/^#/!{:a;s/([\t;]TRID=[^;\t]*),/\1|/;ta}' \
                | bgzip -c > "input_${i}.vcf.gz"
            tabix -p vcf "input_${i}.vcf.gz"
            echo "input_${i}.vcf.gz" >> vcf_list.txt
        done < vcf_idx_pairs.tsv
        echo "~{contig}: ${i} sample VCFs" >&2

        trgt merge \
            --vcf-list vcf_list.txt \
            --contig ~{contig} \
            --genome ~{ref_fa} \
            --output-type v \
            --output merged.vcf

        sed -E '/^#/!{:a;s/([\t;]TRID=[^;\t]*)\|/\1,/;ta}' merged.vcf | bgzip -c > ~{prefix}.vcf.gz
        tabix -p vcf ~{prefix}.vcf.gz
        echo "~{contig}: $(bcftools view -H ~{prefix}.vcf.gz | wc -l) merged records" >&2
    >>>

    output {
        File merged_vcf = "~{prefix}.vcf.gz"
        File merged_vcf_idx = "~{prefix}.vcf.gz.tbi"
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 2,
        mem_gb: 16,
        disk_gb: 2 * ceil(size(vcfs, "GB")) + 20,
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
