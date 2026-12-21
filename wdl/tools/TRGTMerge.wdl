version 1.0

# Merges per-sample TRGT VCFs (phased or unphased) into cohort VCFs with `trgt merge`, one VCF per contig (no genome-wide
# concatenation), in two levels so that large cohorts (e.g. 12K samples) fit in one job each.
# SplitIntoBatches: splits the sample VCFs into consecutive batches of batch_size (a single batch when the cohort is smaller).
# TRGTMergeBatch (one job per batch): replaces the commas inside INFO/TRID with "|" in every sample VCF (trgt merge rejects
# the comma-joined TRIDs TRGT writes for variation clusters), then runs trgt merge once per contig -> one batch VCF per contig.
# TRGTMergeBatches (one job per contig): trgt merge of the batch VCFs of that contig (merging already-merged multi-sample VCFs
# gives the same records as merging all samples at once), restores the commas and writes <prefix>.<contig>.trgt_merged.vcf.gz.
# A sample with no record on a contig is still listed in the merged header with missing genotypes.
# Outputs: Array[File] of per-contig merged VCFs and indexes, in the order of contigs.

import "../utils/Structs.wdl"

workflow TRGTMerge {
    input {
        Array[File] vcfs
        Array[File] vcf_idxs
        Array[String] contigs
        String prefix

        Int batch_size = 1000

        File ref_fa
        File ref_fai

        String trgt_docker

        RuntimeAttr? runtime_attr_split_batches
        RuntimeAttr? runtime_attr_merge_batch
        RuntimeAttr? runtime_attr_merge
    }

    parameter_meta {
        vcfs: "Per-sample TRGT VCFs (bgzipped), phased or unphased"
        vcf_idxs: "Indexes of vcfs, same order"
        contigs: "Contigs to merge; one output VCF per contig"
        prefix: "Prefix for output files"
        batch_size: "Samples merged per batch in the first level (default 1000)"
        ref_fa: "Reference FASTA the TRGT calls were made on"
        ref_fai: "Index of ref_fa"
        trgt_docker: "Image with trgt, bcftools, bgzip and tabix"
    }

    call SplitIntoBatches {
        input:
            vcfs = vcfs,
            vcf_idxs = vcf_idxs,
            batch_size = batch_size,
            prefix = prefix,
            docker = trgt_docker,
            runtime_attr_override = runtime_attr_split_batches
    }

    scatter (i in range(length(SplitIntoBatches.vcf_batches))) {
        call TRGTMergeBatch {
            input:
                vcfs = SplitIntoBatches.vcf_batches[i],
                vcf_idxs = SplitIntoBatches.vcf_idx_batches[i],
                contigs = contigs,
                ref_fa = ref_fa,
                ref_fai = ref_fai,
                prefix = "~{prefix}.batch~{i}",
                docker = trgt_docker,
                runtime_attr_override = runtime_attr_merge_batch
        }
    }

    Array[Array[File]] batch_vcfs_by_contig = transpose(TRGTMergeBatch.merged_vcfs)
    Array[Array[File]] batch_vcf_idxs_by_contig = transpose(TRGTMergeBatch.merged_vcf_idxs)

    scatter (j in range(length(contigs))) {
        call TRGTMergeBatches {
            input:
                vcfs = batch_vcfs_by_contig[j],
                vcf_idxs = batch_vcf_idxs_by_contig[j],
                contig = contigs[j],
                ref_fa = ref_fa,
                ref_fai = ref_fai,
                prefix = "~{prefix}.~{contigs[j]}.trgt_merged",
                docker = trgt_docker,
                runtime_attr_override = runtime_attr_merge
        }
    }

    output {
        Array[File] trgt_merged_vcfs = TRGTMergeBatches.merged_vcf
        Array[File] trgt_merged_vcf_idxs = TRGTMergeBatches.merged_vcf_idx
    }
}

task SplitIntoBatches {
    input {
        Array[String] vcfs
        Array[String] vcf_idxs
        Int batch_size
        String prefix
        String docker
        RuntimeAttr? runtime_attr_override
    }

    command <<<
        set -euo pipefail

        paste ~{write_lines(vcfs)} ~{write_lines(vcf_idxs)} \
            | awk -F '\t' -v n=~{batch_size} \
                -v vout=~{prefix}.vcf_batches.tsv -v iout=~{prefix}.vcf_idx_batches.tsv '
                {
                    b = int((NR - 1) / n)
                    if (count[b]++ > 0) {
                        v[b] = v[b] "\t" $1
                        x[b] = x[b] "\t" $2
                    } else {
                        v[b] = $1
                        x[b] = $2
                    }
                    if (b > last) last = b
                }
                END {
                    for (i = 0; i <= last; i++) {
                        print v[i] > vout
                        print x[i] > iout
                    }
                }'
        echo "$(wc -l < ~{prefix}.vcf_batches.tsv) batches of up to ~{batch_size} samples" >&2
    >>>

    output {
        Array[Array[String]] vcf_batches = read_tsv("~{prefix}.vcf_batches.tsv")
        Array[Array[String]] vcf_idx_batches = read_tsv("~{prefix}.vcf_idx_batches.tsv")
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

task TRGTMergeBatch {
    input {
        Array[File] vcfs
        Array[File] vcf_idxs
        Array[String] contigs
        File ref_fa
        File ref_fai
        String prefix
        String docker
        RuntimeAttr? runtime_attr_override
    }

    command <<<
        set -euo pipefail

        threads=$(nproc)

        # TRID commas -> "|" in every sample VCF; the commas are restored after the final merge
        paste ~{write_lines(vcfs)} ~{write_lines(vcf_idxs)} > vcf_idx_pairs.tsv
        i=0
        while IFS=$'\t' read -r vcf idx; do
            i=$((i + 1))
            bcftools view "${vcf}" \
                | sed -E '/^#/!{:a;s/([\t;]TRID=[^;\t]*),/\1|/;ta}' \
                | bgzip -c > "input_${i}.vcf.gz"
            tabix -p vcf "input_${i}.vcf.gz"
            echo "input_${i}.vcf.gz" >> vcf_list.txt
        done < vcf_idx_pairs.tsv
        echo "batch: ${i} sample VCFs" >&2

        while read -r contig; do
            trgt merge \
                --vcf-list vcf_list.txt \
                --contig "${contig}" \
                --genome ~{ref_fa} \
                --threads "${threads}" \
                --output-type z \
                --output "~{prefix}.${contig}.vcf.gz"
            tabix -p vcf "~{prefix}.${contig}.vcf.gz"
            echo "~{prefix}.${contig}.vcf.gz" >> merged_vcfs.txt
            echo "~{prefix}.${contig}.vcf.gz.tbi" >> merged_vcf_idxs.txt
            echo "${contig}: $(bcftools view -H "~{prefix}.${contig}.vcf.gz" | wc -l) merged records" >&2
        done < ~{write_lines(contigs)}
    >>>

    output {
        Array[File] merged_vcfs = read_lines("merged_vcfs.txt")
        Array[File] merged_vcf_idxs = read_lines("merged_vcf_idxs.txt")
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 4,
        mem_gb: 16,
        disk_gb: 3 * ceil(size(vcfs, "GB")) + ceil(size(ref_fa, "GB")) + 20,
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

task TRGTMergeBatches {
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

        # index next to each batch VCF, whatever directory the files were localized to
        paste ~{write_lines(vcfs)} ~{write_lines(vcf_idxs)} > vcf_idx_pairs.tsv
        i=0
        while IFS=$'\t' read -r vcf idx; do
            i=$((i + 1))
            ln -s "${vcf}" "batch_${i}.vcf.gz"
            ln -s "${idx}" "batch_${i}.vcf.gz.tbi"
            echo "batch_${i}.vcf.gz" >> vcf_list.txt
        done < vcf_idx_pairs.tsv
        echo "~{contig}: ${i} batch VCFs" >&2

        trgt merge \
            --vcf-list vcf_list.txt \
            --contig ~{contig} \
            --genome ~{ref_fa} \
            --threads "${threads}" \
            --force-single \
            --output-type v \
        | sed -E '/^#/!{:a;s/([\t;]TRID=[^;\t]*)\|/\1,/;ta}' \
        | bgzip -c -@ "${threads}" > ~{prefix}.vcf.gz
        tabix -p vcf ~{prefix}.vcf.gz
        echo "~{contig}: $(bcftools query -l ~{prefix}.vcf.gz | wc -l) samples, $(bcftools view -H ~{prefix}.vcf.gz | wc -l) merged records" >&2
    >>>

    output {
        File merged_vcf = "~{prefix}.vcf.gz"
        File merged_vcf_idx = "~{prefix}.vcf.gz.tbi"
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 4,
        mem_gb: 16,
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
