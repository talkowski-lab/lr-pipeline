version 1.0

import "../utils/Structs.wdl"
import "../utils/Helpers.wdl"

# Add allele frequencies per genetic ancestry group to a cohort VCF.
# 1. AnnotateContig, scattered over contigs: reads one contig of the VCF (dropping exclude_samples when given), computes
#    AN, AC, AF, AC_Het and AC_Hom for each group in sample_groups (two columns: sample, group, e.g. the assigned ancestry
#    from PcaAncestryTwoStudies) with bcftools +fill-tags, and writes them into the INFO field as <TAG>_<group>.
#    Samples missing from sample_groups are counted in no group. Genotypes that are 0/0 with no depth (FORMAT/DP 0 or
#    missing) and no PL are treated as missing while counting, which matches how GATK joint genotyping computes AN;
#    the genotypes written out are not changed. When exclude_samples is given, the cohort-wide AN, AC and AF are
#    recomputed over the remaining samples; otherwise they are left as they are.
# 2. ConcatVcfs: joins the contigs into one indexed VCF.

workflow AnnotateAfByAncestry {
    input {
        File vcf
        File vcf_idx
        Array[String] contigs
        String prefix

        File sample_groups
        File? exclude_samples

        String bcftools_docker = "quay.io/biocontainers/bcftools:1.19--h8b25389_1"

        RuntimeAttr? runtime_attr_annotate_contig
        RuntimeAttr? runtime_attr_concat_vcfs
    }

    scatter (contig in contigs) {
        call AnnotateContig {
            input:
                vcf = vcf,
                vcf_idx = vcf_idx,
                contig = contig,
                sample_groups = sample_groups,
                exclude_samples = exclude_samples,
                prefix = prefix + "." + contig,
                docker = bcftools_docker,
                runtime_attr_override = runtime_attr_annotate_contig
        }
    }

    call Helpers.ConcatVcfs {
        input:
            vcfs = AnnotateContig.annotated_vcf,
            vcf_idxs = AnnotateContig.annotated_vcf_idx,
            allow_overlaps = false,
            naive = true,
            prefix = prefix,
            docker = bcftools_docker,
            runtime_attr_override = runtime_attr_concat_vcfs
    }

    output {
        File annotated_vcf = ConcatVcfs.concat_vcf
        File annotated_vcf_idx = ConcatVcfs.concat_vcf_idx
        Array[File] group_counts = AnnotateContig.group_counts
    }
}

task AnnotateContig {
    input {
        File vcf
        File vcf_idx
        String contig
        File sample_groups
        File? exclude_samples
        String prefix
        String docker
        RuntimeAttr? runtime_attr_override
    }

    command <<<
        set -euo pipefail

        exclude_arg="~{if defined(exclude_samples) then "--force-samples -S ^" + select_first([exclude_samples]) else ""}"
        cut -f2 ~{sample_groups} | sort | uniq -c | awk '{print $2 "\t" $1}' > ~{prefix}.group_counts.tsv
        cols=""
        for g in $(cut -f1 ~{prefix}.group_counts.tsv); do
            for t in AN AC AF AC_Het AC_Hom; do
                cols="${cols:+$cols,}INFO/${t}_${g}"
            done
        done
        if [[ -n "$exclude_arg" ]]; then
            cols="INFO/AN,INFO/AC,INFO/AF,${cols}"
        fi

        bcftools view -r ~{contig} $exclude_arg -Ou ~{vcf} \
            | bcftools +setGT -Ou -- -t q -n . -i '(FMT/DP=0 | FMT/DP=".") & FMT/PL="."' \
            | bcftools +fill-tags -Ou -- -S ~{sample_groups} -t AN,AC,AF,AC_Het,AC_Hom \
            | bcftools view -G -Oz -o tags.vcf.gz
        bcftools index -t tags.vcf.gz

        bcftools annotate -r ~{contig} -a tags.vcf.gz -c "$cols" -Ou ~{vcf} \
            | bcftools view -I $exclude_arg -Oz -o ~{prefix}.vcf.gz
        bcftools index -t ~{prefix}.vcf.gz
    >>>

    output {
        File annotated_vcf = "~{prefix}.vcf.gz"
        File annotated_vcf_idx = "~{prefix}.vcf.gz.tbi"
        File group_counts = "~{prefix}.group_counts.tsv"
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 1,
        mem_gb: 4,
        disk_gb: 2 * ceil(size(vcf, "GB")) + 10,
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
