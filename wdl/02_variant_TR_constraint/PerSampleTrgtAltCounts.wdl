version 1.0

# Per-sample counts of non-reference TRGT calls, from TRGT VCFs (per-sample VCFs or multi-sample / per-contig VCFs).
# 1. CountPerVcf (one job per VCF): optionally keeps FILTER PASS records, then for each sample in the VCF counts
#    n_alt_loci = catalog loci (records) whose GT carries at least one non-reference allele, and
#    n_alt_alleles = non-reference alleles in those GTs (0/1 and ./1 add 1; 1/1, 1/2 and 1|2 add 2; missing alleles add 0).
#    Records are not split, so a multiallelic locus counts once in n_alt_loci.
# 2. SumPerSampleCountTables (Helpers.wdl): sums the counts per sample across all VCFs into one table.
# Output: one row per sample (sample n_alt_loci n_alt_alleles; 0 where a sample carries no alternate allele).

import "../utils/Structs.wdl"
import "../utils/Helpers.wdl"

workflow PerSampleTrgtAltCounts {
    input {
        Array[File] vcfs
        Array[File] vcf_idxs
        String prefix

        Boolean pass_only = false

        String utils_docker

        RuntimeAttr? runtime_attr_count_per_vcf
        RuntimeAttr? runtime_attr_sum_counts
    }

    parameter_meta {
        vcfs: "TRGT VCFs (bgzipped): one per sample, or multi-sample / per-contig VCFs"
        vcf_idxs: "Indexes of vcfs, same order"
        prefix: "Prefix for output files"
        pass_only: "Count only FILTER == PASS records (TRGT leaves FILTER unset by default, so keep false for raw TRGT output)"
        utils_docker: "Image with bcftools, awk and python3"
    }

    scatter (i in range(length(vcfs))) {
        call CountPerVcf {
            input:
                vcf = vcfs[i],
                vcf_idx = vcf_idxs[i],
                pass_only = pass_only,
                prefix = prefix + "." + basename(vcfs[i], ".vcf.gz"),
                docker = utils_docker,
                runtime_attr_override = runtime_attr_count_per_vcf
        }
    }

    call Helpers.SumPerSampleCountTables {
        input:
            count_tsvs = CountPerVcf.counts,
            prefix = prefix,
            docker = utils_docker,
            runtime_attr_override = runtime_attr_sum_counts
    }

    output {
        File per_sample_counts = SumPerSampleCountTables.per_sample_counts
        Array[File] per_vcf_counts = CountPerVcf.counts
    }
}

task CountPerVcf {
    input {
        File vcf
        File vcf_idx
        Boolean pass_only
        String prefix
        String docker
        RuntimeAttr? runtime_attr_override
    }

    command <<<
        set -euo pipefail

        bcftools query -l ~{vcf} > samples.txt

        # one line per record with at least one carrier: SAMPLE=GT per carrier
        bcftools view ~{if pass_only then "-f PASS" else ""} -Ou ~{vcf} \
            | bcftools query -i 'GT~"[1-9]"' -f '[%SAMPLE=%GT\t]\n' \
            | awk -F'\t' -v sample_list=samples.txt '
                BEGIN {
                    while ((getline s < sample_list) > 0) order[++ns] = s
                }
                {
                    for (i = 1; i <= NF; i++) {
                        if ($i == "") continue
                        p = index($i, "=")
                        s = substr($i, 1, p - 1)
                        na = split(substr($i, p + 1), a, /[\/|]/)
                        alt = 0
                        for (j = 1; j <= na; j++) if (a[j] != "." && a[j] != "0") alt++
                        if (alt == 0) continue
                        loci[s]++
                        alleles[s] += alt
                    }
                }
                END {
                    print "sample\tn_alt_loci\tn_alt_alleles"
                    for (j = 1; j <= ns; j++) printf "%s\t%d\t%d\n", order[j], loci[order[j]] + 0, alleles[order[j]] + 0
                }
            ' > ~{prefix}.counts.tsv
        echo "~{basename(vcf)}: $(($(wc -l < ~{prefix}.counts.tsv) - 1)) samples" >&2
    >>>

    output {
        File counts = "~{prefix}.counts.tsv"
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 1,
        mem_gb: 4,
        disk_gb: ceil(size(vcf, "GB")) + 10,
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
