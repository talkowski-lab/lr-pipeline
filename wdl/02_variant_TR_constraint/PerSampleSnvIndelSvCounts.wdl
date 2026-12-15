version 1.0

# Per-sample counts of SNVs and of deletions / insertions in size bins, from per-contig VCFs (small-variant or SV).
# 1. CountPerContig (one job per VCF): keeps FILTER PASS sites when pass_only, splits multiallelic records into biallelic
#    ones (bcftools norm -m -any; all INFO fields but SVTYPE / SVLEN and all FORMAT fields but GT are dropped first, as
#    their per-allele values make the split run out of memory on multiallelic tandem-repeat records), drops
#    spanning-deletion (*) alleles, and counts, per sample, the variants the sample
#    carries: a GT with any non-reference allele (0/1, 1/1, ./1, 1|0, haploid 1) counts once. Carriers are selected with
#    GT~"[1-9]" rather than GT="alt", which skips partly missing genotypes such as ./1 (male chrX / chrY calls). A sample
#    with GT 1/2 at a multiallelic site counts once for each of the two split records.
#    Classes: SNV when REF and ALT are single bases; otherwise size = |len(ALT) - len(REF)|, DEL when ALT is shorter and
#    INS when it is longer. Symbolic alleles (<DEL>, <INS>, <INS:ME:ALU>, ...) take their class from INFO/SVTYPE (or the
#    ALT name when SVTYPE is absent) and their size from |INFO/SVLEN|. Other records (MNPs, DUP, INV, BND, CPX, symbolic
#    alleles without SVLEN) are not counted. Each DEL / INS is counted in every size bin that contains it.
# 2. SumPerSampleCountTables (Helpers.wdl): sums the per-contig counts per sample into one table.
# size_bins: comma-separated lo-hi ranges in bp, both ends inclusive; an empty hi means no upper limit ("50-" = 50 bp and
# above). Column names: n_snv, n_del_<lo>_<hi>bp, n_ins_<lo>_<hi>bp, or n_del_<lo>bp_plus / n_ins_<lo>bp_plus.
#   Default (count_snvs = true, size_bins = "1-19,20-49,50-499,500-") -> sample n_snv n_del_1_19bp n_ins_1_19bp
#     n_del_20_49bp n_ins_20_49bp n_del_50_499bp n_ins_50_499bp n_del_500bp_plus n_ins_500bp_plus
#   SV VCFs alone: count_snvs = false (the 1-19 bp columns then hold any small indels the SV VCF contains, often 0).
# Output: one row per sample (all samples in the VCF headers, 0 where a sample carries nothing).

import "../utils/Structs.wdl"
import "../utils/Helpers.wdl"

workflow PerSampleSnvIndelSvCounts {
    input {
        Array[File] vcfs
        Array[File] vcf_idxs
        String prefix

        Boolean count_snvs = true
        String size_bins = "1-19,20-49,50-499,500-"
        Boolean pass_only = true

        String utils_docker

        RuntimeAttr? runtime_attr_count_per_contig
        RuntimeAttr? runtime_attr_sum_counts
    }

    parameter_meta {
        vcfs: "Per-contig VCFs (bgzipped), small variants or SVs"
        vcf_idxs: "Indexes of vcfs, same order"
        prefix: "Prefix for output files"
        count_snvs: "Add an n_snv column (true for small-variant VCFs, false for SV VCFs)"
        size_bins: "Comma-separated DEL / INS size bins in bp, lo-hi inclusive, empty hi = no upper limit (default 1-19,20-49,50-499,500-)"
        pass_only: "Count only FILTER == PASS records"
        utils_docker: "Image with bcftools, awk and python3"
    }

    scatter (i in range(length(vcfs))) {
        call CountPerContig {
            input:
                vcf = vcfs[i],
                vcf_idx = vcf_idxs[i],
                count_snvs = count_snvs,
                size_bins = size_bins,
                pass_only = pass_only,
                prefix = prefix + "." + basename(vcfs[i], ".vcf.gz"),
                docker = utils_docker,
                runtime_attr_override = runtime_attr_count_per_contig
        }
    }

    call Helpers.SumPerSampleCountTables {
        input:
            count_tsvs = CountPerContig.counts,
            prefix = prefix,
            docker = utils_docker,
            runtime_attr_override = runtime_attr_sum_counts
    }

    output {
        File per_sample_counts = SumPerSampleCountTables.per_sample_counts
        Array[File] per_contig_counts = CountPerContig.counts
    }
}

task CountPerContig {
    input {
        File vcf
        File vcf_idx
        Boolean count_snvs
        String size_bins
        Boolean pass_only
        String prefix
        String docker
        RuntimeAttr? runtime_attr_override
    }

    command <<<
        set -euo pipefail

        bcftools query -l ~{vcf} > samples.txt
        bcftools view -h ~{vcf} > header.txt
        svtype="."
        svlen="."
        if grep -q '^##INFO=<ID=SVTYPE,' header.txt; then svtype="%INFO/SVTYPE"; fi
        if grep -q '^##INFO=<ID=SVLEN,' header.txt; then svlen="%INFO/SVLEN"; fi

        # drop every INFO field but SVTYPE / SVLEN and every FORMAT field but GT before splitting: per-allele and
        # per-genotype fields (PL, AD, ALLR, MC, ...) of tandem-repeat records with hundreds of alleles make
        # bcftools norm -m -any run out of memory
        info_drop=$( (grep '^##INFO=<ID=' header.txt || true) | sed -E 's/^##INFO=<ID=([^,>]+).*/INFO\/\1/' \
            | (grep -vxE 'INFO/(SVTYPE|SVLEN)' || true) | paste -sd, -)
        format_drop=$( (grep '^##FORMAT=<ID=' header.txt || true) | sed -E 's/^##FORMAT=<ID=([^,>]+).*/FORMAT\/\1/' \
            | (grep -vx 'FORMAT/GT' || true) | paste -sd, -)
        drop=$(printf '%s,%s' "${info_drop}" "${format_drop}" | sed -E 's/^,+//; s/,+$//')
        strip=(bcftools view -Ou)
        if [ -n "${drop}" ]; then strip=(bcftools annotate -x "${drop}" -Ou); fi

        # one line per record with at least one carrier: REF ALT SVTYPE SVLEN, then SAMPLE=GT per carrier
        bcftools view ~{if pass_only then "-f PASS" else ""} -Ou ~{vcf} \
            | "${strip[@]}" \
            | bcftools norm -m -any -Ou \
            | bcftools view -e 'ALT="*"' -Ou \
            | bcftools query -i 'GT~"[1-9]"' -f "%REF\t%ALT\t${svtype}\t${svlen}[\t%SAMPLE=%GT]\n" \
            | awk -F'\t' -v count_snvs="~{count_snvs}" -v bins="~{size_bins}" -v sample_list=samples.txt '
                BEGIN {
                    nb = split(bins, b, ",")
                    for (k = 1; k <= nb; k++) {
                        split(b[k], r, "-")
                        lo[k] = r[1] + 0
                        hi[k] = (r[2] == "" ? -1 : r[2] + 0)
                        name[k] = (hi[k] < 0 ? lo[k] "bp_plus" : lo[k] "_" hi[k] "bp")
                    }
                    while ((getline s < sample_list) > 0) order[++ns] = s
                }
                {
                    ref = $1; alt = $2; t = ""; len = 0
                    if (alt ~ /^</) {
                        st = $3
                        if (st == "." || st == "") { st = alt; gsub(/[<>]/, "", st) }
                        sub(/:.*/, "", st)
                        if (st != "DEL" && st != "INS") next
                        sl = $4
                        sub(/,.*/, "", sl)
                        if (sl == "." || sl == "") next
                        len = sl + 0
                        if (len < 0) len = -len
                        t = st
                    } else if (length(ref) == 1 && length(alt) == 1) {
                        t = "SNV"
                    } else if (length(alt) < length(ref)) {
                        t = "DEL"; len = length(ref) - length(alt)
                    } else if (length(alt) > length(ref)) {
                        t = "INS"; len = length(alt) - length(ref)
                    } else {
                        next
                    }
                    nk = 0
                    if (t == "SNV") {
                        if (count_snvs != "true") next
                        key[++nk] = "n_snv"
                    } else {
                        for (k = 1; k <= nb; k++)
                            if (len >= lo[k] && (hi[k] < 0 || len <= hi[k])) key[++nk] = "n_" tolower(t) "_" name[k]
                        if (nk == 0) next
                    }
                    for (i = 5; i <= NF; i++) {
                        p = index($i, "=")
                        g = substr($i, p + 1)
                        if (g !~ /[1-9]/) continue
                        s = substr($i, 1, p - 1)
                        for (k = 1; k <= nk; k++) n[s, key[k]]++
                    }
                }
                END {
                    nc = 0
                    if (count_snvs == "true") col[++nc] = "n_snv"
                    for (k = 1; k <= nb; k++) { col[++nc] = "n_del_" name[k]; col[++nc] = "n_ins_" name[k] }
                    printf "sample"
                    for (c = 1; c <= nc; c++) printf "\t%s", col[c]
                    printf "\n"
                    for (j = 1; j <= ns; j++) {
                        printf "%s", order[j]
                        for (c = 1; c <= nc; c++) printf "\t%d", n[order[j], col[c]] + 0
                        printf "\n"
                    }
                }
            ' > ~{prefix}.counts.tsv
        echo "~{basename(vcf)}: $(($(wc -l < ~{prefix}.counts.tsv) - 1)) samples" >&2
    >>>

    output {
        File counts = "~{prefix}.counts.tsv"
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 2,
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
