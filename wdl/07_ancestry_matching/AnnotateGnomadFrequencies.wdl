version 1.0

import "../utils/Structs.wdl"
import "../utils/Helpers.wdl"

# Add gnomAD allele frequencies to every variant of a cohort VCF whose CHROM:POS:REF:ALT matches a gnomAD record.
# 1. AnnotateContig, scattered over contigs: lists the VCF positions on the contig, joins them into fetch regions (gaps
#    <= site_merge_gap bp), reads only those regions of the public gnomAD sites VCF for the contig (default: gnomAD v4.1
#    joint exomes + genomes release over HTTPS with remote tabix, n_parallel batches of regions_per_batch regions at a
#    time, nothing downloaded in full), keeps the records at the VCF positions and writes the gnomAD FILTER and each
#    INFO field in gnomad_fields into INFO as gnomAD_FILTER and gnomAD_<field> (header descriptions copied from gnomAD).
#    A variant is annotated only when REF and ALT both match; the input should be biallelic and left-aligned like
#    gnomAD. Variants absent from gnomAD get no gnomAD fields. Genotypes and all other annotations are unchanged.
# 2. ConcatVcfs: joins the contigs into one indexed VCF.

workflow AnnotateGnomadFrequencies {
    input {
        File vcf
        File vcf_idx
        Array[String] contigs
        String prefix

        Array[String] gnomad_fields = ["AC_joint", "AN_joint", "AF_joint", "nhomalt_joint", "AF_joint_afr", "AF_joint_ami", "AF_joint_amr", "AF_joint_asj", "AF_joint_eas", "AF_joint_fin", "AF_joint_mid", "AF_joint_nfe", "AF_joint_remaining", "AF_joint_sas", "grpmax_joint", "AF_grpmax_joint", "fafmax_faf95_max_joint", "AC_exomes", "AN_exomes", "AF_exomes", "nhomalt_exomes", "AC_genomes", "AN_genomes", "AF_genomes", "nhomalt_genomes"]
        String gnomad_url_prefix = "https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/joint/gnomad.joint.v4.1.sites."
        String gnomad_url_suffix = ".vcf.bgz"
        Int site_merge_gap = 1000
        Int regions_per_batch = 500
        Int n_parallel = 8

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
                gnomad_fields = gnomad_fields,
                gnomad_url = gnomad_url_prefix + contig + gnomad_url_suffix,
                site_merge_gap = site_merge_gap,
                regions_per_batch = regions_per_batch,
                n_parallel = n_parallel,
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
        Array[File] match_counts = AnnotateContig.match_counts
    }
}

task AnnotateContig {
    input {
        File vcf
        File vcf_idx
        String contig
        Array[String] gnomad_fields
        String gnomad_url
        Int site_merge_gap
        Int regions_per_batch
        Int n_parallel
        String prefix
        String docker
        RuntimeAttr? runtime_attr_override
    }

    command <<<
        set -euo pipefail

        # INFO header lines and query format: gnomAD FILTER plus each requested field, renamed gnomAD_<field>
        bcftools view -h "~{gnomad_url}" > gnomad_header.txt
        echo '##INFO=<ID=gnomAD_FILTER,Number=1,Type=String,Description="FILTER of the matching gnomAD record">' > header.txt
        fmt='%CHROM\t%POS\t%REF\t%ALT\t%FILTER'
        cols="CHROM,POS,REF,ALT,INFO/gnomAD_FILTER"
        for f in ~{sep=" " gnomad_fields}; do
            if ! grep -q "^##INFO=<ID=${f}," gnomad_header.txt; then
                echo "INFO/${f} is not in the gnomAD header of ~{contig}" >&2
                exit 1
            fi
            grep "^##INFO=<ID=${f}," gnomad_header.txt \
                | sed -e "s/^##INFO=<ID=${f},/##INFO=<ID=gnomAD_${f},/" -e 's/Description="/Description="gnomAD: /' >> header.txt
            fmt="${fmt}\t%INFO/${f}"
            cols="${cols},INFO/gnomAD_${f}"
        done
        fmt="${fmt}\n"

        # VCF positions on this contig, joined into fetch regions (0-based BED) and split into batches
        bcftools query -r ~{contig} -f '%CHROM\t%POS\n' ~{vcf} | uniq > vcf.pos
        awk -F'\t' -v OFS='\t' -v gap=~{site_merge_gap} '
            $1 != c || $2 - e > gap {if (c != "") print c, s, e; c = $1; s = $2 - 1}
            {e = $2}
            END {if (c != "") print c, s, e}' vcf.pos > regions.bed
        mkdir batches
        awk -v n=~{regions_per_batch} 'c == 0 || c == n {if (f) close(f); b++; c = 0; f = sprintf("batches/batch.%06d.bed", b)}
            {c++; print > f}' regions.bed
        echo "$(wc -l < vcf.pos) positions in $(wc -l < regions.bed) regions, $(ls batches | wc -l) batches"

        cat > fetch_batch.sh <<EOF
        set -euo pipefail
        bed="\$1"
        for attempt in 1 2 3; do
            if bcftools view -R "\$bed" -T vcf.pos -Ou "~{gnomad_url}" | bcftools query -f '${fmt}' > "\${bed%.bed}.tsv"; then
                exit 0
            fi
            echo "retrying \$bed (attempt \$attempt failed)" >&2
            sleep \$((attempt * 30))
        done
        exit 1
        EOF
        if [ -s regions.bed ]; then
            ls batches/*.bed | xargs -P ~{n_parallel} -n 1 bash fetch_batch.sh
        fi
        touch batches/none.tsv
        cat batches/*.tsv | sort -k1,1 -k2,2n -k3,3 -k4,4 -u | bgzip -c > gnomad.tsv.gz
        tabix -s1 -b2 -e2 gnomad.tsv.gz

        bcftools annotate -r ~{contig} -a gnomad.tsv.gz -h header.txt -c "$cols" -Oz -o ~{prefix}.vcf.gz ~{vcf}
        bcftools index -t ~{prefix}.vcf.gz
        n_all=$(bcftools index -n ~{prefix}.vcf.gz)
        n_hit=$(bcftools view -H -i 'INFO/gnomAD_FILTER!="."' ~{prefix}.vcf.gz | wc -l)
        n_snv=$(bcftools view -H -v snps ~{prefix}.vcf.gz | wc -l)
        n_snv_hit=$(bcftools view -H -v snps -i 'INFO/gnomAD_FILTER!="."' ~{prefix}.vcf.gz | wc -l)
        printf "contig\trecords\tin_gnomad\tsnvs\tsnvs_in_gnomad\n~{contig}\t%s\t%s\t%s\t%s\n" \
            "$n_all" "$n_hit" "$n_snv" "$n_snv_hit" > ~{prefix}.match_counts.tsv
        cat ~{prefix}.match_counts.tsv
    >>>

    output {
        File annotated_vcf = "~{prefix}.vcf.gz"
        File annotated_vcf_idx = "~{prefix}.vcf.gz.tbi"
        File match_counts = "~{prefix}.match_counts.tsv"
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 4,
        mem_gb: 8,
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
