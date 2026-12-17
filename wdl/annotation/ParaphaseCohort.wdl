version 1.0

import "../utils/Structs.wdl"
import "AnnotateParaphase.wdl" as Paraphase

# Cohort integration of Paraphase calls: per-sample gene-copy extraction
# (PrepareParaphase), then cohort copies/calls tables, allele counts per copy
# class, and inheritance tags from the pedigree. Run on a sample set, after
# Paraphase calling and before the catalog rules that use cohort frequency and
# family information.

workflow ParaphaseCohort {
    input {
        Array[File] paraphase_jsons
        Array[File] paraphase_vcfs
        File pedigree
        String prefix
        Array[String] regions

        String paraphase_version = "4.0.0"
        String genome_build = "GRCh38"
        Boolean gene1only = false
        Boolean targeted = false
        Int min_depth = 4
        Float max_af = 0.05

        File rules
        File parser_script
        File ref_fai

        Array[String]? sample_ids

        String python_docker

        RuntimeAttr? runtime_attr_prepare
        RuntimeAttr? runtime_attr_build
        RuntimeAttr? runtime_attr_family
    }

    scatter (i in range(length(paraphase_jsons))) {
        # The calling WDL names its JSON <sample_id>.paraphase.json.
        String sample_id = if defined(sample_ids)
            then select_first([sample_ids])[i]
            else basename(paraphase_jsons[i], ".paraphase.json")

        call Paraphase.PrepareParaphase {
            input:
                paraphase_json = paraphase_jsons[i],
                paraphase_vcfs = paraphase_vcfs[i],
                region_vcfs = [],
                region_names = [],
                sample_id = sample_id,
                prefix = sample_id,
                paraphase_version = paraphase_version,
                genome_build = genome_build,
                gene1only = gene1only,
                targeted = targeted,
                rules = rules,
                parser_script = parser_script,
                ref_fai = ref_fai,
                docker = python_docker,
                runtime_attr_override = runtime_attr_prepare
        }
    }

    call BuildParaphaseCohort {
        input:
            sample_ids = sample_id,
            copies_tsvs = PrepareParaphase.copies_tsv,
            calls_tsvs = PrepareParaphase.calls_tsv,
            regions = regions,
            prefix = prefix,
            parser_script = parser_script,
            ref_fai = ref_fai,
            docker = python_docker,
            runtime_attr_override = runtime_attr_build
    }

    call TagParaphaseInheritance {
        input:
            copies_tsv = BuildParaphaseCohort.copies_tsv,
            calls_tsv = BuildParaphaseCohort.calls_tsv,
            alleles_tsv = BuildParaphaseCohort.alleles_tsv,
            pedigree = pedigree,
            regions = regions,
            prefix = prefix,
            min_depth = min_depth,
            max_af = max_af,
            parser_script = parser_script,
            docker = python_docker,
            runtime_attr_override = runtime_attr_family
    }

    output {
        File copies_tsv = BuildParaphaseCohort.copies_tsv
        File calls_tsv = BuildParaphaseCohort.calls_tsv
        File alleles_tsv = BuildParaphaseCohort.alleles_tsv
        File copy_classes_tsv = BuildParaphaseCohort.copy_classes_tsv
        File sites_vcf = BuildParaphaseCohort.sites_vcf
        File cohort_provenance_json = BuildParaphaseCohort.provenance_json
        File inheritance_tsv = TagParaphaseInheritance.inheritance_tsv
        File mendel_tsv = TagParaphaseInheritance.mendel_tsv
        File family_provenance_json = TagParaphaseInheritance.provenance_json
    }

    parameter_meta {
        paraphase_jsons: "Required. Each sample's Paraphase v4.0.0 output_json (<sample_id>.paraphase.json). On a Terra sample set: this.<members>.<json attribute>."
        paraphase_vcfs: "Required. Each sample's paraphase_vcfs tarball (<sample_id>.paraphase_vcfs.tar.gz), in the order of paraphase_jsons."
        sample_ids: "Optional. Exactly the sample_id passed to Paraphase -p, one per JSON in the same order. Omit to take each from its JSON name (<sample_id>.paraphase.json, as the calling WDL writes it). Must match the pedigree's individual IDs."
        pedigree: "Required PED file (family, individual, father, mother, sex, phenotype; whitespace-separated, # lines skipped). Phenotype 2 = affected, 1 = unaffected, anything else unknown. Every sample must be listed; parents without Paraphase data count as not sequenced."
        prefix: "Required. Basename for the cohort outputs. Letters, digits, dots, underscores and hyphens only."
        regions: "Required. Paraphase region names to integrate, for example [smn1, pms2, NSF]. Names as in the Paraphase JSON (case-sensitive). Other regions are left out of every output."
        paraphase_version: "Leave at 4.0.0. Declares the version that produced the inputs; other versions are not supported."
        genome_build: "Leave at GRCh38."
        gene1only: "Original-run metadata, as in AnnotateParaphase. Leave false for the current calling WDL."
        targeted: "Original-run metadata, as in AnnotateParaphase. Leave false for the current calling WDL."
        min_depth: "Median depth a parent's spanning copy needs for its reference call to count as absence of the allele. Default 4, the same as rules min_depth."
        max_af: "Cohort allele frequency (per copy class) above which carrier rows are left out of inheritance_tsv. Default 0.05. Mendelian counts in mendel_tsv always use every allele."
        rules: "Required File: config/paraphase/mendelian.v1.json from this repository (Prepare validates it)."
        parser_script: "Required File: scripts/paraphase/annotate_paraphase.py from this repository, version 0.3.0 or later (writes the copies/calls extracts)."
        ref_fai: "Required GRCh38 FASTA index; gives contig order and header lines for sites_vcf."
        python_docker: "Required container image URI with python3 >=3.6; no third-party packages needed. Prefer an immutable image digest."
        runtime_attr_prepare: "Optional RuntimeAttr for the per-sample extraction. Defaults as in AnnotateParaphase: 1 CPU, 4 GiB."
        runtime_attr_build: "Optional RuntimeAttr for the cohort tables and allele counts. Defaults: 1 CPU, 16 GiB, input-sized disk."
        runtime_attr_family: "Optional RuntimeAttr for the inheritance tags. Defaults: 1 CPU, 16 GiB, input-sized disk."
    }
}

task BuildParaphaseCohort {
    input {
        Array[String] sample_ids
        Array[File] copies_tsvs
        Array[File] calls_tsvs
        Array[String] regions
        String prefix
        File parser_script
        File ref_fai
        String docker
        RuntimeAttr? runtime_attr_override
    }

    command <<<
        set -euo pipefail

        # Localized paths come from interpolation; write_lines on Files would
        # keep the original gs:// URIs on Cromwell.
        cp '~{write_lines(sample_ids)}' ids.list
        printf '%s\n' ~{sep=" " copies_tsvs} > copies.list
        printf '%s\n' ~{sep=" " calls_tsvs} > calls.list
        n=$(wc -l < ids.list)
        if [ "$n" -ne "$(wc -l < copies.list)" ] || [ "$n" -ne "$(wc -l < calls.list)" ]; then
            echo "sample_ids, copies and calls differ in length" >&2
            exit 1
        fi
        paste ids.list copies.list calls.list > manifest.tsv

        python3 '~{parser_script}' cohort-build \
            --manifest manifest.tsv \
            --regions '~{sep="," regions}' \
            --ref-fai '~{ref_fai}' \
            --prefix '~{prefix}'
    >>>

    output {
        File copies_tsv = prefix + ".copies.tsv.gz"
        File calls_tsv = prefix + ".calls.tsv.gz"
        File alleles_tsv = prefix + ".alleles.tsv.gz"
        File copy_classes_tsv = prefix + ".copy_classes.tsv.gz"
        File sites_vcf = prefix + ".sites.vcf"
        File provenance_json = prefix + ".cohort_provenance.json"
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 1,
        mem_gb: 16,
        disk_gb: 20 + ceil(4 * (size(copies_tsvs, "GB") + size(calls_tsvs, "GB"))),
        boot_disk_gb: 10,
        preemptible_tries: 1,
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

task TagParaphaseInheritance {
    input {
        File copies_tsv
        File calls_tsv
        File alleles_tsv
        File pedigree
        Array[String] regions
        String prefix
        Int min_depth
        Float max_af
        File parser_script
        String docker
        RuntimeAttr? runtime_attr_override
    }

    command <<<
        set -euo pipefail

        python3 '~{parser_script}' cohort-family \
            --copies '~{copies_tsv}' \
            --calls '~{calls_tsv}' \
            --alleles '~{alleles_tsv}' \
            --pedigree '~{pedigree}' \
            --regions '~{sep="," regions}' \
            --min-depth ~{min_depth} \
            --max-af ~{max_af} \
            --prefix '~{prefix}'
    >>>

    output {
        File inheritance_tsv = prefix + ".inheritance.tsv.gz"
        File mendel_tsv = prefix + ".mendel.tsv.gz"
        File provenance_json = prefix + ".family_provenance.json"
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 1,
        mem_gb: 16,
        disk_gb: 20 + ceil(4 * (size(copies_tsv, "GB") + size(calls_tsv, "GB") + size(alleles_tsv, "GB"))),
        boot_disk_gb: 10,
        preemptible_tries: 1,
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
