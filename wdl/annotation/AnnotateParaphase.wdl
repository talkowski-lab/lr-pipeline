version 1.0

import "../utils/Structs.wdl"

workflow AnnotateParaphase {
    input {
        File paraphase_json
        File? paraphase_vcfs
        Array[File] region_vcfs = []
        Array[String] region_names = []
        String sample_id
        String prefix

        String paraphase_version = "4.0.0"
        String genome_build = "GRCh38"
        Boolean gene1only
        Boolean targeted
        Int? x_copy_number
        String clinvar_release
        Int vep_cache_version
        Boolean vep_cache_merged = false
        String vep_executable = "vep"

        File rules
        File parser_script
        File ref_fa
        File ref_fai
        File ref_vep_cache
        File clinvar_vcf
        File clinvar_vcf_idx

        String python_docker
        String vep_bcftools_docker

        RuntimeAttr? runtime_attr_prepare
        RuntimeAttr? runtime_attr_annotate
        RuntimeAttr? runtime_attr_report
    }

    call PrepareParaphase {
        input:
            paraphase_json = paraphase_json,
            paraphase_vcfs = paraphase_vcfs,
            region_vcfs = region_vcfs,
            region_names = region_names,
            sample_id = sample_id,
            prefix = prefix,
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

    call AnnotateParaphaseSites {
        input:
            sites_vcf = PrepareParaphase.sites_vcf,
            prefix = prefix,
            clinvar_release = clinvar_release,
            vep_cache_version = vep_cache_version,
            vep_cache_merged = vep_cache_merged,
            vep_executable = vep_executable,
            parser_script = parser_script,
            ref_fa = ref_fa,
            ref_fai = ref_fai,
            ref_vep_cache = ref_vep_cache,
            clinvar_vcf = clinvar_vcf,
            clinvar_vcf_idx = clinvar_vcf_idx,
            docker = vep_bcftools_docker,
            runtime_attr_override = runtime_attr_annotate
    }

    call ReportParaphase {
        input:
            prepared = PrepareParaphase.prepared,
            annotated_vcf = AnnotateParaphaseSites.annotated_vcf,
            vep_json = AnnotateParaphaseSites.vep_json,
            resources = AnnotateParaphaseSites.resources,
            prefix = prefix,
            x_copy_number = x_copy_number,
            rules = rules,
            parser_script = parser_script,
            docker = python_docker,
            runtime_attr_override = runtime_attr_report
    }

    output {
        File findings_tsv = ReportParaphase.findings_tsv
        File gene_summary_tsv = ReportParaphase.gene_summary_tsv
        File variants_tsv = ReportParaphase.variants_tsv
        File haplotypes_tsv = ReportParaphase.haplotypes_tsv
        File qc_tsv = ReportParaphase.qc_tsv
        File report_json = ReportParaphase.report_json
        File provenance_json = ReportParaphase.provenance_json
        File prepared_json = PrepareParaphase.prepared
        File copies_tsv = PrepareParaphase.copies_tsv
        File calls_tsv = PrepareParaphase.calls_tsv
        File vep_json = AnnotateParaphaseSites.vep_json
        File annotated_vcf = AnnotateParaphaseSites.annotated_vcf
        File annotated_vcf_idx = AnnotateParaphaseSites.annotated_vcf_idx
    }

    parameter_meta {
        paraphase_json: "Required. The calling Paraphase workflow's output_json: sample.paraphase.json from v4.0.0."
        paraphase_vcfs: "The calling workflow's paraphase_vcfs output: sample.paraphase_vcfs.tar.gz. Unpacked automatically. Omit only for JSON-only assessment."
        region_vcfs: "Alternative to the tarball: individual region VCF files. Leave at [] when providing paraphase_vcfs."
        region_names: "Region names matching region_vcfs in the same order, for example [smn1, pms2]. Leave at [] when using a tarball."
        sample_id: "Required. Exactly the sample_id passed to the calling workflow/Paraphase -p; used to identify VCFs inside the tarball."
        prefix: "Required. Basename for interpretation outputs, usually the same as sample_id. Letters, digits, dots, underscores and hyphens only."
        paraphase_version: "Leave at 4.0.0. Declares the version that produced the inputs; does not run Paraphase. Other versions are not supported."
        genome_build: "Leave at GRCh38. Must match Paraphase, the FASTA, VEP cache, and ClinVar. Other builds are not supported."
        gene1only: "Required original-run metadata. Set false for the current calling WDL. True only if Paraphase was run with --gene1only; does not change existing calls."
        targeted: "Required original-run metadata. Set false for the current calling WDL. True only if Paraphase was run with --targeted; does not change existing calls."
        x_copy_number: "Optional integer 1 or 2: sample X-chromosome copy number, used for F8 event interpretation. Omit if unknown. Not the F8 repeat-family copy number."
        clinvar_release: "Required provenance label identifying your ClinVar snapshot, typically its release date. Does not download or select a release."
        vep_cache_version: "Required integer VEP cache release, for example 105 for a release-105 cache. Must match the VEP executable in the annotation container."
        vep_cache_merged: "Set true when ref_vep_cache is a merged Ensembl+RefSeq cache (homo_sapiens_merged/<version>_GRCh38/, e.g. the gnomAD v105 merged tarball); adds --merged. Leave false for a standard Ensembl cache. The annotate step checks the archive layout and fails early on a mismatch. Rules match Ensembl transcripts only, so RefSeq rows are ignored."
        vep_executable: "Leave at vep if it is on the annotation container's PATH; otherwise supply its absolute path inside that container."
        rules: "Required File: config/paraphase/mendelian.v1.json from this repository. Defines supported gene-disease associations and prioritization rules. For Terra, upload and use its gs:// URI."
        parser_script: "Required File: scripts/paraphase/annotate_paraphase.py from this repository. Use the revision matching this WDL. For Terra, upload and use its gs:// URI."
        ref_fa: "Required uncompressed GRCh38 reference FASTA, matching the reference used for Paraphase. Reuse the calling workflow's ref_fa."
        ref_fai: "Required FASTA index matching ref_fa. Reuse the calling workflow's ref_fai."
        ref_vep_cache: "Required human GRCh38 VEP cache tar.gz: a standard Ensembl cache containing homo_sapiens/<version>_GRCh38/, or a merged cache containing homo_sapiens_merged/<version>_GRCh38/ with vep_cache_merged = true. RefSeq-only caches are not supported."
        clinvar_vcf: "Required GRCh38 ClinVar BGZF VCF, split to biallelic records and left-normalized against ref_fa. Contig names must match. Required INFO: CLNSIG, CLNREVSTAT, CLNDN, CLNDISDB, ALLELEID. Prepare once as a shared resource."
        clinvar_vcf_idx: "Required tabix .tbi index for clinvar_vcf. Must correspond to the normalized file, not the original downloaded VCF."
        python_docker: "Required container image URI with python3 >=3.6. Runs preparation/reporting; no third-party Python packages required. Prefer an immutable image digest."
        vep_bcftools_docker: "Required container image URI with python3 >=3.6, Ensembl VEP matching vep_cache_version, and bcftools supporting annotate --pair-logic exact. May also be used for python_docker."
        runtime_attr_prepare: "Optional RuntimeAttr object for parsing/unpacking. Normally omit. Defaults: 1 CPU, 4 GiB RAM, input-sized disk, 10 GB boot disk, 2 preemptible tries, 0 retries."
        runtime_attr_annotate: "Optional RuntimeAttr object for VEP/ClinVar annotation. Normally omit. Defaults: 1 CPU, 8 GiB RAM, resource-sized disk, 10 GB boot disk, 2 preemptible tries, 0 retries."
        runtime_attr_report: "Optional RuntimeAttr object for interpretation/reporting. Normally omit. Defaults: 1 CPU, 4 GiB RAM, input-sized disk, 10 GB boot disk, 2 preemptible tries, 0 retries."
    }
}

task PrepareParaphase {
    input {
        File paraphase_json
        File? paraphase_vcfs
        Array[File] region_vcfs
        Array[String] region_names
        String sample_id
        String prefix
        String paraphase_version
        String genome_build
        Boolean gene1only
        Boolean targeted
        File rules
        File parser_script
        File ref_fai
        String docker
        RuntimeAttr? runtime_attr_override
    }

    File request = write_json(object {
        paraphase_json: paraphase_json,
        paraphase_vcfs: paraphase_vcfs,
        region_vcfs: region_vcfs,
        region_names: region_names,
        sample_id: sample_id,
        prefix: prefix,
        paraphase_version: paraphase_version,
        genome_build: genome_build,
        gene1only: gene1only,
        targeted: targeted,
        rules: rules,
        container: docker,
        ref_fai: ref_fai
    })

    command <<<
        set -euo pipefail

        # Cromwell's write_json keeps original (gs://) File paths; pass the
        # localized paths on the command line (--path KEY PATH...).
        python3 '~{parser_script}' prepare --request '~{request}' \
            --path paraphase_json '~{paraphase_json}' \
            ~{"--path paraphase_vcfs '" + paraphase_vcfs + "'"} \
            --path region_vcfs ~{sep=" " region_vcfs} \
            --path rules '~{rules}' \
            --path ref_fai '~{ref_fai}'
    >>>

    output {
        File prepared = prefix + ".prepared.json"
        File sites_vcf = prefix + ".sites.vcf"
        File copies_tsv = prefix + ".copies.tsv.gz"
        File calls_tsv = prefix + ".calls.tsv.gz"
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 1,
        mem_gb: 4,
        disk_gb: 10 + ceil(3 * (size(paraphase_json, "GB") + size(region_vcfs, "GB")) + 10 * size(paraphase_vcfs, "GB")),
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

task AnnotateParaphaseSites {
    input {
        File sites_vcf
        String prefix
        String clinvar_release
        Int vep_cache_version
        Boolean vep_cache_merged
        String vep_executable
        File parser_script
        File ref_fa
        File ref_fai
        File ref_vep_cache
        File clinvar_vcf
        File clinvar_vcf_idx
        String docker
        RuntimeAttr? runtime_attr_override
    }

    File request = write_json(object {
        sites_vcf: sites_vcf,
        container: docker,
        prefix: prefix,
        clinvar_release: clinvar_release,
        vep_cache_version: vep_cache_version,
        vep_cache_merged: vep_cache_merged,
        vep_executable: vep_executable,
        ref_fa: ref_fa,
        ref_fai: ref_fai,
        ref_vep_cache: ref_vep_cache,
        clinvar_vcf: clinvar_vcf,
        clinvar_vcf_idx: clinvar_vcf_idx
    })

    command <<<
        set -euo pipefail

        # Cromwell's write_json keeps original (gs://) File paths; pass the
        # localized paths on the command line (--path KEY PATH...).
        python3 '~{parser_script}' annotate --request '~{request}' \
            --path sites_vcf '~{sites_vcf}' \
            --path ref_fa '~{ref_fa}' \
            --path ref_fai '~{ref_fai}' \
            --path ref_vep_cache '~{ref_vep_cache}' \
            --path clinvar_vcf '~{clinvar_vcf}' \
            --path clinvar_vcf_idx '~{clinvar_vcf_idx}'
    >>>

    output {
        File annotated_vcf = prefix + ".annotated.vcf.gz"
        File annotated_vcf_idx = prefix + ".annotated.vcf.gz.tbi"
        File vep_json = prefix + ".vep.jsonl"
        File resources = prefix + ".resources.json"
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 1,
        mem_gb: 8,
        disk_gb: 20 + ceil(size(ref_fa, "GB") * 2 + size(ref_vep_cache, "GB") * 5 + size(clinvar_vcf, "GB") * 2 + size(sites_vcf, "GB") * 5),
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

task ReportParaphase {
    input {
        File prepared
        File annotated_vcf
        File vep_json
        File resources
        String prefix
        Int? x_copy_number
        File rules
        File parser_script
        String docker
        RuntimeAttr? runtime_attr_override
    }

    File request = write_json(object {
        prepared: prepared,
        annotated_vcf: annotated_vcf,
        vep_json: vep_json,
        resources: resources,
        prefix: prefix,
        x_copy_number: x_copy_number,
        rules: rules
    })

    command <<<
        set -euo pipefail

        # Cromwell's write_json keeps original (gs://) File paths; pass the
        # localized paths on the command line (--path KEY PATH...).
        python3 '~{parser_script}' report --request '~{request}' \
            --path prepared '~{prepared}' \
            --path annotated_vcf '~{annotated_vcf}' \
            --path vep_json '~{vep_json}' \
            --path resources '~{resources}' \
            --path rules '~{rules}'
    >>>

    output {
        File findings_tsv = prefix + ".findings.tsv"
        File gene_summary_tsv = prefix + ".gene_summary.tsv"
        File variants_tsv = prefix + ".variants.tsv"
        File haplotypes_tsv = prefix + ".haplotypes.tsv"
        File qc_tsv = prefix + ".qc.tsv"
        File report_json = prefix + ".report.json"
        File provenance_json = prefix + ".provenance.json"
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 1,
        mem_gb: 4,
        disk_gb: 10 + ceil(3 * (size(prepared, "GB") + size(annotated_vcf, "GB") + size(vep_json, "GB"))),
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
