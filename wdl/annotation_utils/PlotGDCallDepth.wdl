version 1.0

import "../utils/Structs.wdl"
import "../utils/Helpers.wdl"
import "SummarizeGDCallDepth.wdl"

workflow PlotGDCallDepth {
    input {
        File depth_traces
        File call_windows
        File depth_bin_stats
        String prefix
        Array[File]? gd_vcfs
        Array[File]? gd_vcf_idxs

        Boolean nahr_check = true
        Int outside_bins = 5
        Float max_dev = 0.5
        Boolean inner_check = false
        File? manual_labels
        File? keep_samples
        Int raster_px = 2000
        File? sample_pop_assignments
        File? ped_file

        File? sd_pairs_bed
        File? segdup_bed
        File? genes_bed
        File? gene_info
        File? par_bed
        File? allosomes_list

        String plot_docker
        String? sv_pipeline_docker

        RuntimeAttr? runtime_attr_plot_region_depth
        RuntimeAttr? runtime_attr_apply_carrier_labels
        RuntimeAttr? runtime_attr_concat_vcfs
    }

    call SummarizeGDCallDepth.PlotRegionDepth {
        input:
            traces = depth_traces,
            windows = call_windows,
            bin_stats = depth_bin_stats,
            sd_pairs_bed = sd_pairs_bed,
            segdup_bed = segdup_bed,
            genes_bed = genes_bed,
            gene_info = gene_info,
            manual_labels = manual_labels,
            keep_samples = keep_samples,
            nahr_check = nahr_check,
            outside_bins = outside_bins,
            max_dev = max_dev,
            inner_check = inner_check,
            raster_px = raster_px,
            prefix = prefix,
            docker = plot_docker,
            runtime_attr_override = runtime_attr_plot_region_depth
    }

    if (defined(gd_vcfs)) {
        scatter (i in range(length(select_first([gd_vcfs])))) {
            call ApplyCarrierLabelsToVcf {
                input:
                    vcf = select_first([gd_vcfs])[i],
                    vcf_idx = select_first([gd_vcf_idxs])[i],
                    carrier_labels = PlotRegionDepth.carrier_labels,
                    manual_labels = manual_labels,
                    keep_samples = keep_samples,
                    sample_pop_assignments = sample_pop_assignments,
                    ped_file = ped_file,
                    par_bed = par_bed,
                    allosomes_list = allosomes_list,
                    prefix = "~{prefix}.relabeled.~{i}",
                    docker = select_first([sv_pipeline_docker]),
                    runtime_attr_override = runtime_attr_apply_carrier_labels
            }
        }

        call Helpers.ConcatVcfs as ConcatFullVcfs {
            input:
                vcfs = ApplyCarrierLabelsToVcf.relabeled_full_vcf,
                vcf_idxs = ApplyCarrierLabelsToVcf.relabeled_full_vcf_idx,
                allow_overlaps = false,
                naive = false,
                prefix = "~{prefix}.relabeled.full",
                docker = select_first([sv_pipeline_docker]),
                runtime_attr_override = runtime_attr_concat_vcfs
        }

        if (defined(keep_samples)) {
            call Helpers.ConcatVcfs as ConcatReleasableVcfs {
                input:
                    vcfs = select_all(ApplyCarrierLabelsToVcf.relabeled_releasable_vcf),
                    vcf_idxs = select_all(ApplyCarrierLabelsToVcf.relabeled_releasable_vcf_idx),
                    allow_overlaps = false,
                    naive = false,
                    prefix = "~{prefix}.relabeled.releasable",
                    docker = select_first([sv_pipeline_docker]),
                    runtime_attr_override = runtime_attr_concat_vcfs
            }
        }
    }

    output {
        File region_depth_pdf = PlotRegionDepth.region_depth_pdf
        File region_counts = PlotRegionDepth.region_counts
        File? carrier_flags = PlotRegionDepth.carrier_flags
        File carrier_labels = PlotRegionDepth.carrier_labels
        Array[File]? relabeled_full_vcfs = ApplyCarrierLabelsToVcf.relabeled_full_vcf
        Array[File]? relabeled_full_vcf_idxs = ApplyCarrierLabelsToVcf.relabeled_full_vcf_idx
        Array[File?]? relabeled_releasable_vcfs = ApplyCarrierLabelsToVcf.relabeled_releasable_vcf
        Array[File?]? relabeled_releasable_vcf_idxs = ApplyCarrierLabelsToVcf.relabeled_releasable_vcf_idx
        Array[File]? relabel_summaries = ApplyCarrierLabelsToVcf.relabel_summary
        File? relabeled_full_vcf = ConcatFullVcfs.concat_vcf
        File? relabeled_full_vcf_idx = ConcatFullVcfs.concat_vcf_idx
        File? relabeled_releasable_vcf = ConcatReleasableVcfs.concat_vcf
        File? relabeled_releasable_vcf_idx = ConcatReleasableVcfs.concat_vcf_idx
    }
}

task ApplyCarrierLabelsToVcf {
    input {
        File vcf
        File vcf_idx
        File carrier_labels
        File? manual_labels
        File? keep_samples
        File? sample_pop_assignments
        File? ped_file
        File? par_bed
        File? allosomes_list
        String prefix
        String docker
        RuntimeAttr? runtime_attr_override
    }

    command <<<
        set -euo pipefail

        cat > relabel.py <<'PYSCRIPT'
        import argparse
        import gzip

        import pysam

        p = argparse.ArgumentParser()
        p.add_argument("--vcf", required=True)
        p.add_argument("--labels", required=True)
        p.add_argument("--manual", default=None)
        p.add_argument("--out", required=True)
        p.add_argument("--summary", required=True)
        a = p.parse_args()

        # carriers whose final status is non_NAHR, keyed on (chrom, start, end, svtype) of the region
        # (= POS - 1, END, SVTYPE).
        # Each carrier also carries which review rejected it: manual, auto, or both.
        reset = {}
        with gzip.open(a.labels, "rt") as f:
            cols = f.readline().rstrip("\n").split("\t")
            for line in f:
                r = dict(zip(cols, line.rstrip("\n").split("\t")))
                if r["final"] != "non_NAHR":
                    continue
                by_manual = r.get("manual", "") == "non_NAHR"
                by_auto = r.get("auto_nahr", "").upper() == "FALSE"
                source = "manual" if by_manual else ("auto" if by_auto else "unknown")
                if by_manual and by_auto:
                    source = "both"
                key = (r["chrom"], int(r["start"]), int(r["end"]), r["svtype"])
                reset.setdefault(key, {})[r["sample"]] = source
        blacklist = set()
        if a.manual:
            with (gzip.open(a.manual, "rt") if a.manual.endswith(".gz") else open(a.manual)) as f:
                cols = f.readline().rstrip("\n").split("\t")
                for line in f:
                    r = dict(zip(cols, line.rstrip("\n").split("\t")))
                    if r["label"] == "blacklist":
                        blacklist.add(r["region"])

        vin = pysam.VariantFile(a.vcf)
        hdr = vin.header
        hdr.add_line('##FORMAT=<ID=NON_NAHR,Number=1,Type=Integer,Description="Carrier relabelled as not NAHR between the '
                     'flanking SD pair; GT set to 0/0. 1: rejected by the automatic depth check. 2: by manual review">')
        hdr.add_line('##FORMAT=<ID=NAHR_REVIEW,Number=1,Type=String,Description="Which depth review rejected this carrier: '
                     'manual (manual review only), auto (automated outside-SD breakpoint check only), both, or unknown">')
        hdr.add_line('##FORMAT=<ID=OGT,Number=1,Type=String,Description="Genotype called before the depth review '
                     'reset it to 0/0">')
        hdr.add_line('##FILTER=<ID=BLACKLIST,Description="SD-pair region blacklisted after depth review">')
        vcf_samples = set(vin.header.samples)
        vout = pysam.VariantFile(a.out, "w", header=hdr)
        with open(a.summary, "w") as s:
            s.write("id\tregion\tsvtype\tn_reset\tn_manual\tn_auto\tn_both\tn_reset_missing\tblacklist\n")
            for rec in vin:
                svtype = rec.info.get("SVTYPE")
                region = f"{rec.chrom}:{rec.pos - 1}-{rec.stop}"
                samples = reset.get((rec.chrom, rec.pos - 1, rec.stop, svtype), {})
                n, miss = 0, 0
                by_source = {"manual": 0, "auto": 0, "both": 0, "unknown": 0}
                for sm, source in samples.items():
                    if sm not in vcf_samples:
                        miss += 1
                        continue
                    gt = rec.samples[sm]["GT"]
                    rec.samples[sm]["OGT"] = "/".join("." if x is None else str(x) for x in gt)
                    rec.samples[sm]["GT"] = (0, 0)
                    rec.samples[sm]["NON_NAHR"] = 2 if source in ("manual", "both") else 1
                    rec.samples[sm]["NAHR_REVIEW"] = source
                    by_source[source] += 1
                    n += 1
                bl = region in blacklist
                if bl:
                    if "PASS" in rec.filter.keys():
                        rec.filter.clear()
                    rec.filter.add("BLACKLIST")
                if samples or bl:
                    s.write(f"{rec.id}\t{region}\t{svtype}\t{n}\t{by_source['manual']}\t{by_source['auto']}\t"
                            f"{by_source['both']}\t{miss}\t{bl}\n")
                vout.write(rec)
        vout.close()
        PYSCRIPT

        count_records() {
            bcftools view -H "$1" | wc -l
        }

        assert_same_records() {
            if [ "$(count_records "$1")" -ne "$(count_records "$2")" ]; then
                echo "ERROR: $2 lost records relative to $1; every site must be kept, including AC=0" >&2
                exit 1
            fi
        }

        python3 relabel.py \
            --vcf ~{vcf} \
            --labels ~{carrier_labels} \
            ~{"--manual " + manual_labels} \
            --out relabeled.vcf.gz \
            --summary ~{prefix}.relabel_summary.tsv
        assert_same_records ~{vcf} relabeled.vcf.gz

        python3 /opt/sv-pipeline/05_annotation/scripts/compute_AFs.py relabeled.vcf.gz stdout \
            ~{"-p " + sample_pop_assignments} \
            ~{"-f " + ped_file} \
            ~{"--par " + par_bed} \
            ~{"--allosomes-list " + allosomes_list} \
            | bgzip -c > ~{prefix}.full.vcf.gz
        tabix -p vcf ~{prefix}.full.vcf.gz
        assert_same_records relabeled.vcf.gz ~{prefix}.full.vcf.gz

        if ~{if defined(keep_samples) then "true" else "false"}; then
            bcftools view -S ~{default="/dev/null" keep_samples} --force-samples \
                -Oz -o releasable.vcf.gz relabeled.vcf.gz
            assert_same_records relabeled.vcf.gz releasable.vcf.gz

            python3 /opt/sv-pipeline/05_annotation/scripts/compute_AFs.py releasable.vcf.gz stdout \
                ~{"-p " + sample_pop_assignments} \
                ~{"-f " + ped_file} \
                ~{"--par " + par_bed} \
                ~{"--allosomes-list " + allosomes_list} \
                | bgzip -c > ~{prefix}.releasable.vcf.gz
            tabix -p vcf ~{prefix}.releasable.vcf.gz
            assert_same_records releasable.vcf.gz ~{prefix}.releasable.vcf.gz
        fi
    >>>

    output {
        File relabeled_full_vcf = "~{prefix}.full.vcf.gz"
        File relabeled_full_vcf_idx = "~{prefix}.full.vcf.gz.tbi"
        File? relabeled_releasable_vcf = "~{prefix}.releasable.vcf.gz"
        File? relabeled_releasable_vcf_idx = "~{prefix}.releasable.vcf.gz.tbi"
        File relabel_summary = "~{prefix}.relabel_summary.tsv"
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 1,
        mem_gb: 8,
        disk_gb: 6 * ceil(size(vcf, "GB")) + 20,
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
