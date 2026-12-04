version 1.0

import "../utils/Structs.wdl"
import "SummarizeGDCallDepth.wdl"

workflow ApplyGDManualReview {
    input {
        File depth_traces
        File call_windows
        File depth_bin_stats
        File vcf
        File vcf_idx
        File manual_labels
        String prefix

        Boolean nahr_check = true
        Int outside_bins = 5
        Float max_dev = 0.5
        Boolean inner_check = true
        Boolean pair_fallback = true
        Int raster_px = 2000
        File? sample_pop_assignments
        File? ped_file
        File? par_bed
        File? allosomes_list

        File? sd_pairs_bed
        File? segdup_bed

        String plot_docker
        String sv_pipeline_docker

        RuntimeAttr? runtime_attr_plot_manual
        RuntimeAttr? runtime_attr_relabel
        RuntimeAttr? runtime_attr_plot_from_vcf
    }

    call SummarizeGDCallDepth.PlotRegionDepth as PlotWithManualLabels {
        input:
            traces = depth_traces,
            windows = call_windows,
            bin_stats = depth_bin_stats,
            sd_pairs_bed = sd_pairs_bed,
            segdup_bed = segdup_bed,
            manual_labels = manual_labels,
            nahr_check = nahr_check,
            outside_bins = outside_bins,
            max_dev = max_dev,
            inner_check = inner_check,
            only_manual = true,
            pair_fallback = pair_fallback,
            raster_px = raster_px,
            prefix = "~{prefix}.manual",
            docker = plot_docker,
            runtime_attr_override = runtime_attr_plot_manual
    }

    call RelabelVcfFromCarrierLabels {
        input:
            vcf = vcf,
            vcf_idx = vcf_idx,
            carrier_labels = PlotWithManualLabels.carrier_labels,
            manual_labels = manual_labels,
            sample_pop_assignments = sample_pop_assignments,
            ped_file = ped_file,
            par_bed = par_bed,
            allosomes_list = allosomes_list,
            prefix = prefix,
            docker = sv_pipeline_docker,
            runtime_attr_override = runtime_attr_relabel
    }

    call SummarizeGDCallDepth.PlotRegionDepth as PlotFromVcf {
        input:
            traces = depth_traces,
            windows = call_windows,
            bin_stats = depth_bin_stats,
            sd_pairs_bed = sd_pairs_bed,
            segdup_bed = segdup_bed,
            nahr_check = false,
            outside_bins = outside_bins,
            max_dev = max_dev,
            inner_check = false,
            from_vcf = RelabelVcfFromCarrierLabels.relabeled_vcf,
            raster_px = raster_px,
            prefix = "~{prefix}.final",
            docker = plot_docker,
            runtime_attr_override = runtime_attr_plot_from_vcf
    }

    output {
        File manual_review_pdf = PlotWithManualLabels.region_depth_pdf
        File manual_carrier_labels = PlotWithManualLabels.carrier_labels
        File? manual_carrier_flags = PlotWithManualLabels.carrier_flags
        File relabeled_vcf = RelabelVcfFromCarrierLabels.relabeled_vcf
        File relabeled_vcf_idx = RelabelVcfFromCarrierLabels.relabeled_vcf_idx
        File relabel_summary = RelabelVcfFromCarrierLabels.relabel_summary
        File final_pdf = PlotFromVcf.region_depth_pdf
    }
}

task RelabelVcfFromCarrierLabels {
    input {
        File vcf
        File vcf_idx
        File carrier_labels
        File? manual_labels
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

        def opener(path):
            return gzip.open(path, "rt") if path.endswith(".gz") else open(path)

        def gt_str(gt):
            return "/".join("." if x is None else str(x) for x in gt)

        # final == non_NAHR resets the call; an explicit manual NAHR undoes a reset an earlier run made;
        # anything else is left exactly as the input VCF has it, so flags already there survive.
        labels = {}
        source = {}
        with opener(a.labels) as f:
            cols = f.readline().rstrip("\n").split("\t")
            for line in f:
                r = dict(zip(cols, line.rstrip("\n").split("\t")))
                key = (r["chrom"], int(r["start"]), int(r["end"]), r["svtype"])
                labels.setdefault(key, {})[r["sample"]] = (r["final"], r.get("manual", ""))
                if r["final"] == "non_NAHR":
                    by_manual = r.get("manual", "") == "non_NAHR"
                    by_auto = r.get("auto_nahr", "").upper() == "FALSE"
                    src = "both" if (by_manual and by_auto) else ("manual" if by_manual else
                                                                  ("auto" if by_auto else "unknown"))
                    source[(key, r["sample"])] = src

        blacklist = set()
        if a.manual:
            with opener(a.manual) as f:
                cols = f.readline().rstrip("\n").split("\t")
                for line in f:
                    r = dict(zip(cols, line.rstrip("\n").split("\t")))
                    if r["label"] == "blacklist":
                        blacklist.add(r["region"])

        vin = pysam.VariantFile(a.vcf)
        hdr = vin.header
        hdr.add_line('##FORMAT=<ID=NON_NAHR,Number=1,Type=Integer,Description="Carrier relabelled as not NAHR '
                     'between the flanking SD pair; GT set to 0/0. 1: automatic depth check. 2: manual review">')
        hdr.add_line('##FORMAT=<ID=NAHR_REVIEW,Number=1,Type=String,Description="Which depth review rejected '
                     'this carrier: manual, auto, both, or unknown">')
        hdr.add_line('##FORMAT=<ID=OGT,Number=1,Type=String,Description="Genotype called before the depth '
                     'review reset it to 0/0">')
        hdr.add_line('##FILTER=<ID=BLACKLIST,Description="SD-pair region blacklisted after depth review">')
        vcf_samples = set(vin.header.samples)
        vout = pysam.VariantFile(a.out, "w", header=hdr)
        with open(a.summary, "w") as s:
            s.write("id\tregion\tsvtype\tn_carriers\tn_reset\tn_restored\tn_missing\tblacklist\n")
            for rec in vin:
                svtype = rec.info.get("SVTYPE")
                region = f"{rec.chrom}:{rec.pos - 1}-{rec.stop}"
                key = (rec.chrom, rec.pos - 1, rec.stop, svtype)
                carriers = labels.get(key, {})
                n_reset, n_restored, miss = 0, 0, 0
                for sm, (final, manual) in carriers.items():
                    if sm not in vcf_samples:
                        miss += 1
                        continue
                    fmt = rec.samples[sm]
                    if final == "non_NAHR":
                        if not fmt.get("NON_NAHR"):
                            fmt["OGT"] = gt_str(fmt["GT"])
                            fmt["GT"] = (0, 0)
                            n_reset += 1
                        src = source.get((key, sm), "unknown")
                        fmt["NON_NAHR"] = 2 if src in ("manual", "both") else 1
                        fmt["NAHR_REVIEW"] = src
                    elif manual == "NAHR":
                        if fmt.get("NON_NAHR"):
                            old = fmt.get("OGT")
                            if old and old != ".":
                                fmt["GT"] = tuple(None if x == "." else int(x) for x in old.split("/"))
                            fmt["NON_NAHR"] = 0
                            fmt["NAHR_REVIEW"] = None
                            n_restored += 1
                bl = region in blacklist
                if bl:
                    if "PASS" in rec.filter.keys():
                        rec.filter.clear()
                    rec.filter.add("BLACKLIST")
                if carriers or bl:
                    s.write(f"{rec.id}\t{region}\t{svtype}\t{len(carriers)}\t{n_reset}\t{n_restored}\t"
                            f"{miss}\t{bl}\n")
                vout.write(rec)
        vout.close()
        PYSCRIPT

        python3 relabel.py \
            --vcf ~{vcf} \
            --labels ~{carrier_labels} \
            ~{"--manual " + manual_labels} \
            --out relabeled.vcf.gz \
            --summary ~{prefix}.relabel_summary.tsv

        python3 /opt/sv-pipeline/05_annotation/scripts/compute_AFs.py relabeled.vcf.gz stdout \
            ~{"-p " + sample_pop_assignments} \
            ~{"-f " + ped_file} \
            ~{"--par " + par_bed} \
            ~{"--allosomes-list " + allosomes_list} \
            | bgzip -c > ~{prefix}.relabeled.vcf.gz
        tabix -p vcf ~{prefix}.relabeled.vcf.gz
    >>>

    output {
        File relabeled_vcf = "~{prefix}.relabeled.vcf.gz"
        File relabeled_vcf_idx = "~{prefix}.relabeled.vcf.gz.tbi"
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
