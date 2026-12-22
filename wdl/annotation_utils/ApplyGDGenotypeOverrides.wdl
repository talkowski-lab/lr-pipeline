version 1.0

import "../utils/Structs.wdl"

workflow ApplyGDGenotypeOverrides {
    input {
        File vcf
        File vcf_idx
        File overrides
        String prefix

        File? sample_pop_assignments
        File? ped_file
        File? par_bed
        File? allosomes_list

        String sv_pipeline_docker

        RuntimeAttr? runtime_attr_apply_overrides
    }

    call ApplyOverrides {
        input:
            vcf = vcf,
            vcf_idx = vcf_idx,
            overrides = overrides,
            sample_pop_assignments = sample_pop_assignments,
            ped_file = ped_file,
            par_bed = par_bed,
            allosomes_list = allosomes_list,
            prefix = prefix,
            docker = sv_pipeline_docker,
            runtime_attr_override = runtime_attr_apply_overrides
    }

    output {
        File overridden_vcf = ApplyOverrides.overridden_vcf
        File overridden_vcf_idx = ApplyOverrides.overridden_vcf_idx
        File override_report = ApplyOverrides.override_report
    }
}

task ApplyOverrides {
    input {
        File vcf
        File vcf_idx
        File overrides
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

        cat > overrides.py <<'PYSCRIPT'
        import argparse
        import collections
        import re

        import pysam

        p = argparse.ArgumentParser()
        p.add_argument("--vcf", required=True)
        p.add_argument("--overrides", required=True)
        p.add_argument("--out", required=True)
        p.add_argument("--report", required=True)
        a = p.parse_args()

        # region chrom:start-end (start = POS - 1, end = INFO/END), or ~<regex> matched against the record ID,
        # svtype DEL/DUP/*, sample ID or *, action restore / restore_auto / restore_manual / reset, note
        ACTIONS = ("restore", "restore_auto", "restore_manual", "reset")
        items = []
        with open(a.overrides) as f:
            cols = f.readline().rstrip("\n").split("\t")
            for n, line in enumerate(f, start=2):
                if not line.strip():
                    continue
                r = dict(zip(cols, line.rstrip("\n").split("\t")))
                action = r["action"].strip()
                if action not in ACTIONS:
                    raise SystemExit(f"line {n}: bad action {action!r}")
                region = r["region"].strip()
                if region.startswith("~"):
                    try:
                        re.compile(region[1:])
                    except re.error as e:
                        raise SystemExit(f"line {n}: bad regex {region[1:]!r}: {e}")
                items.append((region, r["svtype"].strip(), r["sample"].strip(), action, r.get("note", "")))

        by_region = collections.defaultdict(list)
        by_id_regex = []
        for it in items:
            if it[0].startswith("~"):
                by_id_regex.append((re.compile(it[0][1:]), it))
            else:
                by_region[it[0]].append(it)
        n_records = collections.Counter()
        n_changed = collections.Counter()

        vin = pysam.VariantFile(a.vcf)
        vout = pysam.VariantFile(a.out, "w", header=vin.header)
        for rec in vin:
            region = f"{rec.chrom}:{rec.pos - 1}-{rec.stop}"
            matched = list(by_region.get(region, []))
            matched += [it for pat, it in by_id_regex if rec.id is not None and pat.search(rec.id)]
            for it in matched:
                _, svtype, sample, action, _note = it
                if svtype != "*" and rec.info.get("SVTYPE") != svtype:
                    continue
                n_records[it] += 1
                targets = vin.header.samples if sample == "*" else [sample]
                for sm in targets:
                    if sm not in rec.samples:
                        continue
                    fmt = rec.samples[sm]
                    if action.startswith("restore"):
                        if not fmt.get("NON_NAHR"):
                            continue
                        review = fmt.get("NAHR_REVIEW") or "unknown"
                        if action == "restore_auto" and review not in ("auto", "unknown"):
                            continue
                        if action == "restore_manual" and review not in ("manual", "both"):
                            continue
                        old = fmt.get("OGT")
                        if not old or old == ".":
                            continue
                        fmt["GT"] = tuple(None if x == "." else int(x) for x in old.split("/"))
                        fmt["NON_NAHR"] = 0
                        fmt["NAHR_REVIEW"] = None
                    else:
                        gt = fmt["GT"]
                        if not any(x for x in gt if x):
                            continue
                        fmt["OGT"] = "/".join("." if x is None else str(x) for x in gt)
                        fmt["GT"] = (0, 0)
                        fmt["NON_NAHR"] = 2
                        fmt["NAHR_REVIEW"] = "manual"
                    n_changed[it] += 1
            vout.write(rec)
        vout.close()

        with open(a.report, "w") as f:
            f.write("region\tsvtype\tsample\taction\tn_records\tn_genotypes\tnote\n")
            for it in items:
                region, svtype, sample, action, note = it
                f.write(f"{region}\t{svtype}\t{sample}\t{action}\t{n_records[it]}\t{n_changed[it]}\t{note}\n")

        empty = [it for it in items if n_changed[it] == 0]
        if empty:
            for it in empty:
                why = "no record matched this region / svtype" if n_records[it] == 0 else \
                      "records matched but no genotype qualified"
                print(f"ERROR: {it[0]} {it[1]} {it[2]} {it[3]}: {why}")
            raise SystemExit(1)
        PYSCRIPT

        python3 overrides.py \
            --vcf ~{vcf} \
            --overrides ~{overrides} \
            --out overridden.vcf.gz \
            --report ~{prefix}.override_report.tsv

        python3 /opt/sv-pipeline/05_annotation/scripts/compute_AFs.py overridden.vcf.gz stdout \
            ~{"-p " + sample_pop_assignments} \
            ~{"-f " + ped_file} \
            ~{"--par " + par_bed} \
            ~{"--allosomes-list " + allosomes_list} \
            | bgzip -c > ~{prefix}.override.vcf.gz
        tabix -p vcf ~{prefix}.override.vcf.gz
    >>>

    output {
        File overridden_vcf = "~{prefix}.override.vcf.gz"
        File overridden_vcf_idx = "~{prefix}.override.vcf.gz.tbi"
        File override_report = "~{prefix}.override_report.tsv"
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
