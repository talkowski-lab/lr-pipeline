version 1.0

import "../utils/Structs.wdl"

workflow ExtractLargeDelDupCarriers {
    input {
        Array[File] vcfs
        Array[File] vcf_idxs
        Array[String] contigs
        String prefix

        String samples
        Int min_len = 10000
        Boolean pass_only = true
        File dup_origins

        String utils_docker

        RuntimeAttr? runtime_attr_extract_carriers
        RuntimeAttr? runtime_attr_summarize_carriers
    }

    scatter (i in range(length(vcfs))) {
        call ExtractCarriers {
            input:
                vcf = vcfs[i],
                vcf_idx = vcf_idxs[i],
                samples = samples,
                min_len = min_len,
                pass_only = pass_only,
                dup_origins = dup_origins,
                prefix = "~{prefix}.~{contigs[i]}",
                docker = utils_docker,
                runtime_attr_override = runtime_attr_extract_carriers
        }
    }

    call SummarizeCarriers {
        input:
            beds = ExtractCarriers.bed,
            details = ExtractCarriers.detail,
            samples = samples,
            prefix = prefix,
            docker = utils_docker,
            runtime_attr_override = runtime_attr_summarize_carriers
    }

    output {
        Array[File] contig_beds = ExtractCarriers.bed
        File del_dup_bed = SummarizeCarriers.bed
        File del_dup_detail = SummarizeCarriers.detail
        File sample_svtype_counts = SummarizeCarriers.counts
    }
}

task ExtractCarriers {
    input {
        File vcf
        File vcf_idx
        String samples
        Int min_len
        Boolean pass_only
        File dup_origins
        String prefix
        String docker
        RuntimeAttr? runtime_attr_override
    }

    command <<<
        set -euo pipefail

        bcftools view --no-version -s ~{samples} \
            -i 'INFO/allele_length > ~{min_len} || INFO/allele_length < -~{min_len}' ~{vcf} \
            | bcftools query -f '%CHROM\t%POS\t%INFO/END\t%ID\t%INFO/allele_type\t%INFO/allele_length\t%INFO/ORIGIN\t%FILTER[\t%GT]\n' \
            > sites.tsv
        bcftools view -h -s ~{samples} ~{vcf} | bcftools query -l > samples.txt

        python3 <<'CODE'
        import gzip
        import re

        pass_only = "~{pass_only}" == "true"
        coord = re.compile(r"(chr[0-9XYM]+):(\d+)-(\d+)")
        dup = {}
        with gzip.open("~{dup_origins}", "rt") if "~{dup_origins}".endswith(".gz") else open("~{dup_origins}") as f:
            next(f)
            for line in f:
                vid, chrom, start, end, subtype, _ = line.rstrip("\n").split("\t")
                dup[vid] = (chrom, int(start), int(end), subtype)
        samples = [s.strip() for s in open("samples.txt") if s.strip()]
        rows = []
        for line in open("sites.tsv"):
            chrom, pos, end, vid, atype, alen, origin, filt, *gts = line.rstrip("\n").split("\t")
            if pass_only and filt != "PASS":
                continue
            if atype == "del":
                del_end = int(end) if end.isdigit() else int(pos) + abs(int(alen))
                iv, svtype, sub = (chrom, int(pos) - 1, del_end), "DEL", "deletion"
            elif atype == "dup":
                m = coord.match(origin)
                if not m:
                    continue
                iv, svtype, sub = (m.group(1), int(m.group(2)) - 1, int(m.group(3))), "DUP", "VCF dup (ORIGIN)"
            elif vid in dup:
                c, s, e, sub = dup[vid]
                iv, svtype = (c, s, e), "DUP"
            else:
                continue
            for smp, gt in zip(samples, gts):
                if "1" in re.split(r"[/|]", gt):
                    rows.append((iv[0], iv[1], iv[2], svtype, smp, vid, sub, alen, filt))
        rows.sort(key=lambda x: (x[0], x[1], x[2], x[4]))
        with open("~{prefix}.del_dup.bed", "w") as b, open("~{prefix}.del_dup.detail.tsv", "w") as d:
            for x in rows:
                b.write("\t".join(map(str, x[:5])) + "\n")
                d.write("\t".join(map(str, x)) + "\n")
        CODE
    >>>

    output {
        File bed = "~{prefix}.del_dup.bed"
        File detail = "~{prefix}.del_dup.detail.tsv"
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

task SummarizeCarriers {
    input {
        Array[File] beds
        Array[File] details
        String samples
        String prefix
        String docker
        RuntimeAttr? runtime_attr_override
    }

    command <<<
        set -euo pipefail

        cat ~{sep=' ' beds} | sort -k1,1V -k2,2n -k3,3n -k5,5 > ~{prefix}.del_dup.bed
        printf 'chr\tstart\tend\ttype\tsample\tID\tsubtype\tallele_length\tFILTER\n' > ~{prefix}.del_dup.detail.tsv
        cat ~{sep=' ' details} | sort -k1,1V -k2,2n -k3,3n -k5,5 >> ~{prefix}.del_dup.detail.tsv

        python3 <<'CODE'
        from collections import Counter

        samples = "~{samples}".split(",")
        cnt = Counter()
        for line in open("~{prefix}.del_dup.bed"):
            f = line.rstrip("\n").split("\t")
            cnt[(f[4], f[3])] += 1
        with open("~{prefix}.sample_svtype_counts.tsv", "w") as o:
            o.write("sample\tDEL\tDUP\ttotal\n")
            for s in samples:
                o.write(f"{s}\t{cnt[(s, 'DEL')]}\t{cnt[(s, 'DUP')]}\t{cnt[(s, 'DEL')] + cnt[(s, 'DUP')]}\n")
        CODE
    >>>

    output {
        File bed = "~{prefix}.del_dup.bed"
        File detail = "~{prefix}.del_dup.detail.tsv"
        File counts = "~{prefix}.sample_svtype_counts.tsv"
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
