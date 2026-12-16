version 1.0

# Summarises TRGT-merged multi-sample VCFs (e.g. the per-contig outputs of TRGTMerge) per tandem-repeat locus.
# SummarizeTRGTMergedVcf (one job per VCF): for every record counts each allele across samples from the genotypes
# (haploid calls count once, missing alleles are no-calls) and writes a per-locus table (TRID, chrom, 0-based start /
# end with the padding base removed, ref length, motifs, unit length, ref copies, ref sequence, samples, haplotypes
# called / missing, ref AC / AF, number of ALT alleles, every ALT allele as "length bp (diff vs ref):AC" plus a parallel
# column of ALT sequences) and a per-allele table (one row per locus x allele, REF included: length, diff vs ref in bp
# and repeat-unit copies, AC, AF, sequence). Optional annotation TSV adds label columns (e.g. gene, disease) matched on
# TRID; its unit_len_col gives the repeat-unit length, else the first motif's length is used.
# ConcatTsvs joins the per-VCF tables (one header) in the order of vcfs.

import "../utils/Structs.wdl"
import "../utils/Helpers.wdl"

workflow SummarizeTRGTMerged {
    input {
        Array[File] vcfs
        String prefix

        File? annotation_tsv
        String annotation_key = "locus_id"
        String annotation_cols = "gene,disease_id,disease_category"
        String unit_len_col = "motif_len"

        String utils_docker

        RuntimeAttr? runtime_attr_summarize
        RuntimeAttr? runtime_attr_concat
    }

    parameter_meta {
        vcfs: "TRGT-merged multi-sample VCFs (bgzipped or plain), e.g. one per contig from TRGTMerge"
        prefix: "Prefix for output files"
        annotation_tsv: "Optional TSV of locus annotations with a column matching INFO/TRID"
        annotation_key: "Column of annotation_tsv matching TRID"
        annotation_cols: "Comma-separated annotation_tsv columns carried into both outputs"
        unit_len_col: "Column of annotation_tsv with the repeat-unit length in bp"
        utils_docker: "Image with python3"
    }

    scatter (i in range(length(vcfs))) {
        call SummarizeTRGTMergedVcf {
            input:
                vcf = vcfs[i],
                annotation_tsv = annotation_tsv,
                annotation_key = annotation_key,
                annotation_cols = annotation_cols,
                unit_len_col = unit_len_col,
                prefix = "~{prefix}.shard~{i}",
                docker = utils_docker,
                runtime_attr_override = runtime_attr_summarize
        }
    }

    call Helpers.ConcatTsvs as ConcatLoci {
        input:
            tsvs = SummarizeTRGTMergedVcf.loci_tsv,
            sort_output = false,
            preserve_header = true,
            compressed_tsvs = true,
            compressed_output = true,
            prefix = "~{prefix}.trgt_merged.loci",
            docker = utils_docker,
            runtime_attr_override = runtime_attr_concat
    }

    call Helpers.ConcatTsvs as ConcatAlleles {
        input:
            tsvs = SummarizeTRGTMergedVcf.alleles_tsv,
            sort_output = false,
            preserve_header = true,
            compressed_tsvs = true,
            compressed_output = true,
            prefix = "~{prefix}.trgt_merged.alleles",
            docker = utils_docker,
            runtime_attr_override = runtime_attr_concat
    }

    output {
        File loci_tsv = ConcatLoci.concatenated_tsv
        File alleles_tsv = ConcatAlleles.concatenated_tsv
    }
}

task SummarizeTRGTMergedVcf {
    input {
        File vcf
        File? annotation_tsv
        String annotation_key
        String annotation_cols
        String unit_len_col
        String prefix
        String docker
        RuntimeAttr? runtime_attr_override
    }

    command <<<
        set -euo pipefail

        cat <<'PYEOF' > summarize_trgt_merged.py
import csv
import gzip
import sys

vcf, annotation, key, cols_arg, unit_col, out_loci, out_alleles = sys.argv[1:8]
csv.field_size_limit(sys.maxsize)


def open_any(p):
    with open(p, "rb") as fh:
        magic = fh.read(2)
    return gzip.open(p, "rt") if magic == b"\x1f\x8b" else open(p)


ann, ann_cols, unit_ann = {}, [], {}
if annotation:
    ann_cols = [c for c in cols_arg.split(",") if c]
    with open_any(annotation) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            ann[r[key]] = [r.get(c, "") for c in ann_cols]
            u = r.get(unit_col, "")
            if u.isdigit() and int(u) > 0:
                unit_ann[r[key]] = int(u)

loci_cols = ["TRID", "chrom", "start", "end", "ref_len", "motifs", "unit_len", "ref_copies", "ref_seq"] + ann_cols + [
    "n_samples", "n_haplotypes_called", "n_haplotypes_missing", "ref_AC", "ref_AF", "n_alt_alleles",
    "alt_alleles_len_diff_AC", "alt_alleles_seq"]
allele_cols = ["TRID", "chrom", "start", "end", "ref_len", "motifs", "unit_len"] + ann_cols + [
    "allele_index", "is_ref", "length", "diff_from_ref", "diff_copies", "AC", "AF", "n_haplotypes_called", "sequence"]
lo = gzip.open(out_loci, "wt")
al = gzip.open(out_alleles, "wt")
wl = csv.writer(lo, delimiter="\t", lineterminator="\n")
wa = csv.writer(al, delimiter="\t", lineterminator="\n")
wl.writerow(loci_cols)
wa.writerow(allele_cols)
n_loci = 0
samples = []
with open_any(vcf) as fh:
    for line in fh:
        if line.startswith("##"):
            continue
        f = line.rstrip("\n").split("\t")
        if line.startswith("#"):
            samples = f[9:]
            continue
        info = dict(kv.partition("=")[::2] for kv in f[7].split(";"))
        chrom, pos, ref, alt = f[0], int(f[1]), f[3], f[4]
        trid = info.get("TRID", f[2])
        # TRGT records carry one padding base; the repeat starts (0-based) at the padding base's 1-based POS
        seqs = [s[1:] for s in [ref] + ([] if alt == "." else alt.split(","))]
        start = pos
        end = start + len(seqs[0])
        gi = f[8].split(":").index("GT")
        ac = [0] * len(seqs)
        missing = 0
        for s in f[9:]:
            for g in s.split(":")[gi].replace("|", "/").split("/"):
                if g == ".":
                    missing += 1
                else:
                    ac[int(g)] += 1
        an = sum(ac)
        ref_len = len(seqs[0])
        motifs = info.get("MOTIFS", "")
        unit = unit_ann.get(trid, len(motifs.split(",")[0]) if motifs else 1)
        ex = ann.get(trid, [""] * len(ann_cols))
        alts = [(len(seqs[i]), len(seqs[i]) - ref_len, ac[i], seqs[i]) for i in range(1, len(seqs))]
        order = sorted(range(len(alts)), key=lambda i: (alts[i][1], -alts[i][2]))
        wl.writerow([trid, chrom, start, end, ref_len, motifs, unit, "%.4g" % (ref_len / unit), seqs[0]] + ex + [
            len(samples), an, missing, ac[0], "%.4g" % (ac[0] / an) if an else "", len(alts),
            ";".join("%d bp (%+d):%d" % alts[i][:3] for i in order), ";".join(alts[i][3] for i in order)])
        for i, s in enumerate(seqs):
            wa.writerow([trid, chrom, start, end, ref_len, motifs, unit] + ex + [
                i, int(i == 0), len(s), len(s) - ref_len, "%.4g" % ((len(s) - ref_len) / unit), ac[i],
                "%.4g" % (ac[i] / an) if an else "", an, s])
        n_loci += 1
lo.close()
al.close()
sys.stderr.write("%s: %d loci, %d samples\n" % (vcf, n_loci, len(samples)))
PYEOF

        python3 summarize_trgt_merged.py \
            ~{vcf} \
            "~{default="" annotation_tsv}" \
            "~{annotation_key}" \
            "~{annotation_cols}" \
            "~{unit_len_col}" \
            ~{prefix}.loci.tsv.gz \
            ~{prefix}.alleles.tsv.gz
    >>>

    output {
        File loci_tsv = "~{prefix}.loci.tsv.gz"
        File alleles_tsv = "~{prefix}.alleles.tsv.gz"
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 1,
        mem_gb: 4,
        disk_gb: 3 * ceil(size(vcf, "GB")) + 10,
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
