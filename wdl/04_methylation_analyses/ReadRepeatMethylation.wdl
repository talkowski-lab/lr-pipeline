version 1.0

import "../utils/Structs.wdl"

# Per-read CpG methylation (PacBio MM/ML 5mC) inside tandem repeats, including sequence inserted relative to the
# reference, and in their flanks, for many samples x many sites, streaming only the reads over each site from the
# aligned BAMs (gs:// paths are read remotely, not localized).
#
# sites_tsv: tab-separated, one site per line: site_id, repeat (chrom:start-end, 1-based inclusive), and optionally
# left_flank and right_flank (bp; '.' or missing = the workflow defaults). Lines starting with '#' or 'site_id' are
# skipped. PrepareSites takes, once, the left / right anchors (anchor_len bp of reference on each side of the repeat)
# and the reference repeat length. Per sample, every primary read over a site is searched for the anchors in its own
# sequence (the left anchor within search_window bp of where the read aligns to the repeat start), so expansions held
# as insertions or soft clips are measured in full; CpG calls between and around the anchors are summarised per read.

workflow ReadRepeatMethylation {
    input {
        Array[String] aligned_bams
        Array[String] sample_ids
        File sites_tsv
        String prefix

        Int left_flank = 500
        Int right_flank = 500
        Int anchor_len = 30
        Int kmer_len = 14
        Int search_window = 500
        Float min_prob = 0.5
        String? requester_pays_project

        File ref_fa
        File ref_fai

        String pysam_docker = "quay.io/biocontainers/pysam:0.24.1--py312hf5ad864_0"

        RuntimeAttr? runtime_attr_prepare_sites
        RuntimeAttr? runtime_attr_sample_repeat_methylation
        RuntimeAttr? runtime_attr_merge_sample_tables
    }

    call PrepareSites {
        input:
            sites_tsv = sites_tsv,
            left_flank = left_flank,
            right_flank = right_flank,
            anchor_len = anchor_len,
            ref_fa = ref_fa,
            ref_fai = ref_fai,
            prefix = prefix,
            docker = pysam_docker,
            runtime_attr_override = runtime_attr_prepare_sites
    }

    scatter (i in range(length(aligned_bams))) {
        call SampleRepeatMethylation {
            input:
                aligned_bam = aligned_bams[i],
                sample_id = sample_ids[i],
                sites = PrepareSites.sites,
                kmer_len = kmer_len,
                search_window = search_window,
                min_prob = min_prob,
                requester_pays_project = requester_pays_project,
                prefix = "~{prefix}.~{sample_ids[i]}",
                docker = pysam_docker,
                runtime_attr_override = runtime_attr_sample_repeat_methylation
        }
    }

    call MergeSampleTables {
        input:
            sample_summaries = SampleRepeatMethylation.summary,
            sample_reads = SampleRepeatMethylation.reads,
            prefix = prefix,
            docker = pysam_docker,
            runtime_attr_override = runtime_attr_merge_sample_tables
    }

    output {
        File sites = PrepareSites.sites
        File summary = MergeSampleTables.summary
        File reads = MergeSampleTables.reads
        Array[File] sample_cpgs = SampleRepeatMethylation.cpgs
    }
}

task PrepareSites {
    input {
        File sites_tsv
        Int left_flank
        Int right_flank
        Int anchor_len
        File ref_fa
        File ref_fai
        String prefix
        String docker
        RuntimeAttr? runtime_attr_override
    }

    command <<<
        set -euo pipefail

        cat <<'PYEOF' > prepare_sites.py
import re
import sys

import pysam

sites, ref_fa, left_flank, right_flank, anchor_len, out = sys.argv[1:7]
fa = pysam.FastaFile(ref_fa)
n = 0
with open(sites) as fh, open(out, "w") as fo:
    cols = ["site_id", "repeat", "chrom", "start", "end", "left_flank", "right_flank", "ref_repeat_len", "left_anchor",
            "right_anchor", "ref_repeat_seq"]
    fo.write("\t".join(cols) + "\n")
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if not line.strip() or line.startswith(("#", "site_id")):
            continue
        m = re.fullmatch(r"(\S+):([\d,]+)-([\d,]+)", f[1])
        if not m:
            sys.exit(f"bad repeat {f[1]} for {f[0]}: use chrom:start-end (1-based, inclusive)")
        chrom, s, e = m.group(1), int(m.group(2).replace(",", "")), int(m.group(3).replace(",", ""))
        lf = f[2] if len(f) > 2 and f[2] not in ("", ".") else left_flank
        rf = f[3] if len(f) > 3 and f[3] not in ("", ".") else right_flank
        a = int(anchor_len)
        left = fa.fetch(chrom, s - 1 - a, s - 1).upper()
        right = fa.fetch(chrom, e, e + a).upper()
        seq = fa.fetch(chrom, s - 1, e).upper()
        fo.write(f"{f[0]}\t{chrom}:{s}-{e}\t{chrom}\t{s}\t{e}\t{lf}\t{rf}\t{e - s + 1}\t{left}\t{right}\t{seq}\n")
        n += 1
print(f"{n} sites", file=sys.stderr)
PYEOF
        python3 prepare_sites.py ~{sites_tsv} ~{ref_fa} ~{left_flank} ~{right_flank} ~{anchor_len} ~{prefix}.sites.tsv
    >>>

    output {
        File sites = "~{prefix}.sites.tsv"
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 1,
        mem_gb: 2,
        disk_gb: ceil(size(ref_fa, "GB")) + 10,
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

task SampleRepeatMethylation {
    input {
        String aligned_bam
        String sample_id
        File sites
        Int kmer_len
        Int search_window
        Float min_prob
        String? requester_pays_project
        String prefix
        String docker
        RuntimeAttr? runtime_attr_override
    }

    command <<<
        set -euo pipefail

        cat <<'PYEOF' > sample_repeat_methylation.py
import csv
import gzip
import json
import os
import statistics
import sys
import urllib.request

bam_path, sample, sites, k, window, min_prob, prefix = sys.argv[1:8]
k, window, min_prob = int(k), int(window), float(min_prob)
if bam_path.startswith("gs://") and "GCS_OAUTH_TOKEN" not in os.environ:
    try:
        req = urllib.request.Request("http://metadata.google.internal/computeMetadata/v1/instance/service-accounts/default/token",
                                     headers={"Metadata-Flavor": "Google"})
        os.environ["GCS_OAUTH_TOKEN"] = json.load(urllib.request.urlopen(req, timeout=10))["access_token"]
    except OSError as err:
        print(f"no token from the metadata server ({err}); reading anonymously", file=sys.stderr)
import pysam  # noqa: E402  (after the token is set, htslib reads it when the file is opened)

COMP = str.maketrans("ACGTN", "TGCAN")


def rc(s):
    return s.translate(COMP)[::-1]


def find_anchor(seq, anchor, last=False, lo=0, hi=None):
    hi = len(seq) if hi is None else hi
    for off in (range(len(anchor) - k, -1, -1) if last else range(0, len(anchor) - k + 1)):
        i = seq.find(anchor[off:off + k], max(lo, 0), hi)
        if i >= 0:
            return i - off, i - off + len(anchor)
    return None


def query_pos_at(r, ref_pos):
    best = None
    for q, p in r.get_aligned_pairs(matches_only=True):
        if p > ref_pos:
            break
        best = q
    return best


def read_one(r, site):
    """Per-read record and CpG calls for one site."""
    lf, rf, ref_len = int(site["left_flank"]), int(site["right_flank"]), int(site["ref_repeat_len"])
    base = {"read": r.query_name, "flag": r.flag, "mapq": r.mapping_quality,
            "HP": r.get_tag("HP") if r.has_tag("HP") else "", "PS": r.get_tag("PS") if r.has_tag("PS") else ""}
    if r.cigartuples and any(op == 5 for op, _ in r.cigartuples):
        return {**base, "status": "hard_clipped"}, []
    seq = r.get_forward_sequence()
    if not seq:
        return {**base, "status": "no_sequence"}, []
    calls = {}
    for key, v in (r.modified_bases_forward or {}).items():
        if key[0] == "C" and key[2] == "m":
            calls.update({p: q / 255 for p, q in v})
    n = len(seq)
    orient = "-" if r.is_reverse else "+"
    s = r.query_sequence
    q0 = query_pos_at(r, int(site["start"]) - 1)
    q0 = 0 if q0 is None else q0
    la = find_anchor(s, site["left_anchor"], last=True, lo=q0 - window - len(site["left_anchor"]), hi=q0 + window)
    ra = find_anchor(s, site["right_anchor"], lo=la[1]) if la else None
    if not (la and ra):
        return {**base, "orientation": orient, "read_len": n,
                "status": "left_anchor_not_found" if not la else "right_anchor_not_found"}, []
    rs, re_ = la[1], ra[0]
    L = re_ - rs
    cp = []
    for p_fwd, prob in calls.items():
        p = p_fwd if orient == "+" else n - 2 - p_fwd
        rel = p - rs
        if -lf <= rel < L + rf and s[p:p + 2] == "CG":
            part = "left_flank" if rel < 0 else ("repeat" if rel < L else "right_flank")
            cp.append((rel if rel < L else rel - L + ref_len, part, prob))
    stat = {**base, "orientation": orient, "status": "ok" if calls else "ok_no_MM", "read_len": n, "repeat_len": L,
            "repeat_cpg_sites": s[rs:re_].count("CG"), "left_flank_bp_in_read": min(lf, rs),
            "right_flank_bp_in_read": min(rf, n - re_), "repeat_seq": s[rs:re_]}
    for part in ("repeat", "left_flank", "right_flank"):
        v = [x[2] for x in cp if x[1] == part]
        stat[f"{part}_n_cpg"] = len(v)
        stat[f"{part}_mean_prob"] = round(sum(v) / len(v), 3) if v else ""
        stat[f"{part}_frac_meth"] = round(sum(x >= min_prob for x in v) / len(v), 3) if v else ""
    return stat, cp


def mean(v):
    v = [float(x) for x in v if x != ""]
    return round(sum(v) / len(v), 3) if v else ""


read_cols = ["sample", "site_id", "repeat", "read", "flag", "mapq", "HP", "PS", "orientation", "status", "read_len",
             "repeat_len", "repeat_cpg_sites", "repeat_n_cpg", "repeat_mean_prob", "repeat_frac_meth",
             "left_flank_bp_in_read", "left_flank_n_cpg", "left_flank_mean_prob", "left_flank_frac_meth",
             "right_flank_bp_in_read", "right_flank_n_cpg", "right_flank_mean_prob", "right_flank_frac_meth", "repeat_seq"]
sum_cols = ["sample", "site_id", "repeat", "ref_repeat_len", "haplotype", "n_reads", "n_spanning", "n_spanning_with_MM",
            "repeat_len_min", "repeat_len_median", "repeat_len_max", "repeat_mean_prob", "repeat_frac_meth",
            "left_flank_mean_prob", "right_flank_mean_prob"]
bam = pysam.AlignmentFile(bam_path, "rb")
with open(sites) as fh:
    site_rows = list(csv.DictReader(fh, delimiter="\t"))
with gzip.open(f"{prefix}.reads.tsv.gz", "wt") as fr, gzip.open(f"{prefix}.cpgs.tsv.gz", "wt") as fc, \
        open(f"{prefix}.summary.tsv", "w") as fs:
    fr.write("\t".join(read_cols) + "\n")
    fc.write("sample\tsite_id\tread\tHP\trepeat_len\tpos\tpart\tprob\n")
    fs.write("\t".join(sum_cols) + "\n")
    for site in site_rows:
        recs = list(bam.fetch(site["chrom"], int(site["start"]) - 1, int(site["end"])))
        primary = {r.query_name for r in recs if not r.is_secondary and not r.is_supplementary}
        seen, rows = set(), []
        for r in recs:
            if r.is_secondary or r.query_name in seen or (r.is_supplementary and r.query_name in primary):
                continue
            seen.add(r.query_name)
            stat, cp = read_one(r, site)
            stat.update({"sample": sample, "site_id": site["site_id"], "repeat": site["repeat"]})
            rows.append(stat)
            fr.write("\t".join(str(stat.get(c, "")) for c in read_cols) + "\n")
            for pos, part, prob in cp:
                fc.write(f"{sample}\t{site['site_id']}\t{r.query_name}\t{stat['HP']}\t{stat['repeat_len']}\t{pos}\t{part}\t"
                         f"{round(prob, 3)}\n")
        groups = {"all": rows}
        for x in rows:
            groups.setdefault(f"HP{x['HP']}" if x["HP"] != "" else "untagged", []).append(x)
        for hap, g in groups.items():
            ok = [x for x in g if x["status"].startswith("ok")]
            mm = [x for x in ok if x["status"] == "ok"]
            lens = [x["repeat_len"] for x in ok]
            fs.write("\t".join(map(str, [
                sample, site["site_id"], site["repeat"], site["ref_repeat_len"], hap, len(g), len(ok), len(mm),
                min(lens) if lens else "", statistics.median(lens) if lens else "", max(lens) if lens else "",
                mean([x["repeat_mean_prob"] for x in mm]), mean([x["repeat_frac_meth"] for x in mm]),
                mean([x["left_flank_mean_prob"] for x in mm]), mean([x["right_flank_mean_prob"] for x in mm])])) + "\n")
        print(f"{site['site_id']}: {len(rows)} reads, {sum(x['status'].startswith('ok') for x in rows)} spanning",
              file=sys.stderr)
PYEOF
        ~{if defined(requester_pays_project) then "export GCS_REQUESTER_PAYS_PROJECT=" + requester_pays_project else ""}
        python3 sample_repeat_methylation.py ~{aligned_bam} ~{sample_id} ~{sites} ~{kmer_len} ~{search_window} ~{min_prob} ~{prefix}
    >>>

    output {
        File summary = "~{prefix}.summary.tsv"
        File reads = "~{prefix}.reads.tsv.gz"
        File cpgs = "~{prefix}.cpgs.tsv.gz"
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 1,
        mem_gb: 4,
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

task MergeSampleTables {
    input {
        Array[File] sample_summaries
        Array[File] sample_reads
        String prefix
        String docker
        RuntimeAttr? runtime_attr_override
    }

    command <<<
        set -euo pipefail

        cat <<'PYEOF' > merge_tables.py
import gzip
import sys

list_file, out, gz = sys.argv[1], sys.argv[2], sys.argv[3] == "gz"
with open(list_file) as fh:
    paths = [x.strip() for x in fh if x.strip()]
with gzip.open(out, "wt") as fo:
    for i, p in enumerate(paths):
        with (gzip.open(p, "rt") if gz else open(p)) as fi:
            header = fi.readline()
            if i == 0:
                fo.write(header)
            for line in fi:
                fo.write(line)
print(f"{len(paths)} files -> {out}", file=sys.stderr)
PYEOF
        python3 merge_tables.py ~{write_lines(sample_summaries)} ~{prefix}.summary.tsv.gz plain
        python3 merge_tables.py ~{write_lines(sample_reads)} ~{prefix}.reads.tsv.gz gz
    >>>

    output {
        File summary = "~{prefix}.summary.tsv.gz"
        File reads = "~{prefix}.reads.tsv.gz"
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 1,
        mem_gb: 2,
        disk_gb: 3 * ceil(size(sample_reads, "GB") + size(sample_summaries, "GB")) + 10,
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
