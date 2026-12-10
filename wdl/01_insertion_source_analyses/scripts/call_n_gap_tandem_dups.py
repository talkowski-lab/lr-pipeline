#!/usr/bin/env python3
"""Relabel unresolved insertions that are tandem duplications split by an assembly gap (a run of N).

For an unresolved insertion containing N: hg38 alignments (>= --min-ident) on the site chromosome within --local bp of
the site must cover >= --min-cov of its non-N bases, their target intervals must merge into one segment (>= 90% covered)
that touches or spans the site (+/- 1 kb), and non-N length / segment length must be within --ratio. The call becomes
final_group "duplication", final_class "tandem duplication"; "insertion point inside the unit" when the piece right of
the site comes first in the insertion. Other rows are copied unchanged.
"""
import argparse
import csv
import gzip
import re
import sys
from collections import defaultdict


def opener(path, mode="rt"):
    return gzip.open(path, mode) if path.endswith(".gz") else open(path, mode)


def union(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def ulen(iv):
    return sum(e - s for s, e in union(iv))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--table", required=True, help="final annotation table (ID, len, final_group, ...)")
    ap.add_argument("--paf", required=True, help="hg38 minimap2 PAF of the insertions (query = ID)")
    ap.add_argument("--sequences", required=True, help="FASTA of inserted sequences (headers = IDs)")
    ap.add_argument("--min-ident", type=float, default=0.9, help="alignment identity [0.9]")
    ap.add_argument("--min-cov", type=float, default=0.9, help="share of non-N bases covered [0.9]")
    ap.add_argument("--local", type=int, default=1000000, help="max distance of the copy from the site [1000000]")
    ap.add_argument("--ratio", default="0.8,1.25", help="allowed non-N length / unit length [0.8,1.25]")
    ap.add_argument("--out", required=True, help="output table (same columns)")
    ap.add_argument("--calls", help="optional TSV of the relabelled calls")
    a = ap.parse_args()
    rlo, rhi = map(float, a.ratio.split(","))

    with opener(a.table) as f:
        rd = csv.DictReader(f, delimiter="\t")
        cols = rd.fieldnames
        rows = list(rd)
    cand = {r["ID"]: r for r in rows if r["final_group"] == "unresolved"}
    seqs, cur = {}, None
    with opener(a.sequences) as f:
        for line in f:
            if line.startswith(">"):
                cur = line[1:].split()[0]
                cur = cur if cur in cand else None
                if cur:
                    seqs[cur] = []
            elif cur:
                seqs[cur].append(line.strip().upper())
    seqs = {k: "".join(v) for k, v in seqs.items() if "N" in "".join(v)}
    hits = defaultdict(list)
    with opener(a.paf) as f:
        for line in f:
            p = line.split("\t")
            if p[0] in seqs and int(p[10]) and int(p[9]) / int(p[10]) >= a.min_ident:
                hits[p[0]].append((int(p[1]), int(p[2]), int(p[3]), p[4], p[5], int(p[7]), int(p[8]), int(p[9]) / int(p[10])))

    calls = []
    for vid, s in seqs.items():
        chrom, pos = vid.split("-")[0], int(vid.split("-")[1])
        loc = [h for h in hits.get(vid, []) if h[4] == chrom and h[5] < pos + a.local and h[6] > pos - a.local]
        if not loc:
            continue
        off = loc[0][0] - len(s)  # 1 when the PAF query is the full ALT (anchor base first)
        n_runs = [(m.start() + off, m.end() + off) for m in re.finditer("N+", s)]
        n_n = sum(e - b for b, e in n_runs)
        nonn = len(s) - n_n
        q = union([(h[1], h[2]) for h in loc])
        cov_n = sum(max(0, min(e, ne) - max(b, nb)) for b, e in q for nb, ne in n_runs)
        cov = (ulen(q) - cov_n) / nonn if nonn else 0
        ts, te = min(h[5] for h in loc), max(h[6] for h in loc)
        unit = te - ts
        if cov < a.min_cov or ulen([(h[5], h[6]) for h in loc]) / unit < 0.9 or not ts - 1000 <= pos <= te + 1000:
            continue
        if not rlo <= nonn / unit <= rhi:
            continue
        strand = "+" if all(h[3] == "+" for h in loc) else "mixed"
        ident = sum(h[7] * (h[2] - h[1]) for h in loc) / sum(h[2] - h[1] for h in loc)
        first = min(loc, key=lambda h: h[1])
        inside = ts + 1000 < pos < te - 1000 and first[5] >= pos - 50
        where = "insertion point inside the unit" if inside else "insertion point at the unit's edge"
        detail = (f"unit {chrom}:{ts + 1}-{te} ({strand}, {unit} bp, identity {ident:.3f}), "
                  f"non-N insertion / unit {nonn / unit:.2f}, {where}; assembly gap: {n_n} N in {len(n_runs)} run(s), "
                  f"{cov:.0%} of the {nonn} non-N bases aligned")
        calls.append((vid, len(s), n_n, f"{chrom}:{ts + 1}-{te}", unit, f"{cov:.3f}", f"{ident:.3f}", inside))
        r = cand[vid]
        r["final_group"], r["final_class"] = "duplication", "tandem duplication"
        r["final_detail"] = detail + (" | " + r["final_detail"] if r["final_detail"] else "")

    with opener(a.out, "wt") as o:
        w = csv.DictWriter(o, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    if a.calls:
        with open(a.calls, "w") as o:
            o.write("ID\tlen\tn_N\tunit\tunit_len\tnonN_cov\tidentity\tinsertion_point_inside\n")
            for c in calls:
                o.write("\t".join(map(str, c)) + "\n")
    print(f"{len(calls)} N-gap tandem duplications relabelled ({len(seqs)} unresolved with N tested)", file=sys.stderr)


if __name__ == "__main__":
    main()
