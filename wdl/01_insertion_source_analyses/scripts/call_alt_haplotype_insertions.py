#!/usr/bin/env python3
"""Relabel unresolved insertions whose sequence is an hg38 alternate haplotype (alt contig) placed over the site.

The primary-assembly alignments cannot place sequence that exists only on another haplotype (e.g. HLA-DRB segments of
the MHC alt haplotypes). Per unresolved insertion, its minimap2 alignments to the hg38 alt contigs are grouped per alt
contig and strand around the best-scoring alignment (other alignments whose contig interval lies within the insertion
length + 10 kb of it). A group qualifies when the alt contig is placed over the insertion site (alt locations table,
+/- --site-pad bp), it covers >= --min-cov of the non-N bases of the insertion, its weighted identity is >= --min-ident,
and its alt interval is 0.8 x the non-N length to 1.25 x the insertion length (a repeat aligning several times onto one
short stretch does not count). Sequence already present at the site on the primary assembly is not alt-haplotype
sequence: when the primary-assembly alignments (--primary-paf) within the insertion length + 10 kb of the site cover
>= --min-cov of the non-N bases at an identity no more than --max-identity-drop below the alt group's (tandem
duplications, TR expansions of the local repeat), the call is left as it is. The best qualifying group (coverage, then
identity) relabels the call: final_group "present in hg38 alt", final_class "hg38 alt haplotype", detail with the alt
contig interval, strand, coverage, identity and placement.
Other rows are copied unchanged.
"""
import argparse
import collections
import csv
import gzip
import re
import sys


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


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--table", required=True, help="final annotation table (ID, len, final_group, final_class, final_detail ...)")
    ap.add_argument("--paf", required=True, help="minimap2 PAF (-c) of the inserted sequences against the hg38 alt contigs")
    ap.add_argument("--primary-paf", required=True, help="minimap2 PAF (-c) of the insertions against the primary assembly")
    ap.add_argument("--max-identity-drop", type=float, default=0.01,
                    help="primary alignments this close in identity to the alt match explain the insertion [0.01]")
    ap.add_argument("--sequences", required=True, help="FASTA of inserted sequences (headers = IDs, same as the PAF queries)")
    ap.add_argument("--alt-locations", required=True, help="TSV with columns chrom, start, end, alt (alt contig placement)")
    ap.add_argument("--min-cov", type=float, default=0.9, help="share of non-N bases covered [0.9]")
    ap.add_argument("--min-ident", type=float, default=0.97, help="weighted alignment identity [0.97]")
    ap.add_argument("--site-pad", type=int, default=50000, help="placement must reach within this of the site [50000]")
    ap.add_argument("--out", required=True, help="output table (same columns)")
    ap.add_argument("--calls", help="optional TSV of the relabelled calls")
    a = ap.parse_args()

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
    seqs = {k: "".join(v) for k, v in seqs.items()}
    place = collections.defaultdict(list)
    with opener(a.alt_locations) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            place[r["alt"]].append((r["chrom"], int(r["start"]), int(r["end"])))
    hits = collections.defaultdict(list)
    with opener(a.paf) as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if p[0] in seqs and int(p[10]):
                hits[p[0]].append((int(p[1]), int(p[2]), int(p[3]), p[4], p[5], int(p[7]), int(p[8]), int(p[9]),
                                   int(p[10]), int(p[11])))

    prim = collections.defaultdict(list)
    with opener(a.primary_paf) as f:
        for line in f:
            p = line.split("\t")
            if p[0] in hits and int(p[10]):
                prim[p[0]].append((int(p[2]), int(p[3]), p[5], int(p[7]), int(p[8]), int(p[9]) / int(p[10]), int(p[1])))

    calls = []
    for vid, hh in hits.items():
        chrom, pos = vid.split("-")[0], int(vid.split("-")[1])
        s = seqs[vid]
        qlen = hh[0][0]
        off = qlen - len(s)  # 1 when the PAF query is the full ALT (anchor base first)
        n_runs = [(m.start() + off, m.end() + off) for m in re.finditer("N+", s)]
        nonn = len(s) - sum(e - b for b, e in n_runs)
        if nonn <= 0:
            continue
        best = None
        for ctg in {h[4] for h in hh}:
            locs = [x for x in place.get(ctg, []) if x[0] == chrom and x[1] - a.site_pad <= pos <= x[2] + a.site_pad]
            if not locs:
                continue
            for st in ("+", "-"):
                g = [h for h in hh if h[4] == ctg and h[3] == st]
                if not g:
                    continue
                top = max(g, key=lambda h: h[7])
                g = [h for h in g if h[5] < top[6] + qlen + 10000 and h[6] > top[5] - qlen - 10000]
                q = union([(h[1], h[2]) for h in g])
                in_n = sum(max(0, min(e, ne) - max(b, nb)) for b, e in q for nb, ne in n_runs)
                cov = (sum(e - b for b, e in q) - in_n) / nonn
                ident = sum(h[7] for h in g) / sum(h[8] for h in g)
                span = max(h[6] for h in g) - min(h[5] for h in g)
                if not 0.8 * nonn <= span <= 1.25 * len(s):
                    continue
                if cov >= a.min_cov and ident >= a.min_ident and (best is None or (cov, ident) > best[:2]):
                    best = (cov, ident, ctg, st, min(h[5] for h in g), max(h[6] for h in g), max(h[9] for h in g), locs[0])
        if best is None:
            continue
        loc = [h for h in prim[vid] if h[2] == chrom and h[3] < pos + len(s) + 10000 and h[4] > pos - len(s) - 10000
               and h[5] >= best[1] - a.max_identity_drop]
        if loc:
            poff = loc[0][6] - len(s)  # 1 when the primary PAF query is the full ALT (anchor base first)
            q = union([(h[0] - poff, h[1] - poff) for h in loc])
            in_n = sum(max(0, min(e, ne) - max(b, nb)) for b, e in q for nb, ne in n_runs)
            if (sum(e - b for b, e in q) - in_n) / nonn >= a.min_cov:
                continue
        cov, ident, ctg, st, ts, te, mq, (pc, ps, pe) = best
        detail = (f"alt contig {ctg}:{ts + 1}-{te} ({st}), placed at {pc}:{ps + 1}-{pe}; {cov:.0%} of the {nonn} "
                  f"non-N bases at {100 * ident:.1f}% identity, mapq {mq}")
        r = cand[vid]
        r["final_group"], r["final_class"] = "present in hg38 alt", "hg38 alt haplotype"
        r["final_detail"] = detail + (" | " + r["final_detail"] if r["final_detail"] else "")
        calls.append((vid, len(s), ctg, f"{ts + 1}-{te}", st, f"{pc}:{ps + 1}-{pe}", f"{cov:.3f}", f"{ident:.4f}", mq))

    with opener(a.out, "wt") as o:
        w = csv.DictWriter(o, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    if a.calls:
        with open(a.calls, "w") as o:
            o.write("ID\tlen\talt_contig\talt_interval\tstrand\tplacement\tnonN_cov\tidentity\tmapq\n")
            for c in sorted(calls):
                o.write("\t".join(map(str, c)) + "\n")
    print(f"{len(calls)} unresolved insertions relabelled as hg38 alt haplotype ({len(seqs)} unresolved tested)", file=sys.stderr)


if __name__ == "__main__":
    main()
