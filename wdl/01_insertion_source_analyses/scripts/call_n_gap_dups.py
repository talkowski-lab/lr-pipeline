#!/usr/bin/env python3
"""Relabel unresolved insertions that are duplications split by an assembly gap (a run of N).

Coverage is judged on the non-N bases only (hg38 alignments with identity >= --min-ident). Per unresolved insertion
containing N:
  1. tandem duplication: each piece of the insertion (alignments grouped by query interval) is placed on one of
     its --max-copies copies nearest the site (site chromosome, within --local bp); a combination qualifies when the
     copies cover >= --min-cov of the non-N bases, form one segment that touches or spans the site (+/- 1 kb) whose
     unaligned part is no longer than the N run(s) + 10% of the segment (the part of the copy hidden in the gap), and
     non-N length / segment length is within --ratio; the best combination is the one with the highest coverage,
     then the fewest unaligned bp, then the highest identity; "insertion point inside the unit" when the piece right
     of the site comes first in the insertion;
  2. otherwise interspersed duplication: one source locus (alignments on one chromosome whose targets merge within
     --ratio x the non-N length) covers >= --min-cov of the non-N bases; ties broken by alignment identity.
Relabelled calls get final_group "duplication"; other rows are copied unchanged.
"""
import argparse
import csv
import gzip
import itertools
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


def nonn_cov(hits, n_runs, nonn):
    q = union([(h[1], h[2]) for h in hits])
    cov_n = sum(max(0, min(e, ne) - max(b, nb)) for b, e in q for nb, ne in n_runs)
    return (ulen(q) - cov_n) / nonn if nonn else 0


def loci(hits, max_span):
    """Group alignments into source loci: same chromosome and strand, target span <= max_span."""
    out = []
    for h in sorted(hits, key=lambda h: (h[4], h[3], h[5])):
        for g in out:
            span = max(h[6], max(x[6] for x in g)) - min(h[5], min(x[5] for x in g))
            if g[0][4] == h[4] and g[0][3] == h[3] and span <= max_span:
                g.append(h)
                break
        else:
            out.append([h])
    return out


def query_pieces(hits):
    """Group alignments by the piece of the insertion they cover (query intervals overlapping >= 50% of the shorter)."""
    out = []
    for h in sorted(hits, key=lambda h: h[1]):
        for g in out:
            r = g[0]
            ov = min(h[2], r[2]) - max(h[1], r[1])
            if ov >= 0.5 * min(h[2] - h[1], r[2] - r[1]):
                g.append(h)
                break
        else:
            out.append([h])
    return out


def wident(hits):
    return sum(h[7] * (h[2] - h[1]) for h in hits) / sum(h[2] - h[1] for h in hits)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--table", required=True, help="final annotation table (ID, len, final_group, ...)")
    ap.add_argument("--paf", required=True, help="hg38 minimap2 PAF of the insertions (query = ID)")
    ap.add_argument("--sequences", required=True, help="FASTA of inserted sequences (headers = IDs)")
    ap.add_argument("--min-ident", type=float, default=0.9, help="alignment identity [0.9]")
    ap.add_argument("--min-cov", type=float, default=0.9, help="share of non-N bases covered [0.9]")
    ap.add_argument("--local", type=int, default=1000000, help="max distance of a tandem copy from the site [1000000]")
    ap.add_argument("--max-copies", type=int, default=10,
                    help="copies per piece tried in the tandem test, nearest the site first [10]")
    ap.add_argument("--ratio", default="0.8,1.25", help="allowed non-N length / copied segment length [0.8,1.25]")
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
                hits[p[0]].append((int(p[1]), int(p[2]), int(p[3]), p[4], p[5], int(p[7]), int(p[8]),
                                   int(p[9]) / int(p[10]), int(p[11])))

    calls = []
    for vid, s in seqs.items():
        hh = hits.get(vid, [])
        if not hh:
            continue
        chrom, pos = vid.split("-")[0], int(vid.split("-")[1])
        off = hh[0][0] - len(s)  # 1 when the PAF query is the full ALT (anchor base first)
        n_runs = [(m.start() + off, m.end() + off) for m in re.finditer("N+", s)]
        n_n = sum(e - b for b, e in n_runs)
        nonn = len(s) - n_n
        gap = f"assembly gap: {n_n} N in {len(n_runs)} run(s)"
        call = None
        near = [h for h in hh if h[4] == chrom and h[5] < pos + a.local and h[6] > pos - a.local]
        best_t = None
        dist = lambda h: max(0, h[5] - pos, pos - h[6])  # noqa: E731
        cands = [sorted(g, key=dist)[:a.max_copies] for g in query_pieces(near)]
        for loc in itertools.islice(itertools.product(*cands), 20000):
            ts, te = min(h[5] for h in loc), max(h[6] for h in loc)
            unit = te - ts
            cov = nonn_cov(loc, n_runs, nonn)
            hidden = unit - ulen([(h[5], h[6]) for h in loc])
            if (cov >= a.min_cov and hidden <= n_n + 0.1 * unit and ts - 1000 <= pos <= te + 1000
                    and rlo <= nonn / unit <= rhi):
                key = (round(cov, 3), -hidden, wident(loc))
                if best_t is None or key > best_t[0]:
                    best_t = (key, loc, ts, te, unit, cov, hidden)
        if best_t:
            _, loc, ts, te, unit, cov, hidden = best_t
            strand = "+" if all(h[3] == "+" for h in loc) else "mixed"
            first = min(loc, key=lambda h: h[1])
            inside = ts + 1000 < pos < te - 1000 and first[5] >= pos - 50
            where = "insertion point inside the unit" if inside else "insertion point at the unit's edge"
            detail = (f"unit {chrom}:{ts + 1}-{te} ({strand}, {unit} bp, identity {wident(loc):.3f}), "
                      f"non-N insertion / unit {nonn / unit:.2f}, {where}; {gap}, "
                      f"{cov:.0%} of the {nonn} non-N bases aligned, {hidden} bp of the unit not aligned")
            call = ("tandem duplication", f"{chrom}:{ts + 1}-{te}", cov, wident(loc), max(h[8] for h in loc), detail)
        if call is None:
            best = None
            for g in loci(hh, int(nonn * rhi)):
                cov = nonn_cov(g, n_runs, nonn)
                ts, te = min(h[5] for h in g), max(h[6] for h in g)
                if cov >= a.min_cov and rlo <= nonn / (te - ts) <= rhi and (best is None or (cov, wident(g)) > best[:2]):
                    best = (cov, wident(g), g, ts, te)
            if best:
                cov, _, g, ts, te = best
                c2, st = g[0][4], g[0][3]
                dist = (f"same chromosome {max(0, ts - pos, pos - te)} bp away" if c2 == chrom else "other chromosome")
                mq = max(h[8] for h in g)
                detail = (f"source {c2}:{ts + 1}-{te} ({st}), {dist}, covers {cov:.0%} of the {nonn} non-N bases, "
                          f"identity {wident(g):.3f}, mapq {mq}; {gap}")
                call = ("interspersed duplication", f"{c2}:{ts + 1}-{te}", cov, wident(g), mq, detail)
        if call is None:
            continue
        cls, seg, cov, ident, mq, detail = call
        calls.append((vid, len(s), n_n, cls, seg, f"{cov:.3f}", f"{ident:.3f}", mq))
        r = cand[vid]
        r["final_group"], r["final_class"] = "duplication", cls
        r["final_detail"] = detail + (" | " + r["final_detail"] if r["final_detail"] else "")

    with opener(a.out, "wt") as o:
        w = csv.DictWriter(o, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    if a.calls:
        with open(a.calls, "w") as o:
            o.write("ID\tlen\tn_N\tclass\tsegment\tnonN_cov\tidentity\tmapq\n")
            for c in calls:
                o.write("\t".join(map(str, c)) + "\n")
    print(f"{len(calls)} N-gap duplications relabelled ({len(seqs)} unresolved with N tested)", file=sys.stderr)


if __name__ == "__main__":
    main()
