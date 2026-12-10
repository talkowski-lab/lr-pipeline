#!/usr/bin/env python3
"""Resolve unresolved insertions as a chain of aligned pieces (last step of stage4).

Every insertion still unresolved is split into pieces: runs of N (assembly gaps, unknown length) are spacers, and the
non-N sequence is covered by its hg38 alignments (minimap2 PAF with secondary hits; identity = 1 - gap-compressed
divergence (de), so one long indel does not count as thousands of mismatches; >= --min-ident).

Chain: the set of alignments, non-overlapping on the insertion (up to --overlap bp shared, trimmed), that covers the
most non-N bases. A copy near the site (site chromosome, within --local bp) is preferred over an equal copy elsewhere,
and among local copies the nearest; the stretches the chain leaves uncovered are reported as N gaps or unaligned
sequence. An insertion is called only when the chain covers >= --min-cov of its non-N bases; there is no limit on
the number of pieces or sources.

Classes (first match wins):
  tandem duplication        every piece is a + strand copy near the site, and the pieces read a unit that contains
                            the site: from POS+1 rightwards, wrapping from the unit end back to its start as often as
                            needed, ending at POS. A piece next to an N run or an unaligned stretch may start or stop
                            anywhere (the hidden part is not known); next to another piece it must continue (or wrap)
                            within --tol bp, and the first / last piece, projected to the insertion's start / end,
                            must start at POS+1 / end at POS within --tol unless the insertion starts / ends with an
                            N run or unaligned sequence. Unit = span of the
                            pieces; "insertion point inside the unit" when the unit extends on both sides of POS.
  interspersed duplication  every piece is from one source locus (one chromosome and strand, span <= the insertion
                            length x --span-ratio), and it is not a tandem duplication
  complex duplication       anything else (pieces from several places, inverted local pieces, out-of-order local
                            pieces); the detail lists the chain in insertion order and, when the local + strand pieces
                            alone read a tandem unit, that unit
Repeat-only evidence is not used: with --mei-stage, an insertion whose dominant mobile-element family (Alu, L1, SVA,
HERVK) covers >= --max-mei-frac of it is called only as a tandem duplication (copies of a mobile element elsewhere in
hg38 are not a source), and an interspersed / complex chain whose pieces all have mapq 0 is not called (a local
tandem copy is kept whatever its mapq).
Relabelled calls get final_group "duplication"; other rows are copied unchanged.
"""
import argparse
import csv
import gzip
import re
import sys
from collections import defaultdict


def opener(path, mode="rt"):
    return gzip.open(path, mode) if path.endswith(".gz") else open(path, mode)


def subtract(iv, cuts):
    """Parts of interval iv = (b, e) not covered by the sorted cut intervals."""
    out, b = [], iv[0]
    for cb, ce in cuts:
        if ce <= b or cb >= iv[1]:
            continue
        if cb > b:
            out.append((b, cb))
        b = max(b, ce)
    if b < iv[1]:
        out.append((b, iv[1]))
    return out


def nonn_len(b, e, n_runs):
    return (e - b) - sum(max(0, min(e, ne) - max(b, nb)) for nb, ne in n_runs)


def best_chain(hits, weight, overlap):
    """Weighted interval scheduling on query intervals (hits sorted by end), consecutive hits sharing <= overlap bp."""
    hs = sorted(hits, key=lambda h: (h["q1"], h["q0"]))
    best = []
    for i, h in enumerate(hs):
        w, prev = weight(h), -1
        for j in range(i - 1, -1, -1):
            if hs[j]["q1"] <= h["q0"] + overlap and hs[j]["q0"] < h["q0"]:
                if prev < 0 or best[j][0] > best[prev][0]:
                    prev = j
        tot = w + (best[prev][0] if prev >= 0 else 0)
        best.append((tot, prev))
    if not hs:
        return []
    i = max(range(len(hs)), key=lambda k: best[k][0])
    chain = []
    while i >= 0:
        chain.append(dict(hs[i]))
        i = best[i][1]
    chain.reverse()
    for a, b in zip(chain, chain[1:]):  # trim shared bases from the later piece
        if b["q0"] < a["q1"]:
            cut = a["q1"] - b["q0"]
            b["q0"] += cut
            if b["strand"] == "+":
                b["t0"] += cut
            else:
                b["t1"] -= cut
    return chain


def tandem_unit(pieces, pos, tol, open_start, open_end, qlen):
    """pieces: chain items in insertion order, each with q0, q1, t0, t1 (0-based half-open) and flags gap_before /
    gap_after (an N run or unaligned stretch next to it). The first / last piece is projected to the insertion's
    start / end (t0 - q0, t1 + bases after q1) before it is compared with the site. Returns (start, end, wraps) or None."""
    if not pieces or any(p["strand"] != "+" for p in pieces):
        return None
    us, ue = min(p["t0"] for p in pieces), max(p["t1"] for p in pieces)
    if not (us - tol <= pos <= ue + tol):
        return None
    first, last = pieces[0], pieces[-1]
    p5, p3 = first["t0"] - first["q0"], last["t1"] + (qlen - last["q1"])
    if not open_start and abs(p5 - pos) > tol:
        return None
    if not open_end and abs(p3 - pos) > tol:
        return None
    wraps = 0
    for a, b in zip(pieces, pieces[1:]):
        hidden = a["gap_after"]
        if b["t0"] >= a["t1"] - tol:  # continues rightwards
            if not hidden and b["t0"] - a["t1"] > tol:
                return None
        else:  # wraps from the unit end to the unit start
            if not hidden and (ue - a["t1"] > tol or b["t0"] - us > tol):
                return None
            wraps += 1
    # without a wrap, the copy must sit on one side of the site, touching it
    if wraps == 0 and not (abs(p5 - pos) <= tol or abs(p3 - pos) <= tol):
        return None
    return us, ue, wraps


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--table", required=True, help="final annotation table (ID, len, final_group, final_class, final_detail)")
    ap.add_argument("--paf", required=True, help="hg38 minimap2 PAF of the insertions (query = ID, with secondary hits)")
    ap.add_argument("--sequences", required=True, help="FASTA of inserted sequences (headers = IDs)")
    ap.add_argument("--min-ident", type=float, default=0.9, help="alignment identity, 1 - de [0.9]")
    ap.add_argument("--min-cov", type=float, default=0.8, help="share of non-N bases the chain must cover [0.8]")
    ap.add_argument("--min-piece", type=int, default=50, help="shortest aligned piece or unaligned stretch reported [50]")
    ap.add_argument("--local", type=int, default=1000000, help="max distance of a local copy from the site [1000000]")
    ap.add_argument("--tol", type=int, default=50, help="bp tolerance at piece junctions and at the site [50]")
    ap.add_argument("--overlap", type=int, default=100, help="bp two chained pieces may share on the insertion [100]")
    ap.add_argument("--span-ratio", type=float, default=1.25,
                    help="max source span / insertion length for an interspersed duplication [1.25]")
    ap.add_argument("--mei-stage", help="annotate_mei_structure.py output (te_family, te_frac); enables the MEI filter")
    ap.add_argument("--max-mei-frac", type=float, default=0.5,
                    help="MEI share of the insertion at or above which only tandem duplications are called [0.5]")
    ap.add_argument("--out", required=True, help="output table (same columns)")
    ap.add_argument("--calls", help="optional TSV of the relabelled calls")
    a = ap.parse_args()

    with opener(a.table) as f:
        rd = csv.DictReader(f, delimiter="\t")
        cols = rd.fieldnames
        rows = list(rd)
    cand = {r["ID"]: r for r in rows if r["final_group"] == "unresolved"}
    mei_rich = set()
    if a.mei_stage:
        with opener(a.mei_stage) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                if r["ID"] in cand and r["te_family"] in ("Alu", "L1", "SVA", "HERVK") and \
                        float(r["te_frac"] or 0) >= a.max_mei_frac:
                    mei_rich.add(r["ID"])
    n_skip = defaultdict(int)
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
    hits = defaultdict(list)
    with opener(a.paf) as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if p[0] not in seqs or not int(p[10]):
                continue
            de = next((float(x[5:]) for x in p[12:] if x.startswith("de:f:")), None)
            ident = 1 - de if de is not None else int(p[9]) / int(p[10])
            if ident >= a.min_ident:
                hits[p[0]].append(dict(qlen=int(p[1]), q0=int(p[2]), q1=int(p[3]), strand=p[4], chrom=p[5],
                                       t0=int(p[7]), t1=int(p[8]), ident=ident, mapq=int(p[11])))

    calls = []
    for vid, s in seqs.items():
        hh = hits.get(vid, [])
        if not hh:
            continue
        chrom, pos = vid.split("-")[0], int(vid.split("-")[1])
        off = hh[0]["qlen"] - len(s)  # 1 when the PAF query is the full ALT (anchor base first)
        n_runs = [(m.start(), m.end()) for m in re.finditer("N+", s)]
        n_n = sum(e - b for b, e in n_runs)
        nonn = len(s) - n_n
        if nonn <= 0:
            continue
        for h in hh:
            h["q0"], h["q1"] = max(0, h["q0"] - off), min(len(s), h["q1"] - off)
            h["local"] = h["chrom"] == chrom and h["t0"] < pos + a.local and h["t1"] > pos - a.local
            h["dist"] = max(0, h["t0"] - pos, pos - h["t1"]) if h["local"] else a.local

        def weight(h):
            bp = nonn_len(h["q0"], h["q1"], n_runs)
            bonus = 1.05 - 0.04 * h["dist"] / a.local if h["local"] else (1.0 if h["mapq"] > 0 else 0.99)
            return bp * bonus + h["ident"]

        chain = [h for h in best_chain([h for h in hh if h["q1"] - h["q0"] >= a.min_piece], weight, a.overlap)
                 if h["q1"] - h["q0"] >= a.min_piece]
        if not chain:
            continue
        cov = sum(nonn_len(h["q0"], h["q1"], n_runs) for h in chain) / nonn
        if cov < a.min_cov:
            continue
        # uncovered stretches: N runs and unaligned sequence, in insertion order
        holes = subtract((0, len(s)), [(h["q0"], h["q1"]) for h in chain])
        items = [("piece", h["q0"], h["q1"], h) for h in chain]
        for b, e in holes:
            for nb, ne in n_runs:
                if ne > b and nb < e:
                    items.append(("N", max(b, nb), min(e, ne), None))
            for ub, ue in subtract((b, e), n_runs):
                if ue - ub >= a.min_piece:
                    items.append(("unaligned", ub, ue, None))
        items.sort(key=lambda x: x[1])
        for i, it in enumerate(items):
            if it[0] == "piece":
                it[3]["gap_before"] = i > 0 and items[i - 1][0] != "piece"
                it[3]["gap_after"] = i < len(items) - 1 and items[i + 1][0] != "piece"
        open_start, open_end = items[0][0] != "piece", items[-1][0] != "piece"
        n_unal = sum(e - b for k, b, e, _ in items if k == "unaligned")

        def fmt(it):
            k, b, e, h = it
            if k == "N":
                return f"{e - b} N"
            if k == "unaligned":
                return f"{e - b} bp unaligned"
            return f"{h['chrom']}:{h['t0'] + 1}-{h['t1']}({h['strand']})"
        layout = " | ".join(fmt(it) for it in items)
        summary = (f"{len(chain)} piece(s) covering {cov:.0%} of the {nonn} non-N bases"
                   + (f", {n_n} N in {len(n_runs)} run(s)" if n_n else "")
                   + (f", {n_unal} bp unaligned" if n_unal else ""))
        ident = sum(h["ident"] * (h["q1"] - h["q0"]) for h in chain) / sum(h["q1"] - h["q0"] for h in chain)
        mq = max(h["mapq"] for h in chain)

        local = [h for h in chain if h["local"]]
        tu = tandem_unit(chain, pos, a.tol, open_start, open_end, len(s)) if len(local) == len(chain) else None
        if not tu and vid in mei_rich:
            n_skip["mobile-element sequence"] += 1
            continue
        if not tu and mq == 0:
            n_skip["all pieces mapq 0"] += 1
            continue
        if tu:
            us, ue, wraps = tu
            unit = ue - us
            where = ("insertion point inside the unit" if us + a.tol < pos < ue - a.tol
                     else "insertion point at the unit's edge")
            cls, seg = "tandem duplication", f"{chrom}:{us + 1}-{ue}"
            detail = (f"unit {seg} (+, {unit} bp, identity {ident:.3f}), {where}, about {len(s) / unit:.2f} copies "
                      f"inserted; {summary}; chain: {layout}")
        else:
            srcs = {(h["chrom"], h["strand"]) for h in chain}
            ts, te = min(h["t0"] for h in chain), max(h["t1"] for h in chain)
            if len(srcs) == 1 and te - ts <= a.span_ratio * len(s):
                c2, st = next(iter(srcs))
                dist = (f"same chromosome {max(0, ts - pos, pos - te)} bp away" if c2 == chrom else "other chromosome")
                cls, seg = "interspersed duplication", f"{c2}:{ts + 1}-{te}"
                detail = (f"source {seg} ({st}), {dist}, identity {ident:.3f}, mapq {mq}; {summary}; chain: {layout}")
            else:
                cls = "complex duplication"
                seg = ",".join(f"{h['chrom']}:{h['t0'] + 1}-{h['t1']}" for h in chain)
                lp = [h for h in chain if h["local"] and h["strand"] == "+"]
                part = ""
                if lp and len(lp) < len(chain):
                    for h in lp:
                        h["gap_after"] = True
                    t2 = tandem_unit(lp, pos, a.tol, True, True, len(s))
                    if t2:
                        part = f"local + strand pieces read a tandem unit {chrom}:{t2[0] + 1}-{t2[1]}; "
                n_src = len({(h["chrom"], h["strand"], h["local"]) for h in chain})
                detail = (f"{len(chain)} pieces from {n_src} source(s), identity {ident:.3f}; {part}{summary}; "
                          f"chain: {layout}")
        calls.append((vid, len(s), n_n, n_unal, cls, seg, f"{cov:.3f}", f"{ident:.3f}", mq, layout))
        r = cand[vid]
        r["final_group"], r["final_class"] = "duplication", cls
        r["final_detail"] = detail + (" | " + r["final_detail"] if r["final_detail"] else "")

    with opener(a.out, "wt") as o:
        w = csv.DictWriter(o, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    if a.calls:
        with open(a.calls, "w") as o:
            o.write("ID\tlen\tn_N\tunaligned_bp\tclass\tsegment\tnonN_cov\tidentity\tmapq\tchain\n")
            for c in calls:
                o.write("\t".join(map(str, c)) + "\n")
    n = defaultdict(int)
    for c in calls:
        n[c[4]] += 1
    print(f"{len(calls)} of {len(seqs)} unresolved insertions resolved as piece chains: "
          + ", ".join(f"{k} {v}" for k, v in sorted(n.items()))
          + "; not called: " + ", ".join(f"{k} {v}" for k, v in sorted(n_skip.items())), file=sys.stderr)


if __name__ == "__main__":
    main()
