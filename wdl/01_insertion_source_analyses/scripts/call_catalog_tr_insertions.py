#!/usr/bin/env python3
"""Relabel unresolved (and, with --groups, diverged-copy) insertions at catalog tandem repeats (TRExplorer, Vamos, GIAB
together) by base coverage.

Per tested insertion (final_group in --groups; N runs ignored in the fractions):
1. TR envelope: catalog intervals from any --tr-bed touching POS +/- --site-pad, extended once by the intervals
   overlapping their union. No interval -> left unresolved.
2. Per base, the first class that applies: tr (covered by a --k-tr k-mer, either strand, of the reference envelope
   +/- --tr-pad), unique (a --k-flank k-mer of the reference within --flank bp outside the envelope), tr_nonref (a
   --k-tr k-mer recurring in the insertion within --recur bp: repeat units not in the reference), other.
3. First match wins:
     N fraction >= --max-n-frac                -> left unresolved (poly-N is called elsewhere)
     longest unique run >= --min-unique-bp     -> duplication / tandem duplication of unique sequence + TR
     frac_tr_total >= --expansion              -> STR / VNTR / STR or VNTR
     --like <= frac_tr_total < --expansion     -> STR / VNTR / STR-like or VNTR-like
     otherwise                                 -> left as it is
   frac_tr_total = (tr + tr_nonref) / non-N bases. VNTR when the insertion's own period (most common distance between
   recurring 8-mers, <= 500) or the longest catalog motif at the site is > --str-max, else STR.
The detail gives the catalogs, envelope and base fractions. Other rows are copied unchanged.
"""
import argparse
import bisect
import collections
import csv
import gzip
import sys

import pysam


def rc(s):
    return s[::-1].translate(str.maketrans("ACGTN", "TGCAN"))


def opener(p, mode="rt"):
    return gzip.open(p, mode) if p.endswith(".gz") else open(p, mode)


def period(seq, k=8, maxp=500):
    last, dist = {}, collections.Counter()
    for i in range(len(seq) - k + 1):
        w = seq[i:i + k]
        if "N" in w:
            continue
        if w in last and i - last[w] <= maxp:
            dist[i - last[w]] += 1
        last[w] = i
    return dist.most_common(1)[0][0] if dist else 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--table", required=True, help="final annotation table (ID, len, final_group, final_class, final_detail ...)")
    ap.add_argument("--sequences", required=True, help="FASTA of inserted sequences (headers = IDs chr-pos-INS-len)")
    ap.add_argument("--ref-fa", required=True, help="hg38 FASTA with .fai")
    ap.add_argument("--tr-bed", action="append", required=True, help="label=BED[.gz] of a TR catalog (repeatable)")
    ap.add_argument("--groups", default="unresolved", help="final_group values tested, comma-separated [unresolved]")
    ap.add_argument("--site-pad", type=int, default=10, help="bases around POS that must touch a catalog interval [10]")
    ap.add_argument("--tr-pad", type=int, default=20, help="bases added to each side of the envelope [20]")
    ap.add_argument("--flank", type=int, default=20000, help="local reference outside the envelope for unique sequence [20000]")
    ap.add_argument("--k-tr", type=int, default=11, help="k for the TR classes [11]")
    ap.add_argument("--k-flank", type=int, default=21, help="k for unique flank sequence [21]")
    ap.add_argument("--recur", type=int, default=200, help="distance for recurring k-mers [200]")
    ap.add_argument("--min-unique-bp", type=int, default=200, help="unique run for unique sequence + TR [200]")
    ap.add_argument("--expansion", type=float, default=0.9, help="frac_tr_total for an expansion [0.9]")
    ap.add_argument("--like", type=float, default=0.5, help="frac_tr_total for STR-like / VNTR-like [0.5]")
    ap.add_argument("--max-n-frac", type=float, default=0.5, help="N fraction left to the poly-N call [0.5]")
    ap.add_argument("--str-max", type=int, default=6, help="longest period counted as STR [6]")
    ap.add_argument("--out", required=True, help="output table (same columns)")
    ap.add_argument("--calls", required=True, help="TSV of every tested insertion with its fractions and category")
    a = ap.parse_args()

    with opener(a.table) as f:
        rd = csv.DictReader(f, delimiter="\t")
        cols = rd.fieldnames
        rows = list(rd)
    groups = set(a.groups.split(","))
    cand = {r["ID"]: r for r in rows if r["final_group"] in groups}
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
    chroms = {k.split("-")[0] for k in seqs}

    iv = collections.defaultdict(list)
    for x in a.tr_bed:
        lab, path = x.split("=", 1)
        with opener(path) as f:
            for line in f:
                c = line.rstrip("\n").split("\t")
                if c[0] not in chroms:
                    continue
                info = dict(y.split("=", 1) for y in c[3].split(";") if "=" in y) if len(c) > 3 else {}
                motifs = [m for m in info.get("MOTIFS", "").split(",") if m]
                iv[c[0]].append((int(c[1]), int(c[2]), lab, max((len(m) for m in motifs), default=0)))
    for c in iv:
        iv[c].sort()
    starts = {c: [x[0] for x in iv[c]] for c in iv}
    maxlen = {c: max(x[1] - x[0] for x in iv[c]) for c in iv}
    ref = pysam.FastaFile(a.ref_fa)

    def touching(c, s, e):
        lst = iv.get(c, [])
        i = bisect.bisect_right(starts.get(c, []), e)
        j = bisect.bisect_left(starts.get(c, []), s - maxlen.get(c, 0))
        return [x for x in lst[j:i] if x[1] >= s]

    cats = ["tr", "tr_nonref", "unique", "other"]
    calls = []
    for vid in sorted(seqs):
        s = seqs[vid]
        chrom, pos = vid.split("-")[0], int(vid.split("-")[1])
        n, nN = len(s), s.count("N")
        hit = touching(chrom, pos - a.site_pad, pos + a.site_pad)
        if nN / max(1, n) >= a.max_n_frac or not hit:
            continue
        es, ee = min(x[0] for x in hit), max(x[1] for x in hit)
        hit2 = touching(chrom, es, ee)
        es, ee = min(es, min(x[0] for x in hit2)), max(ee, max(x[1] for x in hit2))
        labs = sorted({x[2] for x in hit2})
        motif_len = max(x[3] for x in hit2)
        clen = ref.get_reference_length(chrom)
        tseq = ref.fetch(chrom, max(0, es - a.tr_pad), min(clen, ee + a.tr_pad)).upper()
        tk = {tseq[i:i + a.k_tr] for i in range(len(tseq) - a.k_tr + 1)}
        tk |= {rc(w) for w in tk}
        fk = set()
        for fl in (ref.fetch(chrom, max(0, es - a.tr_pad - a.flank), max(0, es - a.tr_pad)).upper(),
                   ref.fetch(chrom, min(clen, ee + a.tr_pad), min(clen, ee + a.tr_pad + a.flank)).upper()):
            fk |= {fl[i:i + a.k_flank] for i in range(len(fl) - a.k_flank + 1)}
        fk |= {rc(w) for w in fk}
        trc, unc, rec = bytearray(n), bytearray(n), bytearray(n)
        last = {}
        for i in range(n - a.k_tr + 1):
            w = s[i:i + a.k_tr]
            if "N" in w:
                continue
            if w in tk:
                trc[i:i + a.k_tr] = b"\1" * a.k_tr
            if w in last and i - last[w] <= a.recur:
                rec[i:i + a.k_tr] = b"\1" * a.k_tr
                rec[last[w]:last[w] + a.k_tr] = b"\1" * a.k_tr
            last[w] = i
        for i in range(n - a.k_flank + 1):
            if s[i:i + a.k_flank] in fk:
                unc[i:i + a.k_flank] = b"\1" * a.k_flank
        cls = []
        for i in range(n):
            if s[i] == "N":
                cls.append("N")
            elif trc[i]:
                cls.append("tr")
            elif unc[i]:
                cls.append("unique")
            elif rec[i]:
                cls.append("tr_nonref")
            else:
                cls.append("other")
        best = run = 0
        for c in cls:
            run = run + 1 if c == "unique" else 0
            best = max(best, run)
        m = max(1, n - nN)
        fr = {c: cls.count(c) / m for c in cats}
        tot = fr["tr"] + fr["tr_nonref"]
        p = period(s)
        kind = "VNTR" if max(p, motif_len) > a.str_max else "STR"
        if best >= a.min_unique_bp:
            group, klass = "duplication", "tandem duplication of unique sequence + TR"
        elif tot >= a.expansion:
            group, klass = "STR / VNTR", kind
        elif tot >= a.like:
            group, klass = "STR / VNTR", f"{kind}-like"
        else:
            group, klass = None, None
        env = f"{chrom}:{es + 1}-{ee}"
        calls.append([vid, n, cand[vid]["final_group"], ",".join(labs), env] + [f"{fr[c]:.3f}" for c in cats]
                     + [f"{tot:.3f}", best, p, motif_len, group or "unchanged", klass or "unchanged"])
        if group is None:
            continue
        detail = (f"catalog TR {env} ({','.join(labs)}); TR bases {tot:.0%} (reference units {fr['tr']:.0%}, "
                  f"non-reference units {fr['tr_nonref']:.0%}), local unique {fr['unique']:.0%} (longest run {best} bp), "
                  f"period {p}, catalog motif {motif_len}")
        r = cand[vid]
        r["final_group"], r["final_class"] = group, klass
        r["final_detail"] = detail + (" | " + r["final_detail"] if r["final_detail"] else "")

    with opener(a.out, "wt") as o:
        w = csv.DictWriter(o, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    with open(a.calls, "w") as o:
        o.write("\t".join(["ID", "len", "prior_group", "catalogs", "envelope"] + [f"frac_{c}" for c in cats]
                          + ["frac_tr_total", "longest_unique_bp", "period", "catalog_motif_len", "final_group",
                             "final_class"]) + "\n")
        for c in calls:
            o.write("\t".join(map(str, c)) + "\n")
    k = sum(1 for c in calls if c[-2] != "unchanged")
    print(f"{k} of {len(seqs)} tested insertions relabelled at catalog TRs ({len(calls)} at a catalog TR)", file=sys.stderr)


if __name__ == "__main__":
    main()
