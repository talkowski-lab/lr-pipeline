#!/usr/bin/env python3
"""STR / VNTR stage of the insertion annotation (after MEIs).

1. MEIs (ins_call starting with "MEI " in the annotation table, i.e. the VCF SUB_FAMILY calls) are excluded.
   Inserted sequences that are >= --min-n-frac N (assembly gaps) are "poly-N" and are not tested further.
2. Insertions whose site (POS +/- --site-pad) touches an interval of any TR catalog (--tr-catalog, e.g. TRExplorer, plus
   every --catalog-bed, e.g. Vamos and GIAB) are compared with the local repeat. TR envelope = the touching intervals,
   extended once by the intervals overlapping their union. Per inserted base, the first class that applies: tr
   (covered by a --k k-mer, either strand, of the reference envelope +/- --tr-pad), unique (a --k-flank k-mer of the
   reference within --flank bp outside the envelope), tr_nonref (a --k k-mer recurring in the insertion within --recur
   bp: repeat units not in the reference), other; frac_tr_total = (tr + tr_nonref) / non-N bases. Also, over the
   intervals with motifs: tr_containment = share of the insertion's k-mers in the interval +/- --tr-pad (best interval)
   and motif coverage = share of inserted bases in tandem runs of its motifs (any rotation, either strand).
   STR / VNTR: VNTR when the longest motif of the best-matching interval is > --str-max; also when that motif is short
   but covers < --min-motif-partial of the insertion and the insertion's own period (most common distance between
   recurring 8-mers) is > --str-max (long-unit arrays catalogued with a short motif), or, with no motif interval, when
   that period is > --str-max. First match wins:
     longest unique run >= --min-unique-bp                            -> "in TR, with local unique sequence" (left to the
                                                                         duplication stages: a duplication of local
                                                                         unique sequence together with the TR)
     insertion > --max-tr-copy bp and not itself a tandem repeat of units <= --max-tr-copy bp (< --min-self of its
        12-mers recur within --max-tr-copy bp)
                                                                       -> "in TR, copy > <max-tr-copy> bp" (one copy of a
                                                                         > 1 kb unit is a duplication; duplication stages)
     frac_tr_total >= --expansion, tr_containment >= --min-contain or motif_cov >= --min-motif-cov
                                                                       -> "STR expansion" / "VNTR expansion"
     tr_containment >= --min-partial or motif_cov >= --min-motif-partial, and the insertion is itself a tandem repeat
        (self_repeat >= --min-self)                                    -> "<STR|VNTR> expansion (diverged units)"
     frac_tr_total >= --like                                           -> "STR-like" / "VNTR-like"
     tr_containment >= --min-partial or motif_cov >= --min-motif-partial -> "in TR, partly matching"
     below: tandem-repeat insertion -> "in TR, different tandem repeat"; otherwise -> "in TR, non-repeat sequence"
3. Insertions outside the catalog: if their best-scoring alignment (annotate_hit_repeats.R) lands >= --min-tr-frac in
   a catalog STR/VNTR, covers >= --min-perc of the insertion at identity >= --min-ident, the insertion is
     "STR/VNTR copy, local" when that alignment is within --local-bp of the site (an expansion just outside the
     catalogued interval), otherwise "interspersed STR/VNTR insertion".
   Remaining sequences that are themselves tandem repeats (>= --min-self of k-mers recur within 100 bp, or >= --min-copies copies
     of a period at which >= --min-period-ident of bases equal the base one period later, for sequences <= 5 kb) are
     "tandem-repeat sequence, uncatalogued", typed STR / VNTR by that period (else the most common distance between
     recurring 8-mers; STR <= --str-max bp). Two rules then rescue some of these:
     a catalog locus more than --site-pad and at most --near-max bp from POS whose motif the insertion carries
       (motif coverage >= --min-motif-cov, or the consensus unit of the insertion at its period matches a locus motif
       at >= --min-unit-ident, best rotation and strand) -> "<STR|VNTR> expansion (near catalog locus, <d> bp)"
     POS within --site-pad of a --extra-tr-bed interval (e.g. GIAB AllTandemRepeats; no motifs)
       -> "<STR|VNTR> expansion (GIAB TR region)"
STR = longest motif <= --str-max bp, else VNTR. Python standard library + pysam.
"""
import argparse
import bisect
import collections
import csv
import gzip

import pysam


def rc(s):
    return s[::-1].translate(str.maketrans("ACGTN", "TGCAN"))


def kmers(s, k):
    return [s[i:i + k] for i in range(len(s) - k + 1)]


def motif_cov(seq, motifs):
    """Fraction of bases in tandem runs of a locus motif (any rotation, either strand): exact copies that abut or
    overlap are merged into runs, and only runs >= max(3 copies, 10 bp) count, so short motifs (A, AT) do not
    score on scattered single matches."""
    cov = bytearray(len(seq))
    for m in motifs:
        if not m or len(m) > len(seq):
            continue
        forms = {m[i:] + m[:i] for i in range(len(m))}
        forms |= {rc(f) for f in forms}
        occ = []
        for f in forms:
            start = seq.find(f)
            while start != -1:
                occ.append((start, start + len(f)))
                start = seq.find(f, start + 1)
        occ.sort()
        runs = []
        for s0, e0 in occ:
            if runs and s0 <= runs[-1][1]:
                runs[-1][1] = max(runs[-1][1], e0)
            else:
                runs.append([s0, e0])
        for s0, e0 in runs:
            if e0 - s0 >= max(3 * len(m), 10):
                for j in range(s0, e0):
                    cov[j] = 1
    return sum(cov) / len(seq) if seq else 0.0


def consensus(seq, p):
    """Column-wise majority of the period-length pieces of seq."""
    pieces = [seq[i:i + p] for i in range(0, len(seq) - p + 1, p)]
    if not pieces:
        return ""
    return "".join(collections.Counter(x[j] for x in pieces).most_common(1)[0][0] for j in range(p))


def unit_identity(unit, motif):
    """Identity of unit to motif, best rotation and strand, the shorter repeated to the longer length when one length is
    a multiple of the other (else 0)."""
    if not unit or not motif:
        return 0.0
    a, b = len(unit), len(motif)
    if a % b == 0:
        ref = motif * (a // b)
    elif b % a == 0:
        unit, ref = unit * (b // a), motif
    else:
        return 0.0
    best = 0.0
    for u in (unit, rc(unit)):
        for r in range(len(ref)):
            v = u[r:] + u[:r]
            best = max(best, sum(x == y for x, y in zip(v, ref)) / len(ref))
    return best


def load_intervals(path, chroms):
    iv = collections.defaultdict(list)
    with gzip.open(path, "rt") if path.endswith(".gz") else open(path) as f:
        for line in f:
            if line.startswith(("#", "track", "browser")) or not line.strip():
                continue
            c = line.split("\t")
            if c[0] in chroms:
                iv[c[0]].append((int(c[1]), int(c[2])))
    for ch in iv:
        iv[ch].sort()
    return iv, {ch: [x[0] for x in iv[ch]] for ch in iv}


def self_repeat(seq, k=12, win=100):
    last, rep = {}, 0
    n = len(seq) - k + 1
    for i in range(max(0, n)):
        km = seq[i:i + k]
        if km in last and i - last[km] <= win:
            rep += 1
        last[km] = i
    return rep / n if n > 0 else 0.0


def dominant_period(seq, k=8, max_period=500):
    """Most common distance between consecutive occurrences of the same k-mer (<= max_period): the repeat unit length
    of a tandem-repeat sequence. 0 when nothing recurs."""
    last, dist = {}, collections.Counter()
    for i in range(len(seq) - k + 1):
        km = seq[i:i + k]
        if km in last and i - last[km] <= max_period:
            dist[i - last[km]] += 1
        last[km] = i
    return dist.most_common(1)[0][0] if dist else 0


def period_identity(seq, max_period=200, max_len=5000, min_ident=0.8):
    """Smallest period p (1..max_period, len >= 2p) at which >= min_ident of bases equal the base p positions later;
    if none, the period with the highest identity. Returns (period, identity); (0, 0) for sequences longer than max_len
    (the k-mer self-repeat test covers those)."""
    n = len(seq)
    if n > max_len or n < 4:
        return 0, 0.0
    best = (0, 0.0)
    for p in range(1, min(max_period, n // 2) + 1):
        ident = sum(1 for i in range(n - p) if seq[i] == seq[i + p]) / (n - p)
        if ident >= min_ident:
            return p, round(ident, 3)
        if ident > best[1]:
            best = (p, round(ident, 3))
    return best


def base_classes(seq, tk, fk, k_tr, k_flank, recur):
    """Per-base classes of seq: N, tr (k_tr-mer in tk), unique (k_flank-mer in fk), tr_nonref (k_tr-mer recurring within
    recur bp), other. Returns (fractions of non-N bases, longest unique run)."""
    n = len(seq)
    trc, unc, rec = bytearray(n), bytearray(n), bytearray(n)
    last = {}
    for i in range(n - k_tr + 1):
        w = seq[i:i + k_tr]
        if "N" in w:
            continue
        if w in tk:
            trc[i:i + k_tr] = b"\1" * k_tr
        if w in last and i - last[w] <= recur:
            rec[i:i + k_tr] = b"\1" * k_tr
            rec[last[w]:last[w] + k_tr] = b"\1" * k_tr
        last[w] = i
    for i in range(n - k_flank + 1):
        if seq[i:i + k_flank] in fk:
            unc[i:i + k_flank] = b"\1" * k_flank
    cnt = collections.Counter()
    best = run = 0
    for i in range(n):
        c = "N" if seq[i] == "N" else "tr" if trc[i] else "unique" if unc[i] else "tr_nonref" if rec[i] else "other"
        cnt[c] += 1
        run = run + 1 if c == "unique" else 0
        best = max(best, run)
    m = max(1, n - cnt["N"])
    return {c: cnt[c] / m for c in ("tr", "tr_nonref", "unique", "other")}, best


def near_motif_or_extra(row, seq, chrom, pos, a, lst, st, ext, ext_st):
    """Rescue an uncatalogued tandem repeat: same motif as a catalog locus <= near_max bp away, else a site in an extra TR
    interval (+/- site_pad)."""
    unit = consensus(seq.upper(), row["period"]) if row["period"] else ""
    i = bisect.bisect_right(st, pos + a.near_max)
    best = None
    for s, e, tid, motifs in lst[max(0, i - 300):i]:
        d = 0 if s <= pos <= e else (s - pos if pos < s else pos - e)
        if not a.site_pad < d <= a.near_max:
            continue
        mc = motif_cov(seq, motifs)
        ui = max((unit_identity(unit, m) for m in motifs if m), default=0.0)
        if mc >= a.min_motif_cov or ui >= a.min_unit_ident:
            key = (mc, ui, -d)
            if best is None or key > best[0]:
                best = (key, d, s, e, tid, motifs)
    if best:
        _, d, s, e, tid, motifs = best
        ttype = "STR" if max(len(m) for m in motifs) <= a.str_max else "VNTR"
        row.update(tr_id=tid, tr_interval=f"{chrom}:{s + 1}-{e}", tr_motifs=",".join(motifs), tr_type=ttype,
                   motif_cov=round(best[0][0], 3), tr_stage=f"{ttype} expansion (near catalog locus, {d} bp)")
        return
    j = bisect.bisect_right(ext_st, pos + a.site_pad)
    for s, e in ext[max(0, j - 50):j]:
        if e >= pos - a.site_pad:
            row.update(tr_interval=f"{chrom}:{s + 1}-{e}", tr_stage=f"{row['tr_type']} expansion (GIAB TR region)")
            return


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--annotations", required=True,
                    help="Per-insertion table from build_insertion_annotations.R (.tsv.gz)")
    ap.add_argument("--remap", required=True, help="Truvari remap TSV, no header (CHROM POS REF ALT ID ...)")
    ap.add_argument("--tr-catalog", required=True, help="TR catalog BED.gz (chrom start end ID=...;MOTIFS=...)")
    ap.add_argument("--tr-catalog-label", default="TRExplorer", help="Name of --tr-catalog in the output [TRExplorer]")
    ap.add_argument("--catalog-bed", action="append", default=[],
                    help="label=BED[.gz] of another TR catalog used together with --tr-catalog (MOTIFS optional; repeatable)")
    ap.add_argument("--flank", type=int, default=20000, help="Local reference outside the envelope for unique sequence [20000]")
    ap.add_argument("--k-flank", type=int, default=21, help="k for unique flank sequence [21]")
    ap.add_argument("--recur", type=int, default=200, help="Distance for recurring k-mers (non-reference units) [200]")
    ap.add_argument("--min-unique-bp", type=int, default=200, help="Unique run for 'in TR, with local unique sequence' [200]")
    ap.add_argument("--expansion", type=float, default=0.9, help="frac_tr_total for an STR/VNTR expansion [0.9]")
    ap.add_argument("--like", type=float, default=0.5, help="frac_tr_total for STR-like / VNTR-like [0.5]")
    ap.add_argument("--max-tr-copy", type=int, default=1000,
                    help="Longer non-repetitive insertions at a TR are left to the duplication stages [1000]")
    ap.add_argument("--ref-fa", required=True, help="Reference FASTA with .fai")
    ap.add_argument("--hit-repeats", required=True, help="Per-hit table from annotate_hit_repeats.R (.tsv.gz)")
    ap.add_argument("--site-pad", type=int, default=10, help="Bases around POS that must touch a catalog locus [10]")
    ap.add_argument("--tr-pad", type=int, default=20,
                    help="Bases added to each side of the TR when building its k-mers [20]")
    ap.add_argument("--k", type=int, default=11, help="k-mer size for containment [11]")
    ap.add_argument("--min-contain", type=float, default=0.5, help="Containment for an STR/VNTR expansion [0.5]")
    ap.add_argument("--min-partial", type=float, default=0.2, help="Containment for 'partly matching' [0.2]")
    ap.add_argument("--min-motif-cov", type=float, default=0.8, help="Motif coverage for an STR/VNTR expansion [0.8]")
    ap.add_argument("--min-motif-partial", type=float, default=0.5, help="Motif coverage for 'partly matching' [0.5]")
    ap.add_argument("--min-n-frac", type=float, default=0.5, help="N fraction for a poly-N insertion [0.5]")
    ap.add_argument("--str-max", type=int, default=6, help="Longest motif counted as STR [6]")
    ap.add_argument("--min-tr-frac", type=float, default=0.5,
                    help="Min TR fraction of the best alignment (outside catalog) [0.5]")
    ap.add_argument("--min-perc", type=float, default=80, help="Min %% of the insertion the best alignment covers [80]")
    ap.add_argument("--min-ident", type=float, default=0.9, help="Min identity of the best alignment [0.9]")
    ap.add_argument("--local-bp", type=int, default=1000,
                    help="Best alignment within insertion length + this of the site = local [1000]")
    ap.add_argument("--extra-tr-bed", help="Extra TR intervals without motifs (BED[.gz], e.g. GIAB AllTandemRepeats)")
    ap.add_argument("--near-max", type=int, default=50,
                    help="Max distance from POS to a catalog locus for the same-motif rule [50]")
    ap.add_argument("--min-unit-ident", type=float, default=0.8,
                    help="Consensus unit identity to a locus motif for the same-motif rule [0.8]")
    ap.add_argument("--min-self", type=float, default=0.5, help="Self-repeat fraction for an uncatalogued tandem repeat [0.5]")
    ap.add_argument("--min-copies", type=float, default=3,
                    help="Min copies of the period in the insertion for the period-identity rule (2 copies = tandem dup) [3]")
    ap.add_argument("--min-period-ident", type=float, default=0.8,
                    help="Period identity for a tandem repeat (bases equal to the base one period later) [0.8]")
    ap.add_argument("--out", required=True, help="Output TSV")
    a = ap.parse_args()

    ann = {}
    with gzip.open(a.annotations, "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            ann[r["ID"]] = r
    seqs = {}
    with open(a.remap) as f:
        for line in f:
            c = line.rstrip("\n").split("\t")
            seqs[c[4]] = (c[0], int(c[1]), c[3].upper()[1:])
    chroms = {v[0] for v in seqs.values()}
    tr = collections.defaultdict(list)
    with gzip.open(a.tr_catalog, "rt") as f:
        for line in f:
            c = line.rstrip("\n").split("\t")
            if c[0] not in chroms:
                continue
            info = dict(x.split("=", 1) for x in c[3].split(";") if "=" in x)
            motifs = info.get("MOTIFS", "").split(",")
            tr[c[0]].append((int(c[1]), int(c[2]), info.get("ID", "."), motifs))
    for ch in tr:
        tr[ch].sort()
    starts = {ch: [x[0] for x in tr[ch]] for ch in tr}
    # all catalogs together (label, interval, ID, motifs) for the site test
    cat = collections.defaultdict(list)
    for ch, lst in tr.items():
        cat[ch] += [(s, e, a.tr_catalog_label, tid, [m for m in motifs if m]) for s, e, tid, motifs in lst]
    for x in a.catalog_bed:
        lab, path = x.split("=", 1)
        with gzip.open(path, "rt") if path.endswith(".gz") else open(path) as f:
            for line in f:
                c = line.rstrip("\n").split("\t")
                if c[0] not in chroms or len(c) < 3:
                    continue
                info = dict(y.split("=", 1) for y in c[3].split(";") if "=" in y) if len(c) > 3 else {}
                motifs = [m for m in info.get("MOTIFS", "").split(",") if m]
                cat[c[0]].append((int(c[1]), int(c[2]), lab, info.get("ID", f"{lab}:{c[1]}-{c[2]}"), motifs))
    for ch in cat:
        cat[ch].sort()
    cat_starts = {ch: [x[0] for x in cat[ch]] for ch in cat}
    cat_maxlen = {ch: max(x[1] - x[0] for x in cat[ch]) for ch in cat}

    def touching(ch, s, e):
        lst = cat.get(ch, [])
        i = bisect.bisect_right(cat_starts.get(ch, []), e)
        j = bisect.bisect_left(cat_starts.get(ch, []), s - cat_maxlen.get(ch, 0))
        return [x for x in lst[j:i] if x[1] >= s]
    extra, extra_starts = load_intervals(a.extra_tr_bed, chroms) if a.extra_tr_bed else ({}, {})
    best = {}
    with gzip.open(a.hit_repeats, "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["ID"] not in best or float(r["score"]) > float(best[r["ID"]]["score"]):
                best[r["ID"]] = r
    ref = pysam.FastaFile(a.ref_fa)

    cols = ["ID", "len", "remap_class", "ins_call", "tr_stage", "tr_id", "tr_interval", "tr_motifs", "tr_type",
            "tr_containment", "motif_cov", "self_repeat", "period", "period_identity", "best_hit", "best_hit_perc",
            "best_hit_identity", "best_hit_tr_frac", "best_hit_dist", "catalogs", "frac_tr", "frac_tr_nonref",
            "frac_unique", "frac_tr_total", "longest_unique_bp"]
    with open(a.out, "w") as o:
        o.write("\t".join(cols) + "\n")
        for iid, (chrom, pos, seq) in seqs.items():
            r = ann.get(iid, {})
            call = r.get("ins_call", "")
            row = dict(ID=iid, len=len(seq), remap_class=r.get("remap_class", ""), ins_call=call)
            row["self_repeat"] = round(self_repeat(seq), 3)
            pi_p, pi_id = period_identity(seq)
            row["period"] = pi_p if pi_id >= a.min_period_ident else dominant_period(seq)
            row["period_identity"] = pi_id
            if call.startswith("MEI "):
                row["tr_stage"] = "MEI (excluded)"
            elif seq and seq.upper().count("N") / len(seq) >= a.min_n_frac:
                row["tr_stage"] = "poly-N"
            else:
                hit = touching(chrom, pos - a.site_pad, pos + a.site_pad)
                if hit:
                    useq = seq.upper()
                    es, ee = min(x[0] for x in hit), max(x[1] for x in hit)
                    env = touching(chrom, es, ee)
                    es, ee = min(es, min(x[0] for x in env)), max(ee, max(x[1] for x in env))
                    clen = ref.get_reference_length(chrom)
                    tseq = ref.fetch(chrom, max(0, es - a.tr_pad), min(clen, ee + a.tr_pad)).upper()
                    tk = set(kmers(tseq, a.k))
                    tk |= {rc(w) for w in tk}
                    fk = set()
                    for fl in (ref.fetch(chrom, max(0, es - a.tr_pad - a.flank), max(0, es - a.tr_pad)).upper(),
                               ref.fetch(chrom, min(clen, ee + a.tr_pad), min(clen, ee + a.tr_pad + a.flank)).upper()):
                        fk |= set(kmers(fl, a.k_flank))
                    fk |= {rc(w) for w in fk}
                    fr, uniq = base_classes(useq, tk, fk, a.k, a.k_flank, a.recur)
                    tot = fr["tr"] + fr["tr_nonref"]
                    cand = []
                    ks = set(kmers(useq, a.k))
                    for s, e, lab, tid, motifs in env:
                        if not motifs:
                            continue
                        iseq = ref.fetch(chrom, max(0, s - a.tr_pad), e + a.tr_pad).upper()
                        cont = len(ks & set(kmers(iseq, a.k))) / len(ks) if ks else 0.0
                        cand.append((cont, motif_cov(useq, motifs), s, e, tid, motifs))
                    cont, mc, s, e, tid, motifs = max(cand) if cand else (0.0, 0.0, es, ee, "", [])
                    motif_len = max((len(m) for m in motifs), default=0)
                    per = dominant_period(useq, 8, a.max_tr_copy)
                    if motif_len:
                        long_unit = motif_len > a.str_max or (mc < a.min_motif_partial and per > a.str_max)
                    else:
                        long_unit = per > a.str_max
                    ttype = "VNTR" if long_unit else "STR"
                    row.update(tr_id=tid, tr_interval=f"{chrom}:{es + 1}-{ee}", tr_motifs=",".join(motifs), tr_type=ttype,
                               tr_containment=round(cont, 3), motif_cov=round(mc, 3),
                               catalogs=",".join(sorted({x[2] for x in env})), frac_tr=round(fr["tr"], 3),
                               frac_tr_nonref=round(fr["tr_nonref"], 3), frac_unique=round(fr["unique"], 3),
                               frac_tr_total=round(tot, 3), longest_unique_bp=uniq)
                    partial = cont >= a.min_partial or mc >= a.min_motif_partial
                    if uniq >= a.min_unique_bp:
                        row["tr_stage"] = "in TR, with local unique sequence"
                    elif len(useq) > a.max_tr_copy and self_repeat(useq, 12, a.max_tr_copy) < a.min_self:
                        row["tr_stage"] = f"in TR, copy > {a.max_tr_copy} bp"
                    elif tot >= a.expansion or cont >= a.min_contain or mc >= a.min_motif_cov:
                        row["tr_stage"] = f"{ttype} expansion"
                    elif partial and row["self_repeat"] >= a.min_self:
                        # partly matching the local repeat and itself a tandem repeat: units diverged from the reference
                        row["tr_stage"] = f"{ttype} expansion (diverged units)"
                    elif tot >= a.like:
                        row["tr_stage"] = f"{ttype}-like"
                    elif partial:
                        row["tr_stage"] = "in TR, partly matching"
                    elif row["self_repeat"] >= a.min_self:
                        row["tr_stage"] = "in TR, different tandem repeat"
                    else:
                        row["tr_stage"] = "in TR, non-repeat sequence"
                else:
                    b = best.get(iid)
                    if b:
                        trf = max(float(b["f_STR"]), float(b["f_VNTR"]))
                        row.update(best_hit=b["coords"], best_hit_perc=b["perc"], best_hit_identity=b["identity"],
                                   best_hit_tr_frac=round(trf, 3))
                        bc = b["coords"].split(":")[0]
                        bs, be = (int(x) for x in b["coords"].split(":")[1].split("-"))
                        if bc != chrom:
                            dist = -1
                        else:
                            dist = 0 if bs <= pos <= be else min(abs(bs - pos), abs(be - pos))
                        row["best_hit_dist"] = dist
                        if trf >= a.min_tr_frac and float(b["perc"]) >= a.min_perc and float(b["identity"]) >= a.min_ident:
                            local = dist >= 0 and dist <= len(seq) + a.local_bp
                            kind = "STR" if float(b["f_STR"]) >= float(b["f_VNTR"]) else "VNTR"
                            if local:
                                row["tr_stage"] = f"{kind} copy, local (outside catalog interval)"
                            else:
                                row["tr_stage"] = f"interspersed {kind} insertion"
                    if "tr_stage" not in row:
                        periodic = row["period_identity"] >= a.min_period_ident and len(seq) >= a.min_copies * row["period"] > 0
                        is_tr = row["self_repeat"] >= a.min_self or periodic
                        row["tr_stage"] = "tandem-repeat sequence, uncatalogued" if is_tr else "not TR"
                        if row["tr_stage"] != "not TR":
                            row["tr_type"] = "STR" if 0 < row["period"] <= a.str_max else "VNTR"
                            near_motif_or_extra(row, seq, chrom, pos, a, tr.get(chrom, []), starts.get(chrom, []),
                                                extra.get(chrom, []), extra_starts.get(chrom, []))
            o.write("\t".join(str(row.get(c, "")) for c in cols) + "\n")


if __name__ == "__main__":
    main()
