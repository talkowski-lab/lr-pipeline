#!/usr/bin/env python3
"""Split MEI-family insertions into three groups by one site rule, and annotate the inserted and the local element.

Site element (every insertion): the smallest UCSC RepeatMasker (rmsk.txt) element spanning the insertion point
(genoStart <= POS <= genoEnd), typed site_class = Alu / L1 / SVA / HERVK / other TE (other LINE, SINE, LTR, DNA, RC,
Retroposon) / satellite (Satellite, centr, acro, telo) / simple repeat (Simple_repeat, Low_complexity) / other repeat
(RNA, Unknown, ...) / no repeat; with site_subfamily (repName) and site_element (chrom:start-end, 1-based).

"VNTR in MEI" rows (TR variants inside a reference SVA / L1; final_group "STR / VNTR"): final_detail starts with
"TR variant within reference <site_subfamily> (<site_class>) <site_element>"; site_class / site_subfamily give the
host element's family and subfamily.
MEI-family rows (final_group "MEI"):
  duplication of ME   detail has "local copy: tandem/inverted duplication" (copy of the adjacent reference element)
  MEI into MEI        no local copy and the site element is of the inserted family
  MEI                 no local copy and the site element is not of the inserted family
  moved out of MEI    nearby-copy calls ("local copy: source ...") -> group duplication, class "interspersed duplication"
                      (copies of an existing element); old subfamily (AluS, AluJ, FLAM / FRAM, L1PA10-17, L1P1-5 / L1PB /
                      L1PREC, L1M / HAL1, SVA_A-C, non-HML-2 HERVK) with identity to consensus < --old-max-identity
                      -> group "diverged copy", class "old <family> sequence" (old element sequence, not a new insertion)
  old subfamily with identity >= --old-max-identity stays, flagged "subfamily uncertain, likely young"
final_class becomes "<group> <family>" (e.g. "MEI into MEI Alu"); final_detail starts with
"inserted <subfamily> <truncation>, identity <x>; local <site_subfamily> (<site_class>)" followed by " | " and the
previous detail. Inserted subfamily = first word of the old detail (largest RepeatMasker element; for nested Alus the
youngest piece); truncation = full-length / 5'-truncated / 3'-truncated / internal (both ends) / nested.
Output: the input columns plus mei_group, ins_family, ins_subfamily, ins_truncation, ins_identity, mei_flag,
site_class, site_subfamily, site_element; with --mei-stage also, for MEI-family rows, l1_start / l1_end (young L1:
positions on the 6,031 bp L1HS, annotate_mei_structure.py), l1_5prime_inversion, l1_orfs (ORF0 / ORF1 / ORF2 intact,
partial or absent) and sva_f1_mast2 (SVA_F1: MAST2 exon 1 span).
"""
import argparse
import bisect
import collections
import csv
import gzip
import re

OLD = re.compile(r"^(AluS|AluJ|FLAM|FRAM|L1PA(1[0-7]|9)|L1P[^A]|L1P\d|L1M|HAL1|SVA_[ABC])")
AGE = ("AluY", "AluS", "AluJ", "FLAM", "FRAM")


def op(path, mode):
    return gzip.open(path, mode + "t") if path.endswith(".gz") else open(path, mode)


def site_class(cls, fam):
    if cls == "SINE" and fam == "Alu":
        return "Alu"
    if cls == "LINE" and fam == "L1":
        return "L1"
    if cls == "Retroposon":
        return "SVA"
    if cls == "LTR" and fam == "ERVK":
        return "HERVK"
    if cls in ("LINE", "SINE", "LTR", "DNA", "RC"):
        return "other TE"
    if cls in ("Satellite", "centr", "acro", "telo") or fam in ("centr", "acro", "telo"):
        return "satellite"
    if cls in ("Simple_repeat", "Low_complexity"):
        return "simple repeat"
    return "other repeat"


def is_old(fam, sub):
    if fam == "HERVK":
        return sub not in ("HERVK-int", "LTR5_Hs", "LTR5A")
    return bool(OLD.match(sub))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--table", required=True, help="Insertion-origin table (ID, len, final_group, final_class, final_detail)")
    ap.add_argument("--rmsk", required=True, help="UCSC hg38 rmsk.txt.gz")
    ap.add_argument("--old-max-identity", type=float, default=0.90,
                    help="Old-subfamily calls below this identity to consensus leave the MEI group [0.90]")
    ap.add_argument("--mei-stage", help="annotate_mei_structure.py output; adds the L1 / SVA_F1 structure columns")
    ap.add_argument("--out", required=True, help="Output table (gzip if .gz)")
    a = ap.parse_args()

    mei = {}
    if a.mei_stage:
        with op(a.mei_stage, "r") as f:
            mei = {r["ID"]: r for r in csv.DictReader(f, delimiter="\t")}
    mcols = ["l1_start", "l1_end", "l1_5prime_inversion", "l1_orfs", "sva_f1_mast2"] if a.mei_stage else []

    rows = [line.rstrip("\n").split("\t") for line in op(a.table, "r")]
    head, rows = rows[0], rows[1:]
    pts = collections.defaultdict(list)
    for r in rows:
        c, p = r[0].split("-")[:2]
        pts[c].append(int(p))
    for c in pts:
        pts[c] = sorted(set(pts[c]))
    best = {}
    for line in gzip.open(a.rmsk, "rt"):
        f = line.split("\t")
        c = f[5]
        if c not in pts:
            continue
        b, e = int(f[6]), int(f[7])
        p = pts[c]
        for pos in p[bisect.bisect_left(p, b):bisect.bisect_right(p, e)]:
            k = (c, pos)
            if k not in best or e - b < best[k][0]:
                best[k] = (e - b, site_class(f[11], f[12]), f[10], f"{c}:{b + 1}-{e}")

    n = collections.Counter()
    with op(a.out, "w") as o:
        o.write("\t".join(head + ["mei_group", "ins_family", "ins_subfamily", "ins_truncation", "ins_identity", "mei_flag",
                                  "site_class", "site_subfamily", "site_element"] + mcols) + "\n")
        for r in rows:
            c, p = r[0].split("-")[:2]
            _, sc, ssub, sel = best.get((c, int(p)), (0, "no repeat", "", ""))
            extra = [""] * 6
            if r[3] == "VNTR in MEI":
                r[4] = f"TR variant within reference {ssub or 'element'} ({sc}) {sel}".rstrip() + f" | {r[4]}"
            if r[2] == "MEI" and r[3] != "VNTR in MEI":
                cls, det = r[3], r[4]
                fam = cls.split()[-1] if cls.startswith("MEI ") else cls.split()[0]
                if cls.startswith("MEI nested"):
                    pieces = [x.split("(")[0] for x in det.split("|")]
                    al = [x for x in pieces if x.startswith(AGE)] or pieces
                    sub = min(al, key=lambda x: next((i for i, g in enumerate(AGE) if x.startswith(g)), 9))
                    trunc, ident = "nested", ""
                else:
                    w = re.split(r"[ ,]+", det)
                    sub, trunc = w[0], w[1]
                    m = re.search(r"identity ([0-9.]+) to consensus", det)
                    ident = m.group(1) if m else ""
                flag = ""
                if re.search(r"local copy: (tandem|inverted) duplication", det):
                    grp = "duplication of ME"
                elif "local copy: source" in det:
                    grp = "moved: interspersed duplication"
                elif is_old(fam, sub) and ident and float(ident) < a.old_max_identity:
                    grp = "moved: old sequence"
                else:
                    grp = "MEI into MEI" if sc == fam else "MEI"
                    if is_old(fam, sub) and trunc != "nested":
                        flag = "subfamily uncertain, likely young"
                summ = f"inserted {sub} {trunc}" + (f", identity {ident}" if ident else "")
                summ += f"; local {ssub or 'none'} ({sc})" + (f"; {flag}" if flag else "")
                if grp == "moved: interspersed duplication":
                    r[2], r[3] = "duplication", "interspersed duplication"
                elif grp == "moved: old sequence":
                    r[2], r[3] = "diverged copy", f"old {fam} sequence"
                else:
                    r[3] = f"{grp} {fam}"
                r[4] = f"{summ} | {det}"
                extra = [grp, fam, sub, trunc, ident, flag]
                n[grp] += 1
            mx = [""] * len(mcols)
            m = mei.get(r[0])
            if mcols and m and extra[1] in ("L1", "SVA"):
                young = bool(m["l1_orfs"])
                mx = [m["cons_start"] if young else "", m["cons_end"] if young else "",
                      m["l1_5prime_inversion"] if extra[1] == "L1" else "", m["l1_orfs"], m["sva_f1_mast2"]]
            o.write("\t".join(r + extra + [sc, ssub, sel] + mx) + "\n")
    for k, v in sorted(n.items()):
        print(f"{k}\t{v}")


if __name__ == "__main__":
    main()
