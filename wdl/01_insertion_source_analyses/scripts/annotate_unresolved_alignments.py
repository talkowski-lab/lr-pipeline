#!/usr/bin/env python3
"""Relabel unresolved and diverged-copy insertions from alignments to further references, after all contigs are combined.

The queries are the inserted sequences of the calls with final_group "unresolved" and final_class "diverged copy" /
"repeat region, diverged copy" (stage4 output/<c>.unresolved_queries.fa); they are aligned (minimap2 -c PAF) to
  1. --contamination-paf: hs38d1 decoys, EBV and UniVec (target names "<source>|<name>")
  2. --primate-paf <species>=<paf>, in order: non-human primate T2T assemblies
A query matches a reference when one alignment covers >= --min-cov of the insertion at identity (matching bases /
alignment columns) >= --min-ident, the same rule as the T2T step. Steps are applied in order and a call relabelled by a
step is not tested by later ones:
  contamination: UniVec -> "vector (UniVec)", EBV -> "EBV", hs38d1 -> "present in hs38d1 decoy";
                 final_group "contamination / decoy"
  primates:      final_class "present in non-human primate", final_group "present in non-human primate"; the detail lists
                 every matching species (best first) with identity and coverage
A diverged copy is relabelled only when the new identity is above its current one ("<x>% weighted identity" in its detail);
unresolved calls are relabelled on any match. Relabelled rows keep their earlier call in prior_class.
Outputs: --out (input table + realign_step, prior_class) and --summary (per step and input class: tested, resolved, share).
"""
import argparse
import collections
import csv
import gzip
import re
import sys

DIVERGED = ("diverged copy", "repeat region, diverged copy")


def op(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def best_hits(paf):
    """Per query and target: best single alignment (query coverage, identity), ranked by coverage x identity."""
    out = collections.defaultdict(dict)
    with op(paf) as f:
        for line in f:
            c = line.rstrip("\n").split("\t")
            if len(c) < 12:
                continue
            q, ql, qs, qe, t = c[0], int(c[1]), int(c[2]), int(c[3]), c[5]
            cov = (qe - qs) / ql if ql else 0.0
            ident = int(c[9]) / int(c[10]) if int(c[10]) else 0.0
            ts, te = int(c[7]), int(c[8])
            prev = out[q].get(t)
            if prev is None or cov * ident > prev[0] * prev[1]:
                out[q][t] = (cov, ident, f"{t}:{ts + 1}-{te}")
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--table", required=True,
                    help="Combined insertion-origin table (ID, len, final_group, final_class, final_detail ...)")
    ap.add_argument("--contamination-paf", help="PAF of the queries vs hs38d1 decoys + EBV + UniVec (gzip ok)")
    ap.add_argument("--primate-paf", action="append", default=[], help="<species>=<PAF>, in order; repeatable")
    ap.add_argument("--min-cov", type=float, default=0.9, help="Fraction of the insertion in one alignment [0.9]")
    ap.add_argument("--min-ident", type=float, default=0.9, help="Alignment identity [0.9]")
    ap.add_argument("--out", required=True, help="Output TSV")
    ap.add_argument("--summary", required=True, help="Output summary TSV")
    a = ap.parse_args()

    with op(a.table) as f:
        rd = csv.DictReader(f, delimiter="\t")
        cols = list(rd.fieldnames) + ["realign_step", "prior_class"]
        rows = list(rd)

    def tested(r):
        return r["final_group"] == "unresolved" or r["final_class"] in DIVERGED

    def current_ident(r):
        m = re.search(r"([0-9.]+)% weighted identity", r.get("final_detail", ""))
        return float(m.group(1)) / 100 if m else 0.0

    def passes(r, cov, ident):
        if cov < a.min_cov or ident < a.min_ident:
            return False
        return r["final_class"] not in DIVERGED or ident > current_ident(r)

    steps = []
    if a.contamination_paf:
        steps.append(("contamination / decoy", {"": a.contamination_paf}))
    if a.primate_paf:
        steps.append(("non-human primate", dict(x.split("=", 1) for x in a.primate_paf)))
    summ = collections.Counter()
    open_rows = [r for r in rows if tested(r)]
    for r in rows:
        r["realign_step"], r["prior_class"] = "", ""
    for step, pafs in steps:
        hits = {sp: best_hits(p) for sp, p in pafs.items()}
        still = []
        for r in open_rows:
            kind = "diverged copy" if r["final_class"] in DIVERGED else "unresolved"
            summ[(step, kind, "tested")] += 1
            found = []
            for sp, h in hits.items():
                for t, (cov, ident, where) in h.get(r["ID"], {}).items():
                    if passes(r, cov, ident):
                        found.append((ident, cov, sp, t, where))
            if not found:
                still.append(r)
                continue
            found.sort(reverse=True)
            was = f" (was {r['final_class']}, {100 * current_ident(r):.1f}% identity)" if r["final_class"] in DIVERGED else ""
            r["prior_class"] = r["final_class"]
            r["realign_step"] = step
            if step == "contamination / decoy":
                ident, cov, _, t, where = found[0]
                src = t.split("|")[0]
                r["final_class"] = {"UniVec": "vector (UniVec)", "EBV": "EBV"}.get(src, "present in hs38d1 decoy")
                r["final_detail"] = f"{where}, {100 * cov:.0f}% of the insertion at {100 * ident:.1f}% identity"
            else:
                best = {}
                for ident, cov, sp, t, where in found:
                    if sp not in best:
                        best[sp] = (ident, cov, where)
                r["final_class"] = "present in non-human primate"
                r["final_detail"] = "; ".join(f"{sp} {where}, {100 * c:.0f}% at {100 * i:.1f}%"
                                              for sp, (i, c, where) in best.items())
            r["final_group"] = step if step == "contamination / decoy" else "present in non-human primate"
            r["final_detail"] += was
            summ[(step, kind, "resolved")] += 1
            summ[(step, kind, r["final_class"])] += 1
        open_rows = still

    with open(a.out, "w", newline="") as o:
        w = csv.DictWriter(o, fieldnames=cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    with open(a.summary, "w") as o:
        o.write("step\tinput_class\tcategory\tn\tshare_of_tested\n")
        for step, _ in steps:
            for kind in ("unresolved", "diverged copy"):
                n = summ[(step, kind, "tested")]
                for (s, k, cat), v in sorted(summ.items()):
                    if s == step and k == kind:
                        o.write(f"{step}\t{kind}\t{cat}\t{v}\t{v / n:.4f}\n" if n else "")
    print(dict(summ), file=sys.stderr)


if __name__ == "__main__":
    main()
