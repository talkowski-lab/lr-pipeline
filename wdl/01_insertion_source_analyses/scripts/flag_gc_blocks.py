#!/usr/bin/env python3
"""Flag insertions carrying a G or C block (possible assembly artifact) in the final annotation.

A block is a run of --window bp windows (step 1) in which one base, G or C, is >= --min-frac of the bases; overlapping
windows are merged. Insertions with a block of >= --window bp get "G/C block: <bp> bp poly-<G|C> at <start>-<end>
(possible assembly artifact)" appended to final_detail; final_group and final_class are unchanged. --calls lists them.
"""
import argparse
import csv
import gzip
import sys


def opener(p, mode="rt"):
    return gzip.open(p, mode) if p.endswith(".gz") else open(p, mode)


def blocks(seq, w, frac):
    out = []
    for base in "GC":
        n = len(seq)
        if n < w:
            continue
        cnt = seq[:w].count(base)
        runs = []
        for i in range(n - w + 1):
            if i:
                cnt += (seq[i + w - 1] == base) - (seq[i - 1] == base)
            if cnt >= frac * w:
                if runs and i <= runs[-1][1]:
                    runs[-1][1] = i + w
                else:
                    runs.append([i, i + w])
        out += [(e - s, s, e, base) for s, e in runs]
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--table", required=True, help="final annotation table (ID, final_detail ...)")
    ap.add_argument("--sequences", required=True, help="FASTA of inserted sequences (headers = IDs)")
    ap.add_argument("--window", type=int, default=200, help="window length [200]")
    ap.add_argument("--min-frac", type=float, default=0.85, help="share of one base (G or C) in a window [0.85]")
    ap.add_argument("--out", required=True, help="output table (same columns)")
    ap.add_argument("--calls", required=True, help="TSV of the flagged insertions")
    a = ap.parse_args()

    with opener(a.table) as f:
        rd = csv.DictReader(f, delimiter="\t")
        cols = rd.fieldnames
        rows = list(rd)
    ids = {r["ID"] for r in rows}
    seqs, cur = {}, None
    with opener(a.sequences) as f:
        for line in f:
            if line.startswith(">"):
                cur = line[1:].split()[0]
                cur = cur if cur in ids else None
                if cur:
                    seqs[cur] = []
            elif cur:
                seqs[cur].append(line.strip().upper())
    calls = []
    for r in rows:
        b = blocks("".join(seqs.get(r["ID"], [])), a.window, a.min_frac)
        if not b:
            continue
        bp, s, e, base = max(b)
        note = f"G/C block: {bp} bp poly-{base} at {s + 1}-{e} (possible assembly artifact)"
        r["final_detail"] = f"{r['final_detail']}; {note}" if r["final_detail"] else note
        calls.append((r["ID"], r["len"], r["final_group"], r["final_class"], bp, f"{s + 1}-{e}", base))
    with opener(a.out, "wt") as o:
        w = csv.DictWriter(o, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    with open(a.calls, "w") as o:
        o.write("ID\tlen\tfinal_group\tfinal_class\tblock_bp\tblock\tbase\n")
        for c in calls:
            o.write("\t".join(map(str, c)) + "\n")
    print(f"{len(calls)} insertions with a G/C block", file=sys.stderr)


if __name__ == "__main__":
    main()
