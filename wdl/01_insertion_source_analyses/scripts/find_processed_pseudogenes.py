#!/usr/bin/env python3
"""Find insertions that are retrocopies of spliced transcripts (processed pseudogene insertions).

Exon-exon junctions are taken from UCSC ncbiRefSeqPsl (RefSeq transcript -> hg38 alignment, leading bin column): a
junction is the boundary between consecutive blocks with a genomic gap >= --min-intron and a transcript gap
<= --max-qgap, in transcript coordinates (strand "-" alignments converted from the reverse-complemented query). Only
transcripts in --genes (ncbiRefSeqCurated; gene = name2) are used. Every k-mer (--k) spanning a junction with
>= --min-flank bases on each side is indexed in both orientations; a junction is identified by gene + the 2 x
--min-flank bases around it (so isoforms sharing a junction count once).
Each insertion is scanned for junction k-mers. Per insertion x gene with a hit: distinct junctions hit (n_junctions),
strand of the match (+ = insertion reads as the mRNA), best transcript (most junctions hit) and its junction count,
ins_cov = fraction of insertion bases covered by k-mers of that transcript (same orientation), tx_span = transcript
interval covered, poly-A (>= 10 A within the last 40 bp of the insertion read as mRNA), distance from the insertion
site to the nearest locus of the gene (same chromosome) or "other chromosome", and the current class (--table).
call: "processed pseudogene insertion" (>= 2 distinct junctions; tier "in parent gene" when the site lies inside a
locus of the gene (exonic VNTR / local duplication, not a retrocopy), else strong when ins_cov >= --strong-cov, else
weak = a small junction-spanning piece of a larger insertion, often an existing reference retrocopy carried by a
duplication / SV), "possible" (1 junction).
Outputs: --out (one row per insertion x gene) and --summary (per gene: insertions by call, classes).
"""
import argparse
import collections
import gzip
import re

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def rc(s):
    return s.translate(COMP)[::-1]


def op(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def read_fasta(path, keep=None):
    name, buf = None, []
    for line in op(path):
        if line.startswith(">"):
            if name is not None and (keep is None or name in keep):
                yield name, "".join(buf).upper()
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    if name is not None and (keep is None or name in keep):
        yield name, "".join(buf).upper()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sequences", required=True, help="Insertion sequences FASTA (gzip ok); IDs chrom-pos-INS-len")
    ap.add_argument("--transcripts", required=True, help="RefSeq mRNA FASTA (UCSC seqNcbiRefSeq.rna.fa, gzip ok)")
    ap.add_argument("--psl", required=True, help="UCSC ncbiRefSeqPsl.txt.gz")
    ap.add_argument("--genes", required=True, help="UCSC ncbiRefSeqCurated.txt.gz (transcript -> gene, loci)")
    ap.add_argument("--table", default=None, help="Optional insertion-origin table (ID, len, final_group, final_class, ...)")
    ap.add_argument("--k", type=int, default=25, help="k-mer size [25]")
    ap.add_argument("--min-flank", type=int, default=10, help="Bases on each side of the junction in a junction k-mer [10]")
    ap.add_argument("--min-intron", type=int, default=50, help="Genomic gap between blocks counted as an intron [50]")
    ap.add_argument("--max-qgap", type=int, default=5, help="Max transcript gap between blocks at a junction [5]")
    ap.add_argument("--strong-cov", type=float, default=0.5, help="ins_cov for the strong tier [0.5]")
    ap.add_argument("--out", required=True, help="Output TSV, one row per insertion x gene")
    ap.add_argument("--summary", required=True, help="Output TSV, one row per gene")
    a = ap.parse_args()
    k, fl = a.k, a.min_flank

    gene_of, loci = {}, collections.defaultdict(list)
    for line in op(a.genes):
        f = line.rstrip("\n").split("\t")
        gene_of[f[1]] = f[12]
        loci[f[12]].append((f[2], int(f[4]), int(f[5])))

    junc = collections.defaultdict(set)  # transcript -> junction positions (forward transcript coordinates)
    for line in op(a.psl):
        f = line.rstrip("\n").split("\t")
        q = f[10]
        if q not in gene_of:
            continue
        strand, qsize = f[9], int(f[11])
        sizes = [int(x) for x in f[19].rstrip(",").split(",")]
        qs = [int(x) for x in f[20].rstrip(",").split(",")]
        ts = [int(x) for x in f[21].rstrip(",").split(",")]
        for i in range(len(sizes) - 1):
            qgap = qs[i + 1] - (qs[i] + sizes[i])
            tgap = ts[i + 1] - (ts[i] + sizes[i])
            if tgap >= a.min_intron and 0 <= qgap <= a.max_qgap:
                j = qs[i] + sizes[i]
                junc[q].add(j if strand[0] == "+" else qsize - j)

    jrec = []  # junction id -> (gene, junction key)
    jid_of = {}
    tx_juncs = collections.defaultdict(set)  # transcript -> junction ids
    index = {}  # k-mer -> (jid, orientation); orientation +1 = mRNA sense
    multi = 0
    tx_seq_needed = set(junc)
    for name, seq in read_fasta(a.transcripts, tx_seq_needed):
        g = gene_of[name]
        for j in sorted(junc[name]):
            if j - k + fl < 0 or j + k - fl > len(seq):
                continue
            key = (g, seq[j - fl:j + fl])
            jid = jid_of.get(key)
            if jid is None:
                jid = jid_of[key] = len(jrec)
                jrec.append(key)
            tx_juncs[name].add(jid)
            for s in range(j - k + fl, j - fl + 1):
                km = seq[s:s + k]
                if "N" in km:
                    continue
                for kk, o in ((km, 1), (rc(km), -1)):
                    v = index.get(kk)
                    if v is None:
                        index[kk] = (jid, o)
                    elif v != (jid, o) and v != "multi" and jrec[v[0]][0] != g:
                        index[kk] = "multi"  # shared between genes: ambiguous, not used
                        multi += 1
    print(f"transcripts {len(tx_juncs)}, junctions {len(jrec)}, junction k-mers {len(index)} ({multi} shared by genes)")

    hits = {}  # insertion -> {(gene, orientation): set(jid)}
    seqs = {}
    for iid, s in read_fasta(a.sequences):
        found = None
        for i in range(len(s) - k + 1):
            v = index.get(s[i:i + k])
            if v is None or v == "multi":
                continue
            if found is None:
                found = collections.defaultdict(set)
            found[(jrec[v[0]][0], v[1])].add(v[0])
        if found:
            hits[iid] = found
            seqs[iid] = s
    print(f"insertions with a junction k-mer: {len(hits)}")

    cls = {}
    if a.table:
        for line in op(a.table):
            f = line.rstrip("\n").split("\t")
            if f[0] != "ID":
                cls[f[0]] = (f[2], f[3])

    # best transcript per (gene, insertion): most junctions hit; full-transcript k-mers only for those
    need = {(iid, g, o): js for iid, h in hits.items() for (g, o), js in h.items()}
    tx_by_gene = collections.defaultdict(list)
    for t, js in tx_juncs.items():
        tx_by_gene[gene_of[t]].append(t)
    choose = {}
    want_tx = set()
    for (iid, g, o), js in need.items():
        best = max(tx_by_gene[g], key=lambda t: (len(js & tx_juncs[t]), -len(tx_juncs[t])))
        choose[(iid, g, o)] = best
        want_tx.add(best)
    txseq = dict(read_fasta(a.transcripts, want_tx))

    rows = []
    for (iid, g, o), js in need.items():
        t = choose[(iid, g, o)]
        ts = txseq[t] if o == 1 else rc(txseq[t])
        pos = {}
        for i in range(len(ts) - k + 1):
            pos.setdefault(ts[i:i + k], i)
        s = seqs[iid]
        cov = bytearray(len(s))
        tp = []
        for i in range(len(s) - k + 1):
            p = pos.get(s[i:i + k])
            if p is not None:
                cov[i:i + k] = b"\x01" * k
                tp.append(p)
        frac = sum(cov) / len(s)
        L = len(ts)
        if tp:
            lo, hi = min(tp), max(tp) + k
            span = f"{lo + 1}-{hi}" if o == 1 else f"{L - hi + 1}-{L - lo}"
        else:
            span = ""
        sense = s if o == 1 else rc(s)
        polya = bool(re.search(r"A{10,}", sense[-40:]))
        chrom, p0 = iid.split("-")[0], int(iid.split("-")[1])
        d = [max(0, s0 - p0, p0 - e0) for c, s0, e0 in loci[g] if c == chrom]
        dist = str(min(d)) if d else "other chromosome"
        nj = len(js)
        call = ("processed pseudogene insertion" if nj >= 2 else "possible")
        tier = ("strong" if frac >= a.strong_cov else "weak") if nj >= 2 else ""
        if nj >= 2 and dist == "0":
            tier = "in parent gene"
        grp, fc = cls.get(iid, ("", ""))
        rows.append((iid, len(s), g, "+" if o == 1 else "-", nj, t, len(tx_juncs[t]), round(frac, 3), span, L, polya, dist,
                     call, tier, grp, fc))

    rows.sort(key=lambda r: (r[12] != "processed pseudogene insertion", r[13] != "strong", -r[4], r[0]))
    with open(a.out, "w") as o:
        o.write("ID\tlen\tgene\tstrand\tn_junctions\ttranscript\ttx_junctions\tins_cov\ttx_span\ttx_len\tpolyA\t"
                "dist_to_gene\tcall\ttier\tfinal_group\tfinal_class\n")
        for r in rows:
            o.write("\t".join(str(x) for x in r) + "\n")
    summ = collections.defaultdict(lambda: collections.Counter())
    for r in rows:
        key = r[13] if r[12] != "possible" else "possible"
        summ[r[2]][key] += 1
        summ[r[2]]["class:" + r[14]] += 1
    with open(a.summary, "w") as o:
        o.write("gene\tstrong\tweak\tin_parent_gene\tpossible\tfinal_groups\n")
        for g, c in sorted(summ.items(), key=lambda x: (-x[1]["strong"], -x[1]["weak"], -x[1]["possible"], x[0])):
            groups = ",".join(f"{k[6:]}:{v}" for k, v in c.most_common() if k.startswith("class:"))
            o.write(f"{g}\t{c['strong']}\t{c['weak']}\t{c['in parent gene']}\t{c['possible']}\t{groups}\n")
    n = collections.Counter((r[12], r[13]) for r in rows)
    print(dict(n))


if __name__ == "__main__":
    main()
