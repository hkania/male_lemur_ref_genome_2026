#!/usr/bin/env python3
"""Turn a minimap2 PAF of your Y (query) aligned to your X (target) into a block table
and a list of PAR candidates.

Each row is one alignment block of at least --min-block aligned bases, with its identity
(matching bases / alignment length; run minimap2 with -c), its distance to the nearest end
of the Y, and, if a GTF is given, the X genes it overlaps.

PAR candidate = primary alignment, identity >= --par-min-identity and length >= --par-min-block.
This flags regions that look like a shared PAR; it does not prove one (recent X-to-Y
duplications can look the same), so the distance to the nearest Y end is reported too.
Candidate intervals are written to --par-bed (BED, 0-based, Y coordinates).
"""
import argparse
import gzip
import re
from collections import defaultdict


def op(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def union_length(intervals):
    total, cur_s, cur_e = 0, None, None
    for s, e in sorted(intervals):
        if cur_e is None or s > cur_e:
            if cur_e is not None:
                total += cur_e - cur_s
            cur_s, cur_e = s, e
        else:
            cur_e = max(cur_e, e)
    if cur_e is not None:
        total += cur_e - cur_s
    return total


def read_genes(gtf):
    genes = defaultdict(list)
    with op(gtf) as f:
        for line in f:
            if line.startswith("#"):
                continue
            c = line.rstrip("\n").split("\t")
            if len(c) < 9 or c[2] != "gene":
                continue
            m = re.search(r'gene_id "([^"]+)"', c[8]) or re.search(r"(?:ID|Name)=([^;]+)", c[8])
            if m:
                genes[c[0]].append((int(c[3]) - 1, int(c[4]), m.group(1)))
    return genes


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--paf", required=True, help="minimap2 PAF: Y as query, X as target")
    ap.add_argument("--out", required=True)
    ap.add_argument("--par-bed", required=True)
    ap.add_argument("--gtf", help="annotation of your species (names the X genes in each block)")
    ap.add_argument("--min-block", type=int, default=1000)
    ap.add_argument("--min-gene-overlap", type=int, default=50)
    ap.add_argument("--par-min-identity", type=float, default=0.97)
    ap.add_argument("--par-min-block", type=int, default=10000)
    ap.add_argument("--par-merged-bed", required=True,
                    help="BED of merged PAR region(s): PAR candidates that continue each other")
    ap.add_argument("--par-merge-gap", type=int, default=1000000,
                    help="merge PAR candidates (same strand, colinear) whose gap is at most this many bases on both chromosomes")
    a = ap.parse_args()

    genes = read_genes(a.gtf) if a.gtf else {}
    blocks, qint, tint = [], defaultdict(list), defaultdict(list)
    qlens, tlens = {}, {}
    with open(a.paf) as f:
        for line in f:
            c = line.rstrip("\n").split("\t")
            if len(c) < 12:
                continue
            q, ql, qs, qe, strand, t, tl, ts, te, nm, al, mq = (
                c[0], int(c[1]), int(c[2]), int(c[3]), c[4], c[5], int(c[6]),
                int(c[7]), int(c[8]), int(c[9]), int(c[10]), int(c[11]))
            qlens[q], tlens[t] = ql, tl
            if al < a.min_block:
                continue
            tags = {}
            for tag in c[12:]:
                p = tag.split(":", 2)
                if len(p) == 3:
                    tags[p[0]] = p[2]
            typ = tags.get("tp", "NA")
            idt = nm / al
            dist = min(qs, ql - qe)
            par = typ == "P" and idt >= a.par_min_identity and al >= a.par_min_block
            hit = sorted({name for gs, ge, name in genes.get(t, [])
                          if min(te, ge) - max(ts, gs) >= a.min_gene_overlap})
            blocks.append((q, qs + 1, qe, strand, t, ts + 1, te, al, idt, mq, typ, dist, par, hit))
            qint[q].append((qs, qe))
            tint[t].append((ts, te))

    blocks.sort(key=lambda b: (b[0], b[1]))
    with open(a.out, "w") as o:
        o.write("\t".join(["Y_seq", "Y_start", "Y_end", "strand", "X_seq", "X_start", "X_end",
                           "aln_len", "identity", "mapq", "type", "dist_to_Y_end",
                           "PAR_candidate", "n_X_genes", "X_genes"]) + "\n")
        for q, qs, qe, st, t, ts, te, al, idt, mq, typ, dist, par, hit in blocks:
            o.write("\t".join(map(str, [q, qs, qe, st, t, ts, te, al, f"{idt:.3f}", mq, typ, dist,
                                        "yes" if par else "no", len(hit),
                                        ",".join(hit) if hit else "NA"])) + "\n")

    cands = [b for b in blocks if b[12]]
    with open(a.par_bed, "w") as o:
        for b in cands:
            o.write(f"{b[0]}\t{b[1] - 1}\t{b[2]}\n")

    # merge PAR candidates that continue each other: same sequences and strand, colinear on both
    # chromosomes, with a gap of at most --par-merge-gap bases on each
    groups = []
    for b in sorted(cands, key=lambda b: (b[0], b[1])):
        if groups:
            p = groups[-1][-1]
            ygap = b[1] - p[2] - 1
            if b[3] == "+":
                xgap, colinear = b[5] - p[6] - 1, b[5] >= p[5]
            else:
                xgap, colinear = p[5] - b[6] - 1, b[5] <= p[5]
            if ((b[0], b[4], b[3]) == (p[0], p[4], p[3]) and colinear
                    and ygap <= a.par_merge_gap and xgap <= a.par_merge_gap):
                groups[-1].append(b)
                continue
        groups.append([b])
    with open(a.par_merged_bed, "w") as o:
        for g in groups:
            o.write(f"{g[0][0]}\t{min(x[1] for x in g) - 1}\t{max(x[2] for x in g)}\t{len(g)}\t"
                    f"{g[0][4]}\t{min(x[5] for x in g) - 1}\t{max(x[6] for x in g)}\n")

    y_cov = sum(union_length(v) for v in qint.values())
    x_cov = sum(union_length(v) for v in tint.values())
    y_len, x_len = sum(qlens.values()), sum(tlens.values())
    tot_al = sum(b[7] for b in blocks)
    w_id = sum(b[7] * b[8] for b in blocks) / tot_al if tot_al else 0
    print(f"Blocks table written to {a.out}")
    print(f"  blocks >= {a.min_block} bp: {len(blocks)}")
    if y_len:
        print(f"  Y covered by blocks: {y_cov:,} of {y_len:,} bp ({100 * y_cov / y_len:.1f}%)")
    if x_len:
        print(f"  X covered by blocks: {x_cov:,} of {x_len:,} bp ({100 * x_cov / x_len:.1f}%)")
    print(f"  length-weighted identity: {100 * w_id:.1f}%")
    print(f"PAR candidates (primary, identity >= {a.par_min_identity}, >= {a.par_min_block:,} bp): {len(cands)}")
    if not cands:
        print("  none found with these settings")
    for q, qs, qe, st, t, ts, te, al, idt, mq, typ, dist, par, hit in cands:
        print(f"  {q}:{qs:,}-{qe:,} ({st}) <-> {t}:{ts:,}-{te:,}  identity {idt:.3f}, {al:,} bp, "
              f"{dist:,} bp from nearest Y end; X genes: {','.join(hit) if hit else 'none'}")
    print(f"Merged PAR region(s) (same strand, colinear, gaps <= {a.par_merge_gap:,} bp on both chromosomes): {len(groups)}")
    for g in groups:
        ys, ye = min(x[1] for x in g), max(x[2] for x in g)
        xs, xe = min(x[5] for x in g), max(x[6] for x in g)
        gaps = [g[i + 1][1] - g[i][2] - 1 for i in range(len(g) - 1)]
        gap_str = (", gaps on Y: " + ", ".join(f"{x:,}" for x in gaps) + " bp") if gaps else ""
        print(f"  {g[0][0]}:{ys:,}-{ye:,} ({g[0][3]}) <-> {g[0][4]}:{xs:,}-{xe:,}; "
              f"{len(g)} block(s), Y span {ye - ys + 1:,} bp{gap_str}")


if __name__ == "__main__":
    main()
