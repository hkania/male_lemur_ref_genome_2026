#!/usr/bin/env python3
"""Per-query summary of miniprot --gff output on your Y.

One row per query protein: its human PAR class (from the query header), number of loci,
identity, query coverage, frameshifts, internal stops, a status call and the location of
the best hit. With --par-bed (aligned PAR blocks on your Y) it also reports how much of the
best hit's span lies inside those blocks and labels it:

  PAR_block  >= 50% of the hit span inside an aligned PAR block
  PAR_gap    not PAR_block, but >= 50% inside the merged PAR region (blocks plus the gaps
             between them; needs --par-merged-bed)
  non_PAR    otherwise
"""
import argparse
import re
from collections import defaultdict


def parse(gff):
    hits = defaultdict(list)
    paf = None
    with open(gff) as f:
        for line in f:
            if line.startswith("##PAF"):
                c = line.rstrip("\n").split("\t")
                tags = {t.split(":", 2)[0]: t.split(":", 2)[2]
                        for t in c[13:] if t.count(":") >= 2}
                paf = dict(
                    q=c[1], qlen=int(c[2]), qs=int(c[3]), qe=int(c[4]),
                    strand=c[5], t=c[6], ts=int(c[8]), te=int(c[9]),
                    AS=int(tags.get("AS", 0)),
                    fs=int(tags.get("fs", 0)), st=int(tags.get("st", 0)),
                )
            elif not line.startswith("#"):
                c = line.rstrip("\n").split("\t")
                if len(c) > 8 and c[2] == "mRNA" and paf:
                    m = re.search(r"Identity=([0-9.]+)", c[8])
                    paf["ident"] = float(m.group(1)) if m else float("nan")
                    hits[paf["q"]].append(paf)
                    paf = None
    return hits


def read_query_lengths(faa):
    lens, name = {}, None
    with open(faa) as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith(">"):
                name = line[1:].split()[0]
                lens[name] = 0
            elif name:
                lens[name] += len(line)
    return lens


def status(h):
    if h is None:
        return "not_detected"
    cov = (h["qe"] - h["qs"]) / h["qlen"]
    if h["fs"] > 0 or h["st"] > 0:
        return "disrupted"
    if cov >= 0.9:
        return "intact"
    if cov >= 0.5:
        return "partial"
    return "fragment"


def merge(intervals):
    out = []
    for s, e in sorted(intervals):
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def read_bed(path):
    iv = defaultdict(list)
    with open(path) as f:
        for line in f:
            c = line.rstrip("\n").split("\t")
            if len(c) >= 3:
                iv[c[0]].append((int(c[1]), int(c[2])))
    return {k: merge(v) for k, v in iv.items()}


def frac_inside(h, regions):
    length = h["te"] - h["ts"]
    if length <= 0:
        return 0.0
    cov = sum(max(0, min(h["te"], e) - max(h["ts"], s)) for s, e in regions.get(h["t"], []))
    return cov / length


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--queries", required=True)
    ap.add_argument("--y", required=True, help="miniprot --gff output on your Y")
    ap.add_argument("--par-bed", help="aligned PAR blocks on your Y (BED, may be empty)")
    ap.add_argument("--par-merged-bed", help="merged PAR region(s) on your Y (BED, may be empty)")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    qlens = read_query_lengths(a.queries)
    yh = parse(a.y)
    blocks = read_bed(a.par_bed) if a.par_bed else None
    merged = read_bed(a.par_merged_bed) if a.par_merged_bed else None

    cols = ["gene", "human_PAR", "query_protein", "qlen", "n_loci_Y", "identity", "q_coverage",
            "frameshifts", "internal_stops", "status", "Y_location"]
    if blocks is not None:
        cols += ["PAR_block_frac", "PAR_span_frac", "region"]

    by_status = defaultdict(int)
    by_class = defaultdict(int)
    with open(a.out, "w") as o:
        o.write("\t".join(cols) + "\n")
        for q in sorted(qlens):
            gene, hcls, prot = (q.split("|") + ["", "", ""])[:3]
            hs = sorted(yh.get(q, []), key=lambda h: -h["AS"])
            best = hs[0] if hs else None
            st = status(best)
            region = "NA"
            if best:
                cov = (best["qe"] - best["qs"]) / best["qlen"]
                loc = f'{best["t"]}:{best["ts"] + 1}-{best["te"]}({best["strand"]})'
                row = [gene, hcls, prot, qlens[q], len(hs), f'{best["ident"]:.3f}',
                       f"{cov:.2f}", best["fs"], best["st"], st, loc]
                if blocks is not None:
                    fb = frac_inside(best, blocks)
                    fm = frac_inside(best, merged) if merged is not None else fb
                    region = "PAR_block" if fb >= 0.5 else ("PAR_gap" if fm >= 0.5 else "non_PAR")
                    row += [f"{fb:.2f}", f"{fm:.2f}", region]
            else:
                row = [gene, hcls, prot, qlens[q], 0, "NA", "NA", "NA", "NA", st, "NA"]
                if blocks is not None:
                    row += ["NA", "NA", "NA"]
            by_status[(st, region)] += 1
            if st != "not_detected":
                by_class[(hcls, region)] += 1
            o.write("\t".join(map(str, row)) + "\n")

    print(f"Table written to {a.out}")
    print("  status / region:")
    for (st, region), n in sorted(by_status.items()):
        print(f"    {st:13s} {region:10s} {n}")
    if blocks is not None:
        print("  detected genes, human PAR class vs region on your Y:")
        for (hcls, region), n in sorted(by_class.items()):
            print(f"    human {hcls:7s} -> {region:10s} {n}")


if __name__ == "__main__":
    main()
