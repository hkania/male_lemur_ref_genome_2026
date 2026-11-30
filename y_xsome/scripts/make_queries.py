#!/usr/bin/env python3
"""Build the query protein set from GENCODE: the longest protein of every protein-coding
chrY gene, PAR and non-PAR alike. Each gene is labelled by where it lies in the human PAR:

  PAR     >= 50% of the gene span inside a PAR region, or tagged PAR by GENCODE (_PAR_Y / tag "PAR")
  edge    overlaps a PAR region but < 50% of the gene span
  nonPAR  no overlap

PAR regions are start-end positions on chrY, given with --par-regions (GRCh38 values are set in
run_Y_pipeline.sh). GENCODE v50 does not tag the PAR genes on chrY, so coordinates are needed.
Nothing about individual genes is hardcoded: every gene comes from the GTF.

Usage: make_queries.py GENCODE_GTF PC_TRANSLATIONS OUT.faa [--par-regions 10001-2781479 56887903-57217415]
Output headers: >GENE|CLASS|ENSP   (CLASS = PAR, edge or nonPAR)
"""
import argparse
import gzip
import re
from collections import Counter


def op(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def read_fasta(path):
    name, seq = None, []
    with op(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(seq)
                name, seq = line[1:], []
            else:
                seq.append(line)
    if name is not None:
        yield name, "".join(seq)


def classify(start, end, tagged, regions):
    span = end - start + 1
    inside = sum(max(0, min(end, e) - max(start, s) + 1) for s, e in regions)
    if tagged or (span > 0 and inside / span >= 0.5):
        return "PAR"
    return "edge" if inside > 0 else "nonPAR"


RANK = {"PAR": 0, "edge": 1, "nonPAR": 2}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("gtf")
    ap.add_argument("pc")
    ap.add_argument("out")
    ap.add_argument("--par-regions", nargs="*", default=[],
                    help="PAR regions on chrY as start-end (1-based, inclusive)")
    a = ap.parse_args()

    regions = []
    for r in a.par_regions:
        s, e = r.replace(",", "").split("-")
        regions.append((int(s), int(e)))
    if not regions:
        print("WARNING: no --par-regions given; only GENCODE PAR tags are used to label PAR genes")

    cls = {}
    with op(a.gtf) as f:
        for line in f:
            if line.startswith("#"):
                continue
            c = line.rstrip("\n").split("\t")
            if len(c) < 9 or c[0] not in ("chrY", "Y") or c[2] != "gene":
                continue
            attr = c[8]
            if not re.search(r'gene_(?:type|biotype) "protein_coding"', attr):
                continue
            m = re.search(r'gene_name "([^"]+)"', attr)
            if not m:
                continue
            tagged = "_PAR_Y" in attr or 'tag "PAR"' in attr
            k = classify(int(c[3]), int(c[4]), tagged, regions)
            name = m.group(1)
            if name not in cls or RANK[k] < RANK[cls[name]]:
                cls[name] = k
    n = Counter(cls.values())
    print(f"{len(cls)} protein-coding chrY genes in the GTF: "
          f"{n['PAR']} PAR, {n['edge']} edge (partly in a PAR), {n['nonPAR']} non-PAR")

    best = {}
    for header, seq in read_fasta(a.pc):
        parts = header.split("|")
        # GENCODE: ENSP|ENST|ENSG|OTTHUMG|OTTHUMT|SYMBOL-201|SYMBOL|length
        sym = parts[-2] if len(parts) >= 2 else ""
        if sym in cls and (sym not in best or len(seq) > len(best[sym][0])):
            best[sym] = (seq, parts[0])
    missing = sorted(set(cls) - set(best))
    if missing:
        print("No translation found for:", ", ".join(missing))
        print("(check the header layout of the translations file)")
    with open(a.out, "w") as o:
        for gene in sorted(best):
            seq, ensp = best[gene]
            o.write(f">{gene}|{cls[gene]}|{ensp}\n{seq}\n")
    print(f"{len(best)} proteins written to {a.out}")


if __name__ == "__main__":
    main()
