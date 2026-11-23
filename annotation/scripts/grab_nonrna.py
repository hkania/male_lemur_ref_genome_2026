
import re
from urllib.parse import unquote

hap1_file = "../hops_hap1/unmapped_features_hops_hap1.txt"
hap2_file = "unmapped_features_hops_hap2.txt"
reference_gff = "GCF_040939455.1/genomic.gff"

def read_unmapped(filename):
    ids = set()
    with open(filename) as f:
        for line in f:
            line = line.strip()
            if line and not line.startswith("#"):
                ids.add(line.split()[0])
    return ids

hap1 = read_unmapped(hap1_file)
hap2 = read_unmapped(hap2_file)

all_unmapped = hap1.union(hap2)

non_rna = []
unknown = []

with open(reference_gff) as f:
    for line in f:
        if line.startswith("#"):
            continue

        fields = line.strip().split("\t")

        if len(fields) != 9 or fields[2] != "gene":
            continue

        chrom = fields[0]
        start = int(fields[3]) - 1
        end = int(fields[4])
        strand = fields[6]

        attrs = dict(
            item.split("=", 1)
            for item in fields[8].split(";")
            if "=" in item
        )

        gene_id = unquote(attrs.get("ID", ""))

        biotype = (
            attrs.get("gene_biotype")
            or attrs.get("biotype")
            or ""
        ).lower()

        if gene_id not in all_unmapped:
            continue

        if not biotype or biotype == "unknown":
            unknown.append(gene_id)
            continue

        if "rna" in biotype:
            continue

        non_rna.append((chrom, start, end, gene_id, 0, strand))

with open("nonRNA_unmapped_genes.bed", "w") as out:
    for record in non_rna:
        out.write("\t".join(map(str, record)) + "\n")

print("===== NON-RNA UNMAPPED GENES =====")
print(f"Unique unmapped features: {len(all_unmapped)}")
print(f"Non-RNA genes extracted: {len(non_rna)}")
print(f"Unknown biotype genes: {len(unknown)}")
print(f"RNA genes excluded: {len(all_unmapped) - len(non_rna) - len(unknown)}")
