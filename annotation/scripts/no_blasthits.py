import pandas as pd

genes = []

with open("unmapped_genes_CDS.fa") as f:
    for line in f:
        if line.startswith(">"):
            gene_id = line[1:].strip().split("|")[0]
            genes.append(gene_id)

# Genes with BLAST hits
summary = pd.read_csv(
    "unmapped_CDS_hap2_summary.tsv",
    sep="\t"
)

# Remove transcript IDs from BLAST summary
summary["gene_id"] = summary["gene"].str.split("|").str[0]

found = set(summary["gene_id"])
all_genes = set(genes)

missing = sorted(all_genes - found)

print("Total genes:", len(all_genes))
print("Genes with BLAST hits:", len(all_genes & found))
print("Genes without BLAST hits:", len(missing))

with open("genes_without_blast_hits_hap2.txt", "w") as f:
    for gene in missing:
        f.write(gene + "\n")
