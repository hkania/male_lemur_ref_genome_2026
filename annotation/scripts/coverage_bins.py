import pandas as pd

# 1. Load master list (pulled from original FASTA headers)
with open("all_queried_genes.txt") as f:
    raw_list = [line.strip().split()[0] for line in f if line.strip()]

all_genes = set(raw_list)
print(f"Raw lines in master file: {len(raw_list)}")
print(f"Unique IDs in master file: {len(all_genes)}")

# 2. Load hap1 and hap2 summaries
hap1 = pd.read_csv("unmapped_CDS_hap1_summary.tsv", sep="\t")
hap2 = pd.read_csv("unmapped_CDS_hap2_summary.tsv", sep="\t")

# Combine best coverage across hap1 and hap2 for each gene
combined = pd.concat([hap1, hap2]).groupby("gene", as_index=False).agg({
    "coverage_percent": "max",
    "identity": "max"
})

# 3. Check how many of the genes pass different coverage thresholds
for cutoff in [0, 20, 50, 70, 80, 90]:
    passed = set(combined.loc[combined["coverage_percent"] >= cutoff, "gene"]) & all_genes
    missing = len(all_genes) - len(passed)
    print(f"Coverage >= {cutoff:2d}% -> Found: {len(passed):3d} / {len(all_genes)} | Missing: {missing:3d}")

# 4. Print the genes with < 50% coverage (or 0 hits)
low_or_missing = all_genes - set(combined.loc[combined["coverage_percent"] >= 50, "gene"])
print("\nGenes with < 50% coverage across both haplotypes:")
print(sorted(low_or_missing))
