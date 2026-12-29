import pandas as pd

with open("all_queried_genes.txt") as f:
    all_transcripts = {line.strip().split()[0] for line in f if line.strip()}

# Check how many unique parent genes exist among the transcripts
parent_genes = {t.split("|")[0] for t in all_transcripts}
print(f"Total queried transcripts: {len(all_transcripts)}")
print(f"Unique parent genes:       {len(parent_genes)}")

hap1 = pd.read_csv("unmapped_CDS_hap1_summary.tsv", sep="\t").set_index("gene")
hap2 = pd.read_csv("unmapped_CDS_hap2_summary.tsv", sep="\t").set_index("gene")

# Compare per-haplotype vs. combined recovery at >= 50% coverage
h1_rec = set(hap1[hap1["coverage_percent"] >= 50].index) & all_transcripts
h2_rec = set(hap2[hap2["coverage_percent"] >= 50].index) & all_transcripts
both_rec = h1_rec | h2_rec

print(f"Recovered in hap1 (>=50%): {len(h1_rec)} / {len(all_transcripts)}")
print(f"Recovered in hap2 (>=50%): {len(h2_rec)} / {len(all_transcripts)}")
print(f"Recovered in EITHER hap:   {len(both_rec)} / {len(all_transcripts)}")

# Export all transcripts with < 80% max coverage across both haplotypes
rows = []
for tx in sorted(all_transcripts):
    c1 = hap1.loc[tx, "coverage_percent"] if tx in hap1.index else 0.0
    i1 = hap1.loc[tx, "identity"] if tx in hap1.index else 0.0
    chr1 = hap1.loc[tx, "chromosomes"] if tx in hap1.index else "None"
    
    c2 = hap2.loc[tx, "coverage_percent"] if tx in hap2.index else 0.0
    i2 = hap2.loc[tx, "identity"] if tx in hap2.index else 0.0
    chr2 = hap2.loc[tx, "chromosomes"] if tx in hap2.index else "None"
    
    if max(c1, c2) < 80.0:
        rows.append({
            "transcript": tx,
            "parent_gene": tx.split("|")[0],
            "hap1_cov": round(c1, 2), "hap1_id": round(i1, 2), "hap1_chr": chr1,
            "hap2_cov": round(c2, 2), "hap2_id": round(i2, 2), "hap2_chr": chr2
        })

df_missing = pd.DataFrame(rows)
df_missing.to_csv("unrecovered_below80pct_summary.tsv", sep="\t", index=False)
print("\nTranscripts with < 80% coverage across both haplotypes:")
print(df_missing.to_string(index=False))
