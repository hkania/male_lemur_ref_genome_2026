import pandas as pd

# --- Configuration ---
tsv_file = "ntSynt.k24.w1000.synteny_blocks.tsv"
maternal = "inina_hap1_full.fa"
paternal = "inina_hap2_full.fa"
hops1 = "hops_hap2_full.fa"
hops2 = "hops_hap1_full.fa"
min_block_bp = 100_000

cols = [
    "block_id", "genome", "chrom", "start", "end",
    "strand", "minimizers", "discontinuity"
]

df = pd.read_csv(tsv_file, sep="\t", names=cols, comment="#")
if str(df.iloc[0]["start"]).isalpha():
    df = df.iloc[1:].copy()

df["start"] = df["start"].astype(int)
df["end"] = df["end"].astype(int)
df["length"] = df["end"] - df["start"]

# Keep the primary (longest) alignment per block_id and genome
df_dedup = df.sort_values("length", ascending=False).drop_duplicates(subset=["block_id", "genome"])

len_piv = df_dedup.pivot(index="block_id", columns="genome", values="length").fillna(0)
chr_piv = df_dedup.pivot(index="block_id", columns="genome", values="chrom").fillna("MISSING")
str_piv = df_dedup.pivot(index="block_id", columns="genome", values="strand").fillna("MISSING")
start_piv = df_dedup.pivot(index="block_id", columns="genome", values="start").fillna(-1)
end_piv = df_dedup.pivot(index="block_id", columns="genome", values="end").fillna(-1)

merged = pd.DataFrame({
    "len_mat": len_piv[maternal], "len_pat": len_piv[paternal],
    "len_h1": len_piv[hops1],     "len_h2": len_piv[hops2],
    "chr_mat": chr_piv[maternal], "chr_pat": chr_piv[paternal],
    "chr_h1": chr_piv[hops1],     "chr_h2": chr_piv[hops2],
    "start_mat": start_piv[maternal].astype(int), "end_mat": end_piv[maternal].astype(int),
    "start_pat": start_piv[paternal].astype(int), "end_pat": end_piv[paternal].astype(int),
    "start_h1": start_piv[hops1].astype(int),     "end_h1": end_piv[hops1].astype(int),
    "start_h2": start_piv[hops2].astype(int),     "end_h2": end_piv[hops2].astype(int),
    "str_mat": str_piv[maternal], "str_pat": str_piv[paternal],
    "str_h1": str_piv[hops1],     "str_h2": str_piv[hops2],
})

# PART 1: FOUR-HAPLOTYPE STRAND ORIENTATION & INVERSION SUMMARY
# Filter to blocks >= min_block_bp across all four haplotypes
shared = merged[
    (merged["len_mat"] >= min_block_bp) &
    (merged["len_pat"] >= min_block_bp) &
    (merged["len_h1"] >= min_block_bp) &
    (merged["len_h2"] >= min_block_bp)
].copy()

def classify_4hap_inversion(row):
    m, p, h1, h2 = row["str_mat"], row["str_pat"], row["str_h1"], row["str_h2"]
    if m == p == h1 == h2:
        return "1_Collinear (All 4 match)"
    elif m != p and h1 == h2 and m == h1:
        return "2_Paternal_Inverted (Mat == Hops1 == Hops2; Pat inverted)"
    elif m != p and h1 == h2 and p == h1:
        return "3_Maternal_Inverted (Pat == Hops1 == Hops2; Mat inverted)"
    elif m != p and h1 != h2:
        return "4_Polymorphic_Inversion (Mat != Pat AND Hops1 != Hops2)"
    elif m == p and h1 == h2 and m != h1:
        return "5_Lineage_Inversion (Mat == Pat != Hops1 == Hops2)"
    elif m == p and h1 != h2:
        return "6_Hops_Only_Inversion (Mat == Pat; Hops1 != Hops2)"
    return "Other"

shared["Inversion_Status"] = shared.apply(classify_4hap_inversion, axis=1)

print(f"=== Four-Haplotype Strand Orientation Summary (Blocks >= {min_block_bp:,} bp) ===")
summary = shared.groupby("Inversion_Status").agg(
    Block_Count=("len_h1", "count"),
    Maternal_bp=("len_mat", "sum"),
    Paternal_bp=("len_pat", "sum"),
    Hops1_bp=("len_h1", "sum"),
    Hops2_bp=("len_h2", "sum")
)
print(summary.to_string())

# Detailed breakdown of all blocks where Maternal and Paternal are inverted relative to each other
het_inv = shared[shared["str_mat"] != shared["str_pat"]].copy()
het_inv = het_inv.sort_values(["chr_h1", "start_h1"])

print(f"\n=== Detailed Coordinates: Maternal vs. Paternal Inversions ({len(het_inv)} blocks) ===")
display_cols = [
    "Inversion_Status",
    "chr_h1", "start_h1", "end_h1", "str_h1",
    "chr_h2", "str_h2",
    "chr_mat", "start_mat", "end_mat", "str_mat",
    "chr_pat", "start_pat", "end_pat", "str_pat"
]
print(het_inv[display_cols].to_string())

# Per-chromosome summary of Maternal vs. Paternal inversions
print("\n=== Per-Chromosome Summary of Maternal vs. Paternal Inversions ===")
chr_inv_summary = het_inv.groupby(["chr_h1", "Inversion_Status"]).agg(
    Block_Count=("len_h1", "count"),
    Hops1_bp=("len_h1", "sum"),
    Hops2_bp=("len_h2", "sum"),
    Maternal_bp=("len_mat", "sum"),
    Paternal_bp=("len_pat", "sum")
)
print(chr_inv_summary.to_string())

# PART 2: CHROMOSOME CORRESPONDENCE ACROSS ALL FOUR HAPLOTYPES
h1_blocks = merged[merged["len_h1"] >= min_block_bp].copy()

chrom_records = []
for h1_chr, grp in h1_blocks.groupby("chr_h1"):
    h2_chrs = sorted([c for c in grp["chr_h2"].unique() if c != "MISSING"])
    mat_chrs = sorted([c for c in grp["chr_mat"].unique() if c != "MISSING"])
    pat_chrs = sorted([c for c in grp["chr_pat"].unique() if c != "MISSING"])
    
    mat_breakdown = grp[grp["chr_mat"] != "MISSING"].groupby("chr_mat")["len_mat"].sum().to_dict()
    pat_breakdown = grp[grp["chr_pat"] != "MISSING"].groupby("chr_pat")["len_pat"].sum().to_dict()
    h2_breakdown = grp[grp["chr_h2"] != "MISSING"].groupby("chr_h2")["len_h2"].sum().to_dict()
    
    status = "Symmetric"
    if len(mat_chrs) == 1 and len(pat_chrs) > 1:
        status = "Maternal_1to1 / Paternal_Split"
    elif len(pat_chrs) == 1 and len(mat_chrs) > 1:
        status = "Paternal_1to1 / Maternal_Split"
    elif len(mat_chrs) > 1 and len(pat_chrs) > 1:
        status = "Both_Focal_Split"
        
    chrom_records.append({
        "Hops1_Chrom": h1_chr,
        "Hops1_bp": grp["len_h1"].sum(),
        "Hops2_Seqs": len(h2_chrs),
        "Mat_Seqs": len(mat_chrs),
        "Pat_Seqs": len(pat_chrs),
        "Focal_Status": status,
        "Maternal_Mapping_bp": str(mat_breakdown),
        "Paternal_Mapping_bp": str(pat_breakdown),
        "Hops2_Mapping_bp": str(h2_breakdown)
    })

chrom_df = pd.DataFrame(chrom_records).sort_values("Hops1_bp", ascending=False)
print(f"\n=== Four-Haplotype Chromosome Correspondence (Hops1 Blocks >= {min_block_bp:,} bp) ===")
print(chrom_df.to_string(index=False))
