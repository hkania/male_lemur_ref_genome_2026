import pandas as pd
import os

# --- Configuration ---
tsv_file = "ntSynt.k24.w1000.synteny_blocks.tsv"
hops1 = "hops_hap2_full.fa"
hops2 = "hops_hap1_full.fa"
mmur = "Mmur3.0_chromosomes_1-32_X.fa"

fai_files = {
    hops1: "hops_hap2_full.fa.fai",
    hops2: "hops_hap1_full.fa.fai",
    mmur: "Mmur3.0_chromosomes_1-32_X.fa.fai",
}

min_block_bp = 100_000
min_arm_bp = 1_000_000

cols = [
    "block_id", "genome", "chrom", "start", "end",
    "strand", "minimizers", "discontinuity"
]

# Load synteny blocks
df = pd.read_csv(tsv_file, sep="\t", names=cols, comment="#")
if str(df.iloc[0]["start"]).isalpha():
    df = df.iloc[1:].copy()

df["start"] = df["start"].astype(int)
df["end"] = df["end"].astype(int)
df["length"] = df["end"] - df["start"]

# Keep primary (longest) entry per block_id and genome
df_dedup = df.sort_values("length", ascending=False).drop_duplicates(subset=["block_id", "genome"])

# Load assembly sizes from .fai if available
genome_sizes = {}
for g, path in fai_files.items():
    if path and os.path.exists(path):
        fai = pd.read_csv(path, sep="\t", names=["chrom", "length", "offset", "linebases", "linewidth"])
        genome_sizes[g] = int(fai["length"].sum())
    else:
        genome_sizes[g] = None

def longest_monotonic_bp_both(sub_df, dom_dir):
    """Returns (collinear_focal_bp, collinear_ref_bp) for the max-weight monotonic block chain."""
    coords = sub_df["start_ref"].tolist()
    w_foc = sub_df["length_foc"].tolist()
    w_ref = sub_df["length_ref"].tolist()
    n = len(coords)
    if n == 0:
        return 0, 0
    dp_foc = w_foc[:]
    dp_ref = w_ref[:]
    for i in range(n):
        for j in range(i):
            if (dom_dir == 1 and coords[j] < coords[i]) or (dom_dir == -1 and coords[j] > coords[i]):
                if dp_foc[j] + w_foc[i] > dp_foc[i]:
                    dp_foc[i] = dp_foc[j] + w_foc[i]
                    dp_ref[i] = dp_ref[j] + w_ref[i]
    best_idx = max(range(n), key=lambda k: dp_foc[k])
    return dp_foc[best_idx], dp_ref[best_idx]

def evaluate_pair(focal_name, ref_name):
    f_df = df_dedup[df_dedup["genome"] == focal_name].set_index("block_id")
    r_df = df_dedup[df_dedup["genome"] == ref_name].set_index("block_id")

    common = f_df.join(r_df, lsuffix="_foc", rsuffix="_ref", how="inner")
    common = common[(common["length_foc"] >= min_block_bp) & (common["length_ref"] >= min_block_bp)].copy()
    common["rel_strand"] = common.apply(lambda r: 1 if r["strand_foc"] == r["strand_ref"] else -1, axis=1)

    tot_col_foc = 0
    tot_col_ref = 0

    for (foc_chr, ref_chr), grp in common.groupby(["chrom_foc", "chrom_ref"]):
        pair_foc_bp = grp["length_foc"].sum()
        grp = grp.sort_values("start_foc").copy()
        dom_dir = grp.groupby("rel_strand")["length_foc"].sum().idxmax()

        if pair_foc_bp >= min_arm_bp:
            same_dir = grp[grp["rel_strand"] == dom_dir]
            c_foc, c_ref = longest_monotonic_bp_both(same_dir, dom_dir)
            tot_col_foc += c_foc
            tot_col_ref += c_ref

    tot_syn_foc = common["length_foc"].sum()
    tot_syn_ref = common["length_ref"].sum()

    foc_size = genome_sizes.get(focal_name)
    ref_size = genome_sizes.get(ref_name)

    return {
        "Hops_Hap": focal_name,
        "Mmur_Ref": ref_name,

        "Hops_Collinear_bp": tot_col_foc,
        "Hops_Syntenic_bp": tot_syn_foc,
        "Hops_Pct_of_Syntenic": round(tot_col_foc / tot_syn_foc * 100, 2) if tot_syn_foc else 0,
        "Hops_Total_Genome_bp": foc_size if foc_size else "No .fai",
        "Hops_Pct_of_Genome": round(tot_col_foc / foc_size * 100, 2) if foc_size else "N/A",

        "Mmur_Collinear_bp": tot_col_ref,
        "Mmur_Syntenic_bp": tot_syn_ref,
        "Mmur_Pct_of_Syntenic": round(tot_col_ref / tot_syn_ref * 100, 2) if tot_syn_ref else 0,
        "Mmur_Total_Genome_bp": ref_size if ref_size else "No .fai",
        "Mmur_Pct_of_Genome": round(tot_col_ref / ref_size * 100, 2) if ref_size else "N/A",

        "Comprehensive_Syntenic_Collinearity_Pct": round(
            (tot_col_foc + tot_col_ref) / (tot_syn_foc + tot_syn_ref) * 100, 2
        ) if (tot_syn_foc + tot_syn_ref) else 0,
        "Comprehensive_Genome_Collinearity_Pct": round(
            (tot_col_foc + tot_col_ref) / (foc_size + ref_size) * 100, 2
        ) if (foc_size and ref_size) else "N/A"
    }

# Run Hops1 and Hops2 against Mmur3.0
rows = [evaluate_pair(hops1, mmur), evaluate_pair(hops2, mmur)]
report_df = pd.DataFrame(rows)

print("=== 1. HOPS COLLINEARITY WITH MMUR3.0 ===")
print(report_df[[
    "Hops_Hap", "Mmur_Ref", "Hops_Collinear_bp", "Hops_Syntenic_bp",
    "Hops_Pct_of_Syntenic", "Hops_Pct_of_Genome"
]].to_string(index=False))

print("\n=== 2. MMUR3.0 COLLINEARITY WITH HOPS ===")
print(report_df[[
    "Mmur_Ref", "Hops_Hap", "Mmur_Collinear_bp", "Mmur_Syntenic_bp",
    "Mmur_Pct_of_Syntenic", "Mmur_Pct_of_Genome"
]].to_string(index=False))

print("\n=== 3. COMPREHENSIVE REPORTABLE COLLINEARITY SUMMARY ===")
print(report_df[[
    "Hops_Hap", "Mmur_Ref",
    "Hops_Pct_of_Syntenic", "Mmur_Pct_of_Syntenic", "Comprehensive_Syntenic_Collinearity_Pct",
    "Hops_Pct_of_Genome", "Mmur_Pct_of_Genome", "Comprehensive_Genome_Collinearity_Pct"
]].to_string(index=False))

# Overall aggregate across both Hops haplotypes vs Mmur3.0
all_col_bp = report_df["Hops_Collinear_bp"].sum() + report_df["Mmur_Collinear_bp"].sum()
all_syn_bp = report_df["Hops_Syntenic_bp"].sum() + report_df["Mmur_Syntenic_bp"].sum()
print(f"\nOverall Mean Syntenic Collinearity (Both Hops Haplotypes vs. Mmur3.0): {all_col_bp / all_syn_bp * 100:.2f}%")

if all(genome_sizes.get(g) for g in [hops1, hops2, mmur]):
    all_gen_bp = report_df["Hops_Total_Genome_bp"].sum() + report_df["Mmur_Total_Genome_bp"].sum()
    print(f"Overall Mean Whole-Genome Collinearity (Both Hops Haplotypes vs. Mmur3.0): {all_col_bp / all_gen_bp * 100:.2f}%")
