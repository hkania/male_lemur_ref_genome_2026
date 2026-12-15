import pandas as pd

# --- Configuration ---
# Update TSV paths to match your ntSynt output(s).
tsv_mmur_hops  = "ntSynt.k24.w1000.synteny_blocks.tsv"   # Must contain Mmur3.0, Hops1, Hops2
tsv_hops_inina = "ntSynt.k24.w1000.synteny_blocks.tsv"  # Must contain Hops1, Hops2, inina_hap1, inina_hap2

mmur   = "Mmur3.0_chromosomes_1-32_X.fa"
hops1  = "hops_hap1_full.fa"
hops2  = "hops_hap2_full.fa"
inina1 = "inina_hap1_full.fa"
inina2 = "inina_hap2_full.fa"

min_block_bp = 100_000
min_arm_bp   = 1_000_000

out_xlsx = "Mmur_to_Hops_to_Inina_Chain.xlsx"

cols = [
    "block_id", "genome", "chrom", "start", "end",
    "strand", "minimizers", "discontinuity"
]

tsv_cache = {}
def load_ntsynt(path):
    if path not in tsv_cache:
        df = pd.read_csv(path, sep="\t", names=cols, comment="#")
        if str(df.iloc[0]["start"]).isalpha():
            df = df.iloc[1:].copy()
        df["start"] = df["start"].astype(int)
        df["end"] = df["end"].astype(int)
        df["length"] = df["end"] - df["start"]
        tsv_cache[path] = df.sort_values("length", ascending=False).drop_duplicates(subset=["block_id", "genome"])
    return tsv_cache[path]

def longest_monotonic_bp(sub_df, dom_dir):
    coords = sub_df["start_ref"].tolist()
    weights = sub_df["length_foc"].tolist()
    n = len(coords)
    if n == 0:
        return 0
    dp = weights[:]
    for i in range(n):
        for j in range(i):
            if (dom_dir == 1 and coords[j] < coords[i]) or (dom_dir == -1 and coords[j] > coords[i]):
                if dp[j] + weights[i] > dp[i]:
                    dp[i] = dp[j] + weights[i]
    return max(dp)

def map_query_to_ref(tsv_path, query_name, ref_name):
    """Maps every chromosome in query_name onto ref_name and computes arm-level collinearity."""
    df_dedup = load_ntsynt(tsv_path)
    q_df = df_dedup[df_dedup["genome"] == query_name].set_index("block_id")
    r_df = df_dedup[df_dedup["genome"] == ref_name].set_index("block_id")

    common = q_df.join(r_df, lsuffix="_foc", rsuffix="_ref", how="inner")
    common = common[(common["length_foc"] >= min_block_bp) & (common["length_ref"] >= min_block_bp)].copy()
    common["rel_strand"] = common.apply(lambda r: 1 if r["strand_foc"] == r["strand_ref"] else -1, axis=1)

    records = []
    for (q_chr, r_chr), grp in common.groupby(["chrom_foc", "chrom_ref"]):
        q_bp = grp["length_foc"].sum()
        r_bp = grp["length_ref"].sum()
        grp = grp.sort_values("start_foc").copy()
        dom_dir = grp.groupby("rel_strand")["length_foc"].sum().idxmax()

        if q_bp >= min_arm_bp:
            same_dir = grp[grp["rel_strand"] == dom_dir]
            col_bp = longest_monotonic_bp(same_dir, dom_dir)
            is_major = True
        else:
            col_bp = 0
            is_major = False

        records.append({
            "Query_Chrom": q_chr,
            "Ref_Chrom": r_chr,
            "Is_Major": is_major,
            "Query_Start": grp["start_foc"].min(),
            "Query_End": grp["end_foc"].max(),
            "Orientation": "Inv(-)" if dom_dir == -1 else "Fwd(+)",
            "Query_bp": q_bp,
            "Ref_bp": r_bp,
            "Collinear_bp": col_bp,
            "Collinear_Pct": round(col_bp / q_bp * 100, 1) if q_bp > 0 else 0.0
        })
    return pd.DataFrame(records)

def sort_chroms(chrom_list):
    return sorted(
        chrom_list,
        key=lambda x: (not x.replace("chr", "").isdigit(), int(x.replace("chr", "")) if x.replace("chr", "").isdigit() else x)
    )

def summarize_ref_to_queries(ref_chroms, arm_dict):
    """Builds a per-reference-chromosome mapping table across 2 query haplotypes."""
    rows = []
    for r_chr in ref_chroms:
        row = {"Ref_Chrom": r_chr}
        flags = []
        split_counts = {}
        fused_haps = []

        for label, arm_df in arm_dict.items():
            sub = arm_df[arm_df["Ref_Chrom"] == r_chr]
            maj = sub[sub["Is_Major"]].sort_values("Query_bp", ascending=False)

            is_fused = any(
                arm_df[(arm_df["Query_Chrom"] == qc) & (arm_df["Is_Major"])]["Ref_Chrom"].nunique() > 1
                for qc in maj["Query_Chrom"]
            )
            if is_fused:
                fused_haps.append(label)

            col_pct = round(sub["Collinear_bp"].sum() / sub["Query_bp"].sum() * 100, 1) if sub["Query_bp"].sum() > 0 else 0.0
            desc = "; ".join([f"{r['Query_Chrom']} ({r['Query_bp']/1e6:.1f}Mb, {r['Orientation']})" for _, r in maj.iterrows()]) or "None"

            row[f"{label}_Map"] = desc
            row[f"{label}_Col_Pct"] = col_pct
            split_counts[label] = len(maj)

            if len(maj) == 0:
                flags.append(f"MISSING({label})")
            if col_pct < 90.0 and sub["Query_bp"].sum() > 0:
                flags.append(f"REARR({label}:{col_pct}%)")

        if any(c > 1 for c in split_counts.values()):
            flags.append("SPLIT(" + ",".join([f"{k}:{v}" for k, v in split_counts.items()]) + ")")
        if len(fused_haps) == len(arm_dict):
            flags.append("BOTH_FUSED")
        elif len(fused_haps) == 1:
            flags.append(f"ONE_FUSED({fused_haps[0]})")

        row["Status_Flags"] = " | ".join(flags) if flags else "OK (1-to-1)"
        rows.append(row)
    return pd.DataFrame(rows)

# STAGE 1: MMUR3.0 -> HOPS1 & HOPS2
mmur_to_h1 = map_query_to_ref(tsv_mmur_hops, hops1, mmur)
mmur_to_h2 = map_query_to_ref(tsv_mmur_hops, hops2, mmur)

mmur_chroms = sort_chroms(load_ntsynt(tsv_mmur_hops)[load_ntsynt(tsv_mmur_hops)["genome"] == mmur]["chrom"].unique())
df_stage1 = summarize_ref_to_queries(mmur_chroms, {"Hops1": mmur_to_h1, "Hops2": mmur_to_h2})
df_stage1 = df_stage1.rename(columns={"Ref_Chrom": "Mmur_Chrom"})

# STAGE 2: HOPS1 (AND HOPS2) -> ININA1 & ININA2
h1_to_i1 = map_query_to_ref(tsv_hops_inina, inina1, hops1)
h1_to_i2 = map_query_to_ref(tsv_hops_inina, inina2, hops1)

hops1_chroms = sort_chroms(load_ntsynt(tsv_hops_inina)[load_ntsynt(tsv_hops_inina)["genome"] == hops1]["chrom"].unique())
df_stage2_h1 = summarize_ref_to_queries(hops1_chroms, {"Inina1": h1_to_i1, "Inina2": h1_to_i2})
df_stage2_h1 = df_stage2_h1.rename(columns={"Ref_Chrom": "Hops1_Chrom"})

# Annotate each Hops1 chromosome with its Mmur3.0 origin for instant context
h1_mmur_origin = {}
for h1_chr, grp in mmur_to_h1[mmur_to_h1["Is_Major"]].sort_values("Query_Start").groupby("Query_Chrom"):
    h1_mmur_origin[h1_chr] = " + ".join([f"{r['Ref_Chrom']}({r['Orientation']})" for _, r in grp.iterrows()])
df_stage2_h1.insert(1, "Mmur3_Origin", df_stage2_h1["Hops1_Chrom"].map(h1_mmur_origin).fillna("Unmapped"))

# Also run Hops2 -> Inina1 & Inina2 so haplotype-specific Hops2 differences are visible
h2_to_i1 = map_query_to_ref(tsv_hops_inina, inina1, hops2)
h2_to_i2 = map_query_to_ref(tsv_hops_inina, inina2, hops2)

hops2_chroms = sort_chroms(load_ntsynt(tsv_hops_inina)[load_ntsynt(tsv_hops_inina)["genome"] == hops2]["chrom"].unique())
df_stage2_h2 = summarize_ref_to_queries(hops2_chroms, {"Inina1": h2_to_i1, "Inina2": h2_to_i2})
df_stage2_h2 = df_stage2_h2.rename(columns={"Ref_Chrom": "Hops2_Chrom"})

h2_mmur_origin = {}
for h2_chr, grp in mmur_to_h2[mmur_to_h2["Is_Major"]].sort_values("Query_Start").groupby("Query_Chrom"):
    h2_mmur_origin[h2_chr] = " + ".join([f"{r['Ref_Chrom']}({r['Orientation']})" for _, r in grp.iterrows()])
df_stage2_h2.insert(1, "Mmur3_Origin", df_stage2_h2["Hops2_Chrom"].map(h2_mmur_origin).fillna("Unmapped"))

# STAGE 3: UNIFIED END-TO-END CHAIN (MMUR -> HOPS1 -> ININA1 & ININA2)
chain_rows = []
for _, r1 in df_stage1.iterrows():
    m_chr = r1["Mmur_Chrom"]

    h1_matches = mmur_to_h1[(mmur_to_h1["Ref_Chrom"] == m_chr) & (mmur_to_h1["Is_Major"])].sort_values("Query_bp", ascending=False)
    h1_chrs = h1_matches["Query_Chrom"].tolist()

    i1_sub = h1_to_i1[(h1_to_i1["Ref_Chrom"].isin(h1_chrs)) & (h1_to_i1["Is_Major"])]
    i2_sub = h1_to_i2[(h1_to_i2["Ref_Chrom"].isin(h1_chrs)) & (h1_to_i2["Is_Major"])]

    i1_desc = "; ".join([f"{r['Query_Chrom']} ({r['Query_bp']/1e6:.1f}Mb,{r['Orientation']})" for _, r in i1_sub.iterrows()]) or "None"
    i2_desc = "; ".join([f"{r['Query_Chrom']} ({r['Query_bp']/1e6:.1f}Mb,{r['Orientation']})" for _, r in i2_sub.iterrows()]) or "None"

    chain_rows.append({
        "Mmur_Chrom": m_chr,
        "Step1_Hops1_Map": r1["Hops1_Map"],
        "Step1_Hops2_Map": r1["Hops2_Map"],
        "Step1_Mmur_to_Hops_Flags": r1["Status_Flags"],
        "Step2_Inina1_via_Hops1": i1_desc,
        "Step2_Inina2_via_Hops1": i2_desc,
    })

df_chain = pd.DataFrame(chain_rows)

# EXPORT TO CSV & EXCEL
df_stage1.to_csv("1_Mmur_to_Hops.csv", index=False)
df_stage2_h1.to_csv("2a_Hops1_to_Inina.csv", index=False)
df_stage2_h2.to_csv("2b_Hops2_to_Inina.csv", index=False)
df_chain.to_csv("3_Full_Chain_Mmur_Hops_Inina.csv", index=False)
print("Exported 4 CSV files successfully.")

try:
    with pd.ExcelWriter(out_xlsx, engine="openpyxl") as writer:
        df_chain.to_excel(writer, sheet_name="Full_Chain_Overview", index=False)
        df_stage1.to_excel(writer, sheet_name="1_Mmur_to_Hops", index=False)
        df_stage2_h1.to_excel(writer, sheet_name="2a_Hops1_to_Inina", index=False)
        df_stage2_h2.to_excel(writer, sheet_name="2b_Hops2_to_Inina", index=False)
    print(f"Exported multi-tab Excel workbook: {out_xlsx}")
except ImportError:
    print("Note: 'openpyxl' not installed; open the 4 generated .csv files directly in Excel.")
