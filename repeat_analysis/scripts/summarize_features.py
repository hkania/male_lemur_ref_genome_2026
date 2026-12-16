#!/usr/bin/env python3
import sys
import subprocess
import io
import pandas as pd
import numpy as np

genome_file = sys.argv[1]
callable_bed = sys.argv[2]
gaps_bed = sys.argv[3]
feature_bed = sys.argv[4]
out_prefix = sys.argv[5]
n_perm = int(sys.argv[6]) if len(sys.argv) > 6 else 1000

def classify_chr(name, length):
    u = name.upper()
    if "CHROMOSOME_X" in u or u in ["CHRX", "X"]:
        return "Sex_X"
    if "CHROMOSOME_Y" in u or u in ["CHRY", "Y"]:
        return "Sex_Y"
    if "CHROMOSOME_" in u or u.startswith("CHR"):
        return "Macro_>=20Mb" if length >= 20_000_000 else "Micro_<20Mb"
    return "Unplaced"

gdf = pd.read_csv(genome_file, sep="\t", header=None, names=["chr", "total_len"])
gdf["compartment"] = [classify_chr(c, l) for c, l in zip(gdf["chr"], gdf["total_len"])]
chr_comp = dict(zip(gdf["chr"], gdf["compartment"]))

call_df = pd.read_csv(callable_bed, sep="\t", header=None, usecols=[0, 1, 2], names=["chr", "s", "e"])
call_df["acgt_len"] = call_df["e"] - call_df["s"]
acgt_per_chr = call_df.groupby("chr")["acgt_len"].sum().reindex(gdf["chr"], fill_value=0).reset_index()
gdf = gdf.merge(acgt_per_chr, on="chr")

comp_denom = gdf.groupby("compartment")[["total_len", "acgt_len"]].sum()
genome_acgt = comp_denom["acgt_len"].sum()
genome_total = comp_denom["total_len"].sum()

def count_bp_by_comp(bed_df):
    bed_df = bed_df[bed_df["chr"].isin(chr_comp)].copy()
    bed_df["bp"] = bed_df["e"] - bed_df["s"]
    bed_df["comp"] = bed_df["chr"].map(chr_comp)
    return bed_df.groupby("comp")["bp"].sum().reindex(comp_denom.index, fill_value=0)

obs_df = pd.read_csv(feature_bed, sep="\t", header=None, usecols=[0, 1, 2], names=["chr", "s", "e"])
obs_bp = count_bp_by_comp(obs_df)
obs_genome_bp = obs_bp.sum()
obs_genome_acgt_pct = obs_genome_bp / genome_acgt

perm_counts = {c: [] for c in comp_denom.index}
print(f"Running {n_perm} non-gap permutations for {feature_bed}...")

for i in range(n_perm):
    cmd = [
        "bedtools", "shuffle",
        "-i", feature_bed,
        "-g", genome_file,
        "-excl", gaps_bed,
        "-noOverlapping",
        "-seed", str(42 + i)
    ]
    res = subprocess.run(cmd, capture_output=True, text=True, check=True)
    shuf_df = pd.read_csv(io.StringIO(res.stdout), sep="\t", header=None, usecols=[0, 1, 2], names=["chr", "s", "e"])
    shuf_bp = count_bp_by_comp(shuf_df)
    for c in comp_denom.index:
        perm_counts[c].append(shuf_bp[c])

rows = []
for c in comp_denom.index:
    tot_l = comp_denom.loc[c, "total_len"]
    acgt_l = comp_denom.loc[c, "acgt_len"]
    ob = obs_bp[c]
    
    acgt_pct = (ob / acgt_l) * 100.0 if acgt_l > 0 else 0.0
    fe_acgt = (ob / acgt_l) / obs_genome_acgt_pct if (acgt_l > 0 and obs_genome_acgt_pct > 0) else 0.0
    
    # Leave-one-out fold-enrichment
    rest_acgt = genome_acgt - acgt_l
    rest_bp = obs_genome_bp - ob
    rest_rate = rest_bp / rest_acgt if rest_acgt > 0 else 0.0
    fe_loo = (ob / acgt_l) / rest_rate if (acgt_l > 0 and rest_rate > 0) else 0.0
    
    # Empirical permutation p-values (using +1 pseudocount so p is never strictly 0)
    p_arr = np.array(perm_counts[c])
    exp_perm_bp = p_arr.mean()
    p_enrich = (np.sum(p_arr >= ob) + 1) / (n_perm + 1)
    p_deplete = (np.sum(p_arr <= ob) + 1) / (n_perm + 1)
    p_two_sided = min(1.0, 2.0 * min(p_enrich, p_deplete))
    
    rows.append({
        "compartment": c,
        "total_bp": tot_l,
        "acgt_bp": acgt_l,
        "obs_feature_bp": ob,
        "perm_expected_bp": round(exp_perm_bp, 1),
        "acgt_pct_cov": round(acgt_pct, 4),
        "fold_enrichment_acgt": round(fe_acgt, 3),
        "fold_enrichment_leave_one_out": round(fe_loo, 3),
        "p_enriched": round(p_enrich, 5),
        "p_depleted": round(p_deplete, 5),
        "p_two_sided": round(p_two_sided, 5)
    })

out_df = pd.DataFrame(rows)
out_df.to_csv(f"{out_prefix}_nongap_enrichment_perm.tsv", sep="\t", index=False)
print(out_df.to_string(index=False))
