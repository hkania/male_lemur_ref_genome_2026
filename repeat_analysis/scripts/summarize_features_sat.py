#!/usr/bin/env python3
import sys
import pandas as pd
import numpy as np
from concurrent.futures import ProcessPoolExecutor

genome_file = sys.argv[1]
callable_bed = sys.argv[2]
feature_bed = sys.argv[3]
out_prefix = sys.argv[4]
n_perm = int(sys.argv[5]) if len(sys.argv) > 5 else 1000
n_workers = int(sys.argv[6]) if len(sys.argv) > 6 else 8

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
call_df = call_df[call_df["chr"].isin(chr_comp)].copy()
call_df["acgt_len"] = call_df["e"] - call_df["s"]
call_df["comp"] = call_df["chr"].map(chr_comp)

acgt_per_chr = call_df.groupby("chr")["acgt_len"].sum().reindex(gdf["chr"], fill_value=0).reset_index()
gdf = gdf.merge(acgt_per_chr, on="chr")

comp_denom = gdf.groupby("compartment")[["total_len", "acgt_len"]].sum()
comp_names = list(comp_denom.index)
comp_to_idx = {c: i for i, c in enumerate(comp_names)}
genome_acgt = comp_denom["acgt_len"].sum()

obs_df = pd.read_csv(feature_bed, sep="\t", header=None, usecols=[0, 1, 2], names=["chr", "s", "e"])
obs_df = obs_df[obs_df["chr"].isin(chr_comp)].copy()
obs_df["bp"] = obs_df["e"] - obs_df["s"]
obs_df["comp"] = obs_df["chr"].map(chr_comp)
obs_bp = obs_df.groupby("comp")["bp"].sum().reindex(comp_names, fill_value=0)
obs_genome_bp = obs_bp.sum()
obs_genome_acgt_pct = obs_genome_bp / genome_acgt

feat_lengths = np.sort(obs_df["bp"].values)[::-1]

seg_lengths = call_df["acgt_len"].values
seg_comps = np.array([comp_to_idx[c] for c in call_df["comp"]])
seg_cum = np.cumsum(seg_lengths)
total_callable = seg_cum[-1]

def run_chunk(seeds):
    results = np.zeros((len(seeds), len(comp_names)), dtype=np.int64)
    for row_idx, seed in enumerate(seeds):
        rng = np.random.default_rng(seed)
        # For very large arrays (> max segment), cap at largest segment
        max_seg = seg_lengths.max()
        capped_lens = np.minimum(feat_lengths, max_seg)
        
        pos = rng.integers(0, total_callable, size=len(capped_lens))
        seg_idx = np.searchsorted(seg_cum, pos, side="right")
        
        invalid = capped_lens > seg_lengths[seg_idx]
        while np.any(invalid):
            n_inv = np.sum(invalid)
            new_pos = rng.integers(0, total_callable, size=n_inv)
            new_idx = np.searchsorted(seg_cum, new_pos, side="right")
            seg_idx[invalid] = new_idx
            invalid = capped_lens > seg_lengths[seg_idx]
            
        np.add.at(results[row_idx], seg_comps[seg_idx], capped_lens)
    return results

print(f"Running {n_perm} fast parallel permutations across {n_workers} workers for {len(feat_lengths)} intervals...")
seeds = [42 + i for i in range(n_perm)]
chunks = np.array_split(seeds, n_workers)

with ProcessPoolExecutor(max_workers=n_workers) as ex:
    perm_matrix = np.vstack(list(ex.map(run_chunk, chunks)))

rows = []
for idx, c in enumerate(comp_names):
    tot_l = comp_denom.loc[c, "total_len"]
    acgt_l = comp_denom.loc[c, "acgt_len"]
    ob = obs_bp[c]
    
    acgt_pct = (ob / acgt_l) * 100.0 if acgt_l > 0 else 0.0
    fe_acgt = (ob / acgt_l) / obs_genome_acgt_pct if (acgt_l > 0 and obs_genome_acgt_pct > 0) else 0.0
    
    rest_acgt = genome_acgt - acgt_l
    rest_bp = obs_genome_bp - ob
    rest_rate = rest_bp / rest_acgt if rest_acgt > 0 else 0.0
    fe_loo = (ob / acgt_l) / rest_rate if (acgt_l > 0 and rest_rate > 0) else 0.0
    
    p_arr = perm_matrix[:, idx]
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
