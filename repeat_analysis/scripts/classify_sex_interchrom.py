#!/usr/bin/env python3
import sys
import pandas as pd

# Usage: python3 classify_sex_interchrom.py {prefix}.genome {prefix}_sd_sex_interchrom_candidates.tsv {prefix}_sex_classified
genome_file = sys.argv[1]
candidates_tsv = sys.argv[2]
out_prefix = sys.argv[3]

# Tunable thresholds
ID_HIGH = 0.99
LEN_HIGH = 10000
CONTIG_PCT_THRESH = 50.0

lens = dict(pd.read_csv(genome_file, sep="\t", header=None, names=["chr", "len"]).values)

df = pd.read_csv(candidates_tsv, sep="\t")

def is_sex_chr(name):
    u = str(name).upper()
    return ("CHROMOSOME_X" in u or "CHROMOSOME_Y" in u or u in ["CHRX", "CHRY", "X", "Y"])

# Normalize columns so sex_chr is always first and partner_chr is second
records = []
for _, r in df.iterrows():
    if is_sex_chr(r["chr1"]) and not is_sex_chr(r["chr2"]):
        s_chr, s_st, s_en = r["chr1"], r["start1"], r["end1"]
        p_chr, p_st, p_en = r["chr2"], r["start2"], r["end2"]
    elif is_sex_chr(r["chr2"]) and not is_sex_chr(r["chr1"]):
        s_chr, s_st, s_en = r["chr2"], r["start2"], r["end2"]
        p_chr, p_st, p_en = r["chr1"], r["start1"], r["end1"]
    else:
        # Both are sex chromosomes (e.g., if X and Y were in the same file)
        s_chr, s_st, s_en = r["chr1"], r["start1"], r["end1"]
        p_chr, p_st, p_en = r["chr2"], r["start2"], r["end2"]

    p_type = "Unplaced" if not str(p_chr).upper().startswith("CHROMOSOME_") else "Autosome"
    if is_sex_chr(p_chr):
        p_type = "Sex_Chr"

    records.append({
        "sex_chr": s_chr,
        "sex_start": int(s_st),
        "sex_end": int(s_en),
        "partner_chr": p_chr,
        "partner_type": p_type,
        "partner_start": int(p_st),
        "partner_end": int(p_en),
        "partner_total_len": int(lens.get(p_chr, 0)),
        "orient": r["orient"],
        "aln_len": int(r["aln_len"]),
        "identity": float(r["identity"])
    })

norm_df = pd.DataFrame(records)

# Helper to merge overlapping intervals and return non-redundant bp
def merged_bp(intervals):
    if not intervals:
        return 0
    s_int = sorted(intervals, key=lambda x: (x[0], x[1]))
    merged = [list(s_int[0])]
    for st, en in s_int[1:]:
        if st <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], en)
        else:
            merged.append([st, en])
    return sum(en - st for st, en in merged)

contig_rows = []
for (p_chr, p_type, s_chr), grp in norm_df.groupby(["partner_chr", "partner_type", "sex_chr"]):
    tot_len = lens.get(p_chr, 0)
    all_bp = merged_bp(list(zip(grp["partner_start"], grp["partner_end"])))
    
    # High-identity (>= 98%) subset
    hi_grp = grp[grp["identity"] >= 0.98]
    hi_bp = merged_bp(list(zip(hi_grp["partner_start"], hi_grp["partner_end"])))
    
    pct_all = (all_bp / tot_len * 100.0) if tot_len > 0 else 0.0
    pct_hi = (hi_bp / tot_len * 100.0) if tot_len > 0 else 0.0
    max_id = grp["identity"].max()
    max_aln = grp["aln_len"].max()

    if (max_id >= ID_HIGH and max_aln >= LEN_HIGH) or pct_hi >= CONTIG_PCT_THRESH:
        if p_type == "Unplaced":
            verdict = "Likely_Unplaced_Sex_Contig"
        elif p_type == "Autosome":
            verdict = "Potential_Autosomal_Chimera"
        else:
            verdict = "PAR_or_XY_Homology"
    else:
        verdict = "Shared_Repetitive_Region"

    contig_rows.append({
        "partner_chr": p_chr,
        "partner_type": p_type,
        "matched_sex_chr": s_chr,
        "contig_len_bp": tot_len,
        "num_alignments": len(grp),
        "max_aln_len": max_aln,
        "max_identity": round(max_id, 6),
        "shared_bp_all_sd": all_bp,
        "pct_contig_shared_all_sd": round(pct_all, 2),
        "shared_bp_id98": hi_bp,
        "pct_contig_shared_id98": round(pct_hi, 2),
        "contig_classification": verdict
    })

contig_df = pd.DataFrame(contig_rows).sort_values(
    by=["contig_classification", "pct_contig_shared_id98", "max_identity"],
    ascending=[True, False, False]
)

contig_verdict_map = dict(zip(contig_df["partner_chr"], contig_df["contig_classification"]))

def classify_row(r):
    c_verdict = contig_verdict_map.get(r["partner_chr"], "Shared_Repetitive_Region")
    if (r["identity"] >= ID_HIGH and r["aln_len"] >= LEN_HIGH) or c_verdict in ["Likely_Unplaced_Sex_Contig", "Potential_Autosomal_Chimera"]:
        if r["partner_type"] == "Unplaced":
            return "Potential_Misassembly_Unplaced_Sex_Contig"
        elif r["partner_type"] == "Autosome":
            return "Potential_Misassembly_Autosomal_Chimera"
        return "PAR_or_XY_Homology"
    return "Potential_Shared_Repetitive_Region"

norm_df["row_flag"] = norm_df.apply(classify_row, axis=1)

row_out = f"{out_prefix}_rows_flagged.tsv"
all_contigs_out = f"{out_prefix}_all_partner_contigs.tsv"
misasm_contigs_out = f"{out_prefix}_likely_sex_misassembled_contigs.tsv"

norm_df.to_csv(row_out, sep="\t", index=False)
contig_df.to_csv(all_contigs_out, sep="\t", index=False)

misasm_only = contig_df[contig_df["contig_classification"].isin(["Likely_Unplaced_Sex_Contig", "Potential_Autosomal_Chimera"])]
misasm_only.to_csv(misasm_contigs_out, sep="\t", index=False)

print(f"1. Flagged all {len(norm_df)} alignments -> {row_out}")
print(f"2. Summarized {len(contig_df)} partner contigs -> {all_contigs_out}")
print(f"3. Extracted {len(misasm_only)} likely misassembled/unplaced X/Y contigs -> {misasm_contigs_out}\n")
print("=== LIKELY UNPLACED / MISASSEMBLED SEX CHROMOSOME CONTIGS ===")
print(misasm_only.to_string(index=False))
