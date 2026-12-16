#!/usr/bin/env python3
import sys
import re
import pandas as pd

# Usage: python3 find_unplaced_sex_satellites.py {prefix}.genome repeatmasker.bed {prefix}_sex_all_partner_contigs.tsv {prefix}_unplaced_sex_sat *.dat
genome_file = sys.argv[1]
rm_bed_file = sys.argv[2]
sex_contigs_tsv = sys.argv[3]
out_prefix = sys.argv[4]
dat_files = sys.argv[5:]

gdf = pd.read_csv(genome_file, sep="\t", header=None, names=["chr", "len"])
def get_comp(c):
    u = str(c).upper()
    if "CHROMOSOME_X" in u or u in ["CHRX", "X"]:
        return "Sex_X"
    if "CHROMOSOME_Y" in u or u in ["CHRY", "Y"]:
        return "Sex_Y"
    if u.startswith("CHROMOSOME_") or u.startswith("CHR"):
        return "Autosome"
    return "Unplaced"

gdf["comp"] = gdf["chr"].map(get_comp)
chr_comp = dict(zip(gdf["chr"], gdf["comp"]))
chr_len = dict(zip(gdf["chr"], gdf["len"]))

rm = pd.read_csv(rm_bed_file, sep="\t", header=None, usecols=[0, 1, 2, 3, 4],
                 names=["chr", "start", "end", "family", "rclass"])
rm = rm[rm["rclass"].astype(str).str.startswith("Satellite") & rm["chr"].isin(chr_comp)].copy()
rm["bp"] = rm["end"] - rm["start"]
rm["comp"] = rm["chr"].map(chr_comp)

trf_rows = []
for df_path in dat_files:
    curr_chr = None
    with open(df_path) as fh:
        for line in fh:
            if line.startswith("Sequence:"):
                curr_chr = line.split()[1]
            elif line.startswith("@"):
                curr_chr = line[1:].split()[0]
            elif line and line[0].isdigit() and curr_chr in chr_comp:
                parts = line.split()
                if len(parts) >= 15:
                    st, en, period = int(parts[0]) - 1, int(parts[1]), int(parts[2])
                    consensus = parts[13]
                    if period >= 10 and (en - st) >= 500:
                        trf_rows.append({
                            "chr": curr_chr, "start": st, "end": en, "bp": en - st,
                            "family": f"TRF_period_{period}bp:{consensus[:20]}",
                            "comp": chr_comp[curr_chr]
                        })

trf_df = pd.DataFrame(trf_rows) if trf_rows else pd.DataFrame(columns=["chr", "start", "end", "bp", "family", "comp"])
all_sat = pd.concat([rm[["chr", "start", "end", "bp", "family", "comp"]], trf_df], ignore_index=True)

fam_comp = all_sat.groupby(["family", "comp"])["bp"].sum().unstack(fill_value=0)
for col in ["Autosome", "Sex_X", "Sex_Y", "Unplaced"]:
    if col not in fam_comp.columns:
        fam_comp[col] = 0

fam_comp["assembled_total"] = fam_comp["Autosome"] + fam_comp["Sex_X"] + fam_comp["Sex_Y"]
fam_comp["sex_share_of_assembled"] = (fam_comp["Sex_X"] + fam_comp["Sex_Y"]) / fam_comp["assembled_total"].replace(0, pd.NA)
fam_comp.to_csv(f"{out_prefix}_satellite_families_by_compartment.tsv", sep="\t")

# Families where >= 50% of assembled copies sit on Sex_X or Sex_Y (or absent from autosomes)
sex_fams = set(fam_comp[
    ((fam_comp["Sex_X"] + fam_comp["Sex_Y"]) > 0) &
    ((fam_comp["sex_share_of_assembled"] >= 0.50) | (fam_comp["Autosome"] == 0))
].index)

unplaced_sat = all_sat[all_sat["comp"] == "Unplaced"].copy()
unplaced_sat["is_sex_fam"] = unplaced_sat["family"].isin(sex_fams)

sd_map = {}
if sex_contigs_tsv != "NONE":
    sc = pd.read_csv(sex_contigs_tsv, sep="\t")
    for _, r in sc.iterrows():
        sd_map[r["partner_chr"]] = (r["matched_sex_chr"], r["pct_contig_shared_id98"], r["contig_classification"])

summary_rows = []
for chr_name, grp in unplaced_sat.groupby("chr"):
    tot_len = chr_len.get(chr_name, 0)
    sat_bp = grp["bp"].sum()
    sex_fam_bp = grp[grp["is_sex_fam"]]["bp"].sum()
    top_fams = ", ".join(grp.groupby("family")["bp"].sum().sort_values(ascending=False).head(3).index)
    
    sd_chr, sd_pct98, sd_verdict = sd_map.get(chr_name, ("None", 0.0, "No_SD_Link"))
    
    reasons = []
    if sd_pct98 >= 10.0 or sd_verdict == "Likely_Unplaced_Sex_Contig":
        reasons.append(f"SD_Homology({sd_chr}:{sd_pct98}%)")
    if sex_fam_bp >= 5000 or (sat_bp > 0 and (sex_fam_bp / sat_bp) >= 0.50):
        reasons.append("Sex_Specific_Sat_Family")
        
    summary_rows.append({
        "contig": chr_name,
        "contig_len_bp": tot_len,
        "total_sat_bp": sat_bp,
        "pct_contig_sat": round(sat_bp / tot_len * 100.0, 2) if tot_len > 0 else 0.0,
        "sex_specific_sat_bp": sex_fam_bp,
        "sd_matched_sex_chr": sd_chr,
        "sd_pct_shared_id98": sd_pct98,
        "top_satellite_families": top_fams,
        "candidate_flag": ";".join(reasons) if reasons else "Unassigned_or_Autosomal_Sat"
    })

res_df = pd.DataFrame(summary_rows).sort_values(by=["candidate_flag", "total_sat_bp"], ascending=[True, False])
res_df.to_csv(f"{out_prefix}_unplaced_sat_candidates.tsv", sep="\t", index=False)

flagged = res_df[res_df["candidate_flag"] != "Unassigned_or_Autosomal_Sat"]
print(f"Found {len(flagged)} unplaced satellite contigs linked to sex chromosomes -> {out_prefix}_unplaced_sat_candidates.tsv")
print(flagged.head(20).to_string(index=False))
