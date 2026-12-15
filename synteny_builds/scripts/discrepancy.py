import pandas as pd
import re

def parse_mapping(map_str):
    """Extracts [(chrom, mb_size, orientation), ...] from a mapping string."""
    if pd.isna(map_str) or map_str == "None":
        return []
    items = []
    for part in str(map_str).split(";"):
        # Handles both 'chr_1 (162.3Mb, Inv(-))' and 'chr_1 (162.3Mb,Inv(-))'
        m = re.match(r"\s*([^\s(]+)\s*\(([0-9.]+)Mb,\s*(Fwd\(\+\)|Inv\(-\))\)", part.strip())
        if m:
            items.append((m.group(1), float(m.group(2)), m.group(3)))
    return items

def annotate_full_chain(row):
    h1_list = parse_mapping(row["Step1_Hops1_Map"])
    i1_list = parse_mapping(row["Step2_Inina1_via_Hops1"])
    i2_list = parse_mapping(row["Step2_Inina2_via_Hops1"])
    step1_flags = str(row.get("Step1_Mmur_to_Hops_Flags", ""))

    i1_i2_issues = []
    if len(i1_list) != len(i2_list):
        i1_i2_issues.append(f"Segment_Count_Diff(I1:{len(i1_list)}_vs_I2:{len(i2_list)})")

    # Compare sorted chromosome names
    i1_chrs = sorted([x[0] for x in i1_list])
    i2_chrs = sorted([x[0] for x in i2_list])
    if i1_chrs != i2_chrs:
        i1_i2_issues.append("Homolog_Name_Diff")

    # Check if corresponding segments have opposite orientations between Inina1 and Inina2
    if len(i1_list) == len(i2_list) and len(i1_list) > 0:
        for (c1, mb1, o1), (c2, mb2, o2) in zip(i1_list, i2_list):
            if o1 != o2:
                i1_i2_issues.append(f"Strand_Flip({c1}:{o1}_vs_{c2}:{o2})")

    inina_vs_inina = " | ".join(i1_i2_issues) if i1_i2_issues else "Match"


    hops_inina_issues = []
    if len(i1_list) == 0 or len(i2_list) == 0:
        hops_inina_issues.append("Missing_in_Inina")
    else:
        # Check if Inina splits a Hops1 chromosome into MORE segments than Hops1 had
        if len(i1_list) > len(h1_list) or len(i2_list) > len(h1_list):
            hops_inina_issues.append(f"Split_in_Inina(H1:{len(h1_list)}->I1:{len(i1_list)},I2:{len(i2_list)})")
        # Check if Inina fuses multiple Hops1 chromosomes into FEWER segments than Hops1 had
        elif len(i1_list) < len(h1_list) or len(i2_list) < len(h1_list):
            hops_inina_issues.append(f"Fused_in_Inina(H1:{len(h1_list)}->I1:{len(i1_list)},I2:{len(i2_list)})")

        # Check if any segment in Inina is inverted relative to Hops1
        if any(x[2] == "Inv(-)" for x in i1_list) or any(x[2] == "Inv(-)" for x in i2_list):
            hops_inina_issues.append("Orientation_Flip_vs_Hops1")

    hops_vs_inina = " | ".join(hops_inina_issues) if hops_inina_issues else "Collinear_with_Hops1"

    mmur_vs_hops = "1to1_with_Mmur" if step1_flags == "OK (1-to-1)" else step1_flags

    return pd.Series([inina_vs_inina, hops_vs_inina, mmur_vs_hops])

df = pd.read_csv("3_Full_Chain_Mmur_Hops_Inina.csv")
df[[
    "Inina1_vs_Inina2_Discrepancy",
    "Hops_vs_Inina_Discrepancy",
    "Mmur_vs_Hops_Summary"
]] = df.apply(annotate_full_chain, axis=1)

out_csv = "3_Full_Chain_Mmur_Hops_Inina_annotated.csv"
df.to_csv(out_csv, index=False)
print(f"Saved annotated full chain table: {out_csv}")
