
import pandas as pd

blast = pd.read_csv(
    "unmapped_nonRNA_hap2_blast.tsv",
    sep="\t",
    header=None,
    names=[
        "gene", "chromosome", "identity", "length",
        "qlen", "qstart", "qend", "sstart", "send",
        "evalue", "bitscore"
    ]
)

def calculate_coverage(group):
    intervals = sorted(
        (min(row.qstart, row.qend), max(row.qstart, row.qend))
        for row in group.itertuples()
    )

    merged = []

    for start, end in intervals:
        if not merged or start > merged[-1][1] + 1:
            merged.append([start, end])
        else:
            merged[-1][1] = max(merged[-1][1], end)

    covered = sum(end - start + 1 for start, end in merged)
    qlen = group["qlen"].max()

    return pd.Series({
        "identity": group["identity"].max(),
        "query_length": qlen,
        "covered_bp": covered,
        "coverage_percent": covered / qlen * 100,
        "num_alignments": len(group),
        "chromosomes": ",".join(sorted(group["chromosome"].unique()))
    })

summary = (
    blast.groupby("gene")
    .apply(calculate_coverage, include_groups=False)
    .reset_index()
)

summary = summary.sort_values(
    "coverage_percent", ascending=False
)

summary.to_csv("unmapped_CDS_hap2_summary.tsv", sep="\t", index=False)

print(summary.head(20).to_string(index=False))
