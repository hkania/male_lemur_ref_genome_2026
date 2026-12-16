#!/usr/bin/env python3
import sys
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from scipy.interpolate import make_interp_spline

# Usage: python3 plot_position_curves.py {prefix}_sd_position_deciles.tsv {prefix}_sd_curves.png
tsv_file = sys.argv[1]
out_file = sys.argv[2] if len(sys.argv) > 2 else "position_deciles_curves.png"

df = pd.read_csv(tsv_file, sep="\t", index_col=0)

desired_order = ["Macro_>=20Mb", "Micro_<20Mb", "Sex_X", "Sex_Y", "Unplaced"]
df = df.reindex([c for c in desired_order if c in df.index])

label_map = {
    "Macro_>=20Mb": "Macro (≥ 20 Mb)",
    "Micro_<20Mb": "Micro (< 20 Mb)",
    "Sex_X": "Sex_X",
    "Sex_Y": "Sex_Y",
    "Unplaced": "Unplaced"
}
df.index = [label_map.get(c, c) for c in df.index]

palette = {
    "Macro (≥ 20 Mb)": "#0072B2",
    "Micro (< 20 Mb)": "#009E73",
    "Sex_X": "#CC79A7",
    "Sex_Y": "#D55E00",
    "Unplaced": "#7F7F7F"
}

deciles = df.columns.tolist()
x_mid = np.linspace(5, 95, len(deciles))
x_smooth = np.linspace(5, 95, 300)

fig, ax = plt.subplots(figsize=(10.5, 5.2), dpi=300)

for comp, row in df.iterrows():
    y = row.values.astype(float)
    color = palette.get(comp, "#333333")

    spline = make_interp_spline(x_mid, y, k=3)
    y_smooth = np.clip(spline(x_smooth), 0, None)

    ax.plot(x_smooth, y_smooth, label=comp, color=color, linewidth=2.4)
    ax.fill_between(x_smooth, 0, y_smooth, color=color, alpha=0.10)
    ax.scatter(x_mid, y, color=color, s=26, zorder=4, edgecolor="white", linewidth=0.6)

ax.axhline(10.0, color="#444444", linestyle="--", linewidth=1, alpha=0.7, label="Uniform expectation (10%)")

ax.set_xticks(x_mid)
ax.set_xticklabels(deciles, fontsize=10)
ax.set_xlim(2, 98)
ax.set_ylim(0, max(df.max().max() * 1.12, 15))

ax.set_xlabel("Normalized Sequence Position (5' → 3' Deciles)", fontsize=11, labelpad=8)
ax.set_ylabel("Share of Compartment SD Bases (%)", fontsize=11)
ax.set_title("Segmental Duplication Distribution Across Sequence Position", fontsize=13, fontweight="bold", pad=12)

ax.yaxis.grid(True, linestyle=":", alpha=0.5)
ax.set_axisbelow(True)
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)

ax.legend(frameon=False, ncol=3, loc="upper left", fontsize=9.5)

plt.tight_layout()
plt.savefig(out_file, dpi=300)
plt.savefig(out_file.rsplit(".", 1)[0] + ".pdf")
print(f"Saved smooth curve plot to {out_file} and PDF equivalent.")
