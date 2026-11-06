#!/usr/bin/env python3
"""
Figure 4R: CPA1/CPEP and PRSS1/CPEP immunofluorescence quantification.

Starts from the per-cell / per-islet outputs of the SpatialProteomics (v0.7.7) +
Cellpose (v4.0.7) segmentation, which used manual thresholds per channel and image.

Inputs (relative to this script's directory):
  CJ462 Cell Dataframes/*_Zproj_dataframe.csv  one row per segmented cell (CPA1 stain);
                                                CPEP_binarized and CPA1_binarized are 0/1
  PRSS1_IF/cpep_PRSS_total.csv                  one row per islet field (PRSS1 stain):
                                                CPEP+ count and PRSS1+CPEP+ count
  PRSS1_IF/thresholds CJT557.xlsx               manual thresholds (PRSS1; not read here)

Definition (per donor):
  fraction = sum(marker+CPEP+ cells) / sum(CPEP+ cells), pooled across islet fields.

Statistics:
  one value per donor; ND vs T2D compared by unpaired two-sided Welch's t-test.

Outputs:
  IF_islet_level_counts.tsv                  per-islet counts, both markers (QC)
  Fig4R_IF_quantification.tsv                donor-level Source Data for Figure 4R
  Figure4R_IF_validation_CPA1_PRSS1.pdf/.png
"""

import re
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats

BASE = Path(__file__).resolve().parent
CPA1_DIR = BASE / "CJ462 Cell Dataframes"
PRSS1_FILE = BASE / "PRSS1_IF" / "cpep_PRSS_total.csv"

# CPA1 filenames drop a leading zero for two donors; use the 5-digit IDs everywhere
ID_FIX = {"ND0202": "ND00202", "ND8838": "ND08838"}

DISEASE = {
    "ND00202": "ND", "ND09258": "ND", "ND11183": "ND", "ND13069": "ND", "ND13819": "ND",
    "ND08838": "T2D", "ND09756": "T2D", "ND139817": "T2D", "ND14070": "T2D",
    "ND15112": "T2D", "ND18553": "T2D",
}


def parse(name):
    donor = re.search(r"(ND\d+)", name).group(1)
    islet = re.search(r"islet[_ ](\d+)", name)
    return ID_FIX.get(donor, donor), int(islet.group(1)) if islet else None


# ---------------------------------------------------------------------------
# 1. CPA1: count cells per islet from per-cell tables
# ---------------------------------------------------------------------------
rows = []
files = sorted(CPA1_DIR.glob("*_dataframe.csv"))
assert len(files) == 133, f"expected 133 CPA1 islet files, found {len(files)}"
for f in files:
    d = pd.read_csv(f)
    for col in ("CPEP_binarized", "CPA1_binarized"):
        assert d[col].isin([0, 1]).all(), f"{f.name}: {col} not binary"
    donor, islet = parse(f.stem)
    cpep = d["CPEP_binarized"] == 1
    rows.append({
        "marker": "CPA1", "sample": donor, "islet": islet, "file": f.name,
        "CPEP_positive": int(cpep.sum()),
        "marker_CPEP_double_positive": int((cpep & (d["CPA1_binarized"] == 1)).sum()),
        "total_cells": len(d),
    })
cpa1_islets = pd.DataFrame(rows)

# ---------------------------------------------------------------------------
# 2. PRSS1: per-islet counts already tabulated by the segmentation step
# ---------------------------------------------------------------------------
p = pd.read_csv(PRSS1_FILE)
p = p[p["filename"].str.contains("islet", na=False)].copy()
p[["sample", "islet"]] = p["filename"].apply(lambda x: pd.Series(parse(x)))
assert (p["double_positive"] <= p["CPEP"]).all(), "double-positive exceeds CPEP+"
assert (p[["CPEP", "double_positive"]] >= 0).all().all()
prss1_islets = pd.DataFrame({
    "marker": "PRSS1", "sample": p["sample"], "islet": p["islet"], "file": p["filename"],
    "CPEP_positive": p["CPEP"].astype(int),
    "marker_CPEP_double_positive": p["double_positive"].astype(int),
    "total_cells": p["Total_cells"].astype(int),
})

islets = pd.concat([cpa1_islets, prss1_islets], ignore_index=True)
islets["Group"] = islets["sample"].map(DISEASE)
assert islets["Group"].notna().all(), islets.loc[islets["Group"].isna(), "sample"].unique()
islets.sort_values(["marker", "sample", "islet"]).to_csv(
    BASE / "IF_islet_level_counts.tsv", sep="\t", index=False)

# ---------------------------------------------------------------------------
# 3. Donor level: pool counts across islets, then compute the fraction
# ---------------------------------------------------------------------------
donor = (islets.groupby(["marker", "sample", "Group"], as_index=False)
         .agg(n_islets=("file", "count"),
              CPEP_positive=("CPEP_positive", "sum"),
              marker_CPEP_double_positive=("marker_CPEP_double_positive", "sum")))
donor["fraction"] = donor["marker_CPEP_double_positive"] / donor["CPEP_positive"]
donor = donor.sort_values(["marker", "Group", "sample"])

n = donor.groupby(["marker", "Group"]).size()
assert n[("CPA1", "ND")] == 5 and n[("CPA1", "T2D")] == 6
assert n[("PRSS1", "ND")] == 4 and n[("PRSS1", "T2D")] == 5

donor.to_csv(BASE / "Fig4R_IF_quantification.tsv", sep="\t", index=False)

# ---------------------------------------------------------------------------
# 4. Statistics: Welch's t-test, one value per donor
# ---------------------------------------------------------------------------
res = {}
for m in ("CPA1", "PRSS1"):
    nd = donor.query("marker == @m and Group == 'ND'")["fraction"].values
    t2d = donor.query("marker == @m and Group == 'T2D'")["fraction"].values
    t, pv = stats.ttest_ind(nd, t2d, equal_var=False)
    res[m] = (nd, t2d, pv)
    print(f"{m}: ND n={len(nd)} mean={100*nd.mean():.1f}%  "
          f"T2D n={len(t2d)} mean={100*t2d.mean():.1f}%  Welch t={t:.3f} P={pv:.4g}")


def stars(pv):
    return "****" if pv < 1e-4 else "***" if pv < 1e-3 else "**" if pv < 0.01 \
        else "*" if pv < 0.05 else "ns"


# ---------------------------------------------------------------------------
# 5. Figure 4R
# ---------------------------------------------------------------------------
palette = ["#F8766D", "#619CFF"]
rng = np.random.default_rng(123)
fig, axes = plt.subplots(1, 2, figsize=(7.0, 5.0), sharey=True)

for ax, m in zip(axes, ("CPA1", "PRSS1")):
    nd, t2d, pv = res[m]
    bp = ax.boxplot([nd, t2d], positions=[1, 2], widths=0.5, patch_artist=True,
                    showfliers=False,
                    medianprops={"color": "black", "linewidth": 1.5},
                    boxprops={"edgecolor": "black", "linewidth": 1.2},
                    whiskerprops={"color": "black", "linewidth": 1.2},
                    capprops={"color": "black", "linewidth": 1.2})
    for patch, col in zip(bp["boxes"], palette):
        patch.set_facecolor(col)
    for x, vals in zip([1, 2], [nd, t2d]):
        ax.scatter(x + rng.uniform(-0.07, 0.07, len(vals)), vals,
                   color="black", s=45, alpha=0.75, zorder=3)
    y, h = 1.025, 0.015
    ax.plot([1, 1, 2, 2], [y - h, y, y, y - h], color="black", linewidth=1.2)
    ax.text(1.5, y + 0.005, stars(pv), ha="center", va="bottom",
            fontsize=16, fontweight="bold")
    ax.set_xticks([1, 2], ["ND", "T2D"])
    ax.set_title(m, fontsize=13, fontweight="bold")
    ax.set_ylim(0, 1.10)
    ax.tick_params(axis="both", labelsize=11)
    for tick in ax.get_xticklabels() + ax.get_yticklabels():
        tick.set_fontweight("bold")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

axes[0].set_ylabel("CPEP+ cells co-expressing acinar marker (fraction)",
                   fontsize=12, fontweight="bold")
plt.tight_layout()
for ext in ("pdf", "png"):
    plt.savefig(BASE / f"Figure4R_IF_validation_CPA1_PRSS1.{ext}", dpi=300,
                bbox_inches="tight")
print("Saved Figure 4R, Fig4R_IF_quantification.tsv and IF_islet_level_counts.tsv")
