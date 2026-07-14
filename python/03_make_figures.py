"""Render provenance-backed summary figures.

This script deliberately keeps the manuscript's MATLAB-era archived quantities
separate from freshly generated Python transfer results. Numerical values are
loaded from CSV/JSON artifacts; no result arrays are embedded in this file.
"""

import csv
import json
import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


REPO_ROOT = Path(__file__).resolve().parent.parent
RESULTS = Path(os.environ.get("DRP258_OUT", REPO_ROOT / "results"))
FIGURES = Path(os.environ.get("DRP258_FIGURES", REPO_ROOT / "figures"))
LEGACY = REPO_ROOT / "legacy_matlab_outputs"
MANIFEST = REPO_ROOT / "results" / "provenance_manifest.csv"
FIGURES.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({"font.size": 10, "font.family": "serif"})


def read_csv(path):
    with Path(path).open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def require_row(rows, description, **criteria):
    for row in rows:
        if all(row.get(key) == value for key, value in criteria.items()):
            return row
    wanted = ", ".join(f"{key}={value!r}" for key, value in criteria.items())
    raise KeyError(f"Missing {description} row ({wanted})")


def manuscript_value(claim):
    row = require_row(read_csv(MANIFEST), "provenance manifest", claim=claim)
    return float(row["reported_value"])


with (RESULTS / "transfer_results.json").open(encoding="utf-8") as handle:
    transfer = json.load(handle)

brittle_rows = read_csv(LEGACY / "table_2_brittle_group_validation.csv")
bical_rows = read_csv(LEGACY / "table_3_calibrated_BI_validation.csv")

efs1_brittle = float(require_row(
    brittle_rows,
    "EFS1 brittle validation",
    Sample="EFS1",
    Scope="spatial_block_cv",
    Method="ML_bagged_trees",
)["F1"])
efs2_brittle = float(require_row(
    brittle_rows,
    "EFS2 brittle validation",
    Sample="EFS2",
    Scope="external_transfer_EFS1_to_EFS2",
    Method="ML_bagged_trees",
)["F1"])
efs1_bical = float(require_row(
    bical_rows,
    "EFS1 BIcal validation",
    Sample="EFS1",
    Scope="spatial_block_cv",
    Method="ML_bagged_trees",
)["Correlation"])
efs2_bical = float(require_row(
    bical_rows,
    "EFS2 BIcal validation",
    Sample="EFS2",
    Scope="external_transfer_EFS1_to_EFS2",
    Method="ML_bagged_trees",
)["Correlation"])


# Figure 2a: mixed-lineage manuscript summary, with explicit provenance.
fig, ax = plt.subplots(figsize=(7.2, 4.2))
groups = ["Mineral species\n(macro-F1)", "Brittle group\n(F1)", r"BI$_{cal}$ correlation"]
efs1_values = [manuscript_value("EFS1 macro-F1"), efs1_brittle, efs1_bical]
efs2_values = [float(transfer["bagged"]["macro_f1"]), efs2_brittle, efs2_bical]
x = np.arange(len(groups))
width = 0.36
bars1 = ax.bar(x - width / 2, efs1_values, width, label="EFS1 spatial-block CV", color="#3b75af", edgecolor="black", linewidth=0.5)
bars2 = ax.bar(x + width / 2, efs2_values, width, label="EFS1 → EFS2 strict transfer", color="#ef8a3a", edgecolor="black", linewidth=0.5)
for bars in (bars1, bars2):
    for bar in bars:
        ax.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 0.012, f"{bar.get_height():.3f}", ha="center", va="bottom", fontsize=9)
ax.set_ylabel("Agreement vs SMART operational reference")
ax.set_xticks(x, groups)
ax.set_ylim(0, 1.08)
ax.axhline(1.0, color="gray", linestyle=":", linewidth=0.6)
ax.legend(loc="lower left", frameon=False)
ax.set_title("Species identity degrades under transfer while prevalence-sensitive coarse metrics remain high", fontsize=10)
ax.text(0.01, -0.22, "Archived MATLAB metrics are combined with the Python strict-transfer macro-F1; see provenance_manifest.csv.", transform=ax.transAxes, fontsize=7.5, color="#555")
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(FIGURES / "figure_2a_validation_summary.png", dpi=200, bbox_inches="tight")
plt.close(fig)
print("Wrote figure_2a_validation_summary.png")


# Figure 3: archived MATLAB domain-adaptation curve.
calibration = sorted(
    read_csv(LEGACY / "table_4_domain_adaptation.csv"),
    key=lambda row: float(row["EFS2CalibrationFraction"]),
)
alphas = np.array([float(row["EFS2CalibrationFraction"]) for row in calibration])
series = {
    "Macro-F1": ("MacroF1_Mean", "-o", "#222"),
    "Quartz F1": ("QuartzF1_Mean", "-s", "#3b75af"),
    "Calcite F1": ("CalciteF1_Mean", "-^", "#c1392b"),
    "Pyrite F1": ("PyriteF1_Mean", "-D", "#7f7f7f"),
    "Brittle-group F1": ("BrittleF1_Mean", "--", "#27ae60"),
}
fig, ax = plt.subplots(figsize=(7.2, 4.4))
for label, (column, style, color) in series.items():
    values = np.array([float(row[column]) for row in calibration])
    ax.plot(alphas * 100, values, style, color=color, linewidth=2 if label in ("Macro-F1", "Brittle-group F1") else 1.5, label=label, markersize=5)
ten_percent = min(calibration, key=lambda row: abs(float(row["EFS2CalibrationFraction"]) - 0.10))
ten_x = 100 * float(ten_percent["EFS2CalibrationFraction"])
ten_y = float(ten_percent["MacroF1_Mean"])
ax.axhline(ten_y, color="gray", linestyle=":", linewidth=0.7)
ax.text(ten_x + 1, ten_y + 0.008, f"macro-F1 = {ten_y:.3f} at α={ten_x:.0f}%", fontsize=8.5, color="gray")
ax.set_xlabel("EFS2 calibration fraction α (%)")
ax.set_ylabel("F1 score")
ax.set_ylim(0.55, 1.02)
ax.legend(loc="lower right", frameon=False, fontsize=9)
ax.set_title("Archived EFS2 calibration experiment", fontsize=10)
ax.spines[["top", "right"]].set_visible(False)
ax.grid(True, axis="y", linestyle=":", alpha=0.4)
fig.tight_layout()
fig.savefig(FIGURES / "figure_3_learning_curve.png", dpi=200, bbox_inches="tight")
plt.close(fig)
print("Wrote figure_3_learning_curve.png")


# Figure 4: archived map summaries and reported bulk powder-XRD anchor.
xrd_rows = read_csv(LEGACY / "table_9_map_vs_powder_XRD.csv")
source_order = [
    ("EFS1_SMART_reference", "EFS1\nSMART"),
    ("EFS1_ML_prediction", "EFS1\nML"),
    ("EFS2_SMART_reference", "EFS2\nSMART"),
    ("EFS2_ML_prediction", "EFS2\nML\n(strict)"),
    ("Powder_XRD_anchor", "Powder\nXRD anchor"),
]
minerals = [
    ("Quartz", "Quartz", "#e1c16e"),
    ("Calcite", "Calcite", "#5c8aa8"),
    ("Pyrite", "Pyrite", "#d96b6b"),
    ("Other_or_Kaolinite", "Other / kaolinite", "#a9a9a9"),
]
fractions = {
    (row["Source"], row["Mineral"]): float(row["Percent"])
    for row in xrd_rows
}
labels = [label for _, label in source_order]
x = np.arange(len(source_order))
fig, ax = plt.subplots(figsize=(8.0, 4.4))
bottom = np.zeros(len(source_order))
for mineral_key, mineral_label, color in minerals:
    values = np.array([fractions[(source_key, mineral_key)] for source_key, _ in source_order])
    ax.bar(x, values, bottom=bottom, color=color, edgecolor="black", linewidth=0.5, label=mineral_label)
    bottom += values
ax.axvspan(2.5, 3.5, color="red", alpha=0.06)
ax.text(3.0, 105, "↑ quartz–calcite\nexchange", ha="center", fontsize=8.5, color="#c1392b")
ax.set_xticks(x, labels, fontsize=9)
ax.set_ylabel("Reported mineral fraction (%)")
ax.set_ylim(0, 115)
ax.legend(loc="upper right", frameon=False, fontsize=9, ncol=4, bbox_to_anchor=(1.0, 1.13))
ax.set_title("Map summaries and reported bulk powder-XRD anchor", fontsize=10, pad=24)
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(FIGURES / "figure_4_anchor_bars.png", dpi=200, bbox_inches="tight")
plt.close(fig)
print("Wrote figure_4_anchor_bars.png")


# Figure 5: archived FSS intervals and directly reported class probabilities.
fss_rows = read_csv(LEGACY / "table_5_FSS_uncertainty.csv")
samples = [row["Sample"] for row in fss_rows]
medians = np.array([float(row["FSS_Median"]) for row in fss_rows])
p10 = np.array([float(row["FSS_P10"]) for row in fss_rows])
p90 = np.array([float(row["FSS_P90"]) for row in fss_rows])
positions = np.arange(len(samples))
fig, axes = plt.subplots(1, 2, figsize=(10.0, 4.0))

ax = axes[0]
colors = ["#3b75af", "#ef8a3a"]
for x_pos, median, low, high, color in zip(positions, medians, p10, p90, colors):
    ax.errorbar(x_pos, median, yerr=[[median - low], [high - median]], fmt="none", ecolor=color, elinewidth=8, capsize=8, alpha=0.55)
    ax.scatter(x_pos, median, color=color, edgecolor="black", s=65, zorder=3)
    ax.text(x_pos, high + 2, f"{median:.1f}\n({low:.1f}–{high:.1f})", ha="center", fontsize=8.5)
ax.axhline(35, color="gray", linestyle="--", linewidth=0.7)
ax.axhline(65, color="gray", linestyle="--", linewidth=0.7)
ax.set_xticks(positions, samples)
ax.set_ylabel("FSS (median and P10–P90)")
ax.set_ylim(0, max(70, float(p90.max()) + 10))
ax.set_title("Archived FSS uncertainty", fontsize=10)
ax.spines[["top", "right"]].set_visible(False)

ax = axes[1]
probability_columns = [
    ("ProbabilityLow", "Low", "#c1392b"),
    ("ProbabilityModerate", "Moderate", "#f1c40f"),
    ("ProbabilityFavorable", "Favourable", "#27ae60"),
]
left = np.zeros(len(samples))
for column, label, color in probability_columns:
    values = 100 * np.array([float(row[column]) for row in fss_rows])
    ax.barh(positions, values, left=left, color=color, edgecolor="black", linewidth=0.4, label=label)
    left += values
ax.set_yticks(positions, samples)
ax.set_xlim(0, 100)
ax.set_xlabel("Assumption-conditioned scenario share (%)")
ax.set_title("Screening-class probabilities", fontsize=10)
ax.legend(loc="lower center", frameon=False, fontsize=8, ncol=3, bbox_to_anchor=(0.5, -0.22))
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(FIGURES / "figure_5_fss_uncertainty.png", dpi=200, bbox_inches="tight")
plt.close(fig)
print("Wrote figure_5_fss_uncertainty.png")

print("All provenance-backed summary figures generated.")
