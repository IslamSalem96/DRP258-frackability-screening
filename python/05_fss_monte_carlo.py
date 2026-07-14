"""
05_fss_monte_carlo.py

Computes an explicitly labelled Python sensitivity analysis:
  - Brittle-fabric connectivity index Cb (matching drp258_frackability_calibrated_pipeline.m)
  - Frackability Screening Score (FSS) by Monte Carlo propagation

Cb DEFINITION (matches original MATLAB pipeline, drp258_frackability_calibrated_pipeline.m
lines 780-855):

    brittle_mask = (P(brittle) >= brittleProbThreshold)
                 & (confidence >= confidenceThreshold)
                 & (BIcal >= favorableBIThreshold)
    Cb = largest_connected_component_pixels(brittle_mask) / total_brittle_mask_pixels

where favorableBIThreshold defaults to the median of finite BIcal values, and the
two thresholds default to 0.5 and 0.65 respectively.

FSS:
    FSS = 100 * mean(BIcal) * Cb * mean(confidence) * Tf
    Tf  = clamp(1 - 0.35*mean(Clay_cal) - 0.20*mean(OM_cal) - 0.10*mean(U), 0.45, 1.0)

Uncertainty propagation: 3000-iteration Monte Carlo with lognormal multiplicative
factors on BIcal, Cb, confidence, and Tf (sigma = 0.08).

Important: the upstream Python maps use simple K and S proxies for Clay_cal and
OM_cal. They do not reproduce the archived MATLAB calibration lineage used for
the manuscript's reported FSS values. Accordingly, this script writes outputs
with a ``python_`` prefix and must be interpreted as a sensitivity analysis.

Outputs:
    results/python_fss_cb_results.json     Cb and FSS summary per field
    figures/python_fss_monte_carlo.png     FSS Monte Carlo histograms

Usage:
    python python/05_fss_monte_carlo.py

Requires the EFS1/EFS2 full-model maps produced by 04_make_spatial_maps.py.
"""

import json
import os
import numpy as np
from pathlib import Path
from scipy.ndimage import label as cc_label
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


# ---- Parameters (match drp258_frackability_calibrated_pipeline.m) ----
BRITTLE_PROB_THRESHOLD  = 0.50
CONFIDENCE_THRESHOLD    = 0.65
T_F_CLAY_COEF           = 0.35
T_F_OM_COEF             = 0.20
T_F_U_COEF              = 0.10
T_F_CLAMP_MIN           = 0.45
T_F_CLAMP_MAX           = 1.00
MC_ITER                 = 3000
MC_SIGMA                = 0.08
FSS_LOW_THRESHOLD       = 35   # operational cutoff, see manuscript section 4.3
FSS_FAV_THRESHOLD       = 65


def compute_brittle_mask(brittle_prob, confidence, bical, valid,
                         brittle_prob_thr=BRITTLE_PROB_THRESHOLD,
                         conf_thr=CONFIDENCE_THRESHOLD,
                         favorable_bi_thr=None):
    """Build the brittle mask exactly as in the MATLAB pipeline.

    Connectivity is computed on the most favorable brittle fabric, not on all
    brittle-group pixels, to avoid saturated connectivity values when most of
    the sample is brittle.
    """
    bi_valid = bical[valid & np.isfinite(bical)]
    if favorable_bi_thr is None:
        favorable_bi_thr = float(np.median(bi_valid)) if bi_valid.size > 0 else 0.75
    mask = (brittle_prob >= brittle_prob_thr) & \
           (confidence    >= conf_thr) & \
           (bical         >= favorable_bi_thr) & \
           valid
    return mask, favorable_bi_thr


def connectivity_index(mask):
    """Cb = largest_connected_component_pixels / total_brittle_mask_pixels.

    Uses 8-connectivity. Matches MATLAB pipeline's connectedComponents().
    Returns (Cb, largest_component_pixels, total_brittle_pixels, n_components).
    """
    brittle_px = int(mask.sum())
    if brittle_px == 0:
        return 0.0, 0, 0, 0
    structure = np.array([[1, 1, 1], [1, 1, 1], [1, 1, 1]])   # 8-conn
    labelled, n_components = cc_label(mask, structure=structure)
    sizes = np.bincount(labelled.ravel())
    # sizes[0] is background; skip it
    largest_px = int(sizes[1:].max()) if n_components > 0 else 0
    cb = largest_px / brittle_px if brittle_px > 0 else 0.0
    return cb, largest_px, brittle_px, n_components


def toughness_factor(mean_clay_cal, mean_om_cal, mean_uncertainty):
    """Tf = clamp(1 - 0.35*Clay_cal - 0.20*OM_cal - 0.10*U, 0.45, 1.0)."""
    tf_raw = 1.0 - T_F_CLAY_COEF * mean_clay_cal \
                  - T_F_OM_COEF   * mean_om_cal \
                  - T_F_U_COEF    * mean_uncertainty
    return float(np.clip(tf_raw, T_F_CLAMP_MIN, T_F_CLAMP_MAX))


def fss_monte_carlo(mean_bical, cb, mean_conf, tf, n=MC_ITER, sigma=MC_SIGMA, seed=519):
    """FSS = 100 * BIcal * Cb * Conf * Tf with lognormal multiplicative perturbations."""
    rng = np.random.default_rng(seed)
    lb = rng.lognormal(0, sigma, n)
    lc = rng.lognormal(0, sigma, n)
    lf = rng.lognormal(0, sigma, n)
    lt = rng.lognormal(0, sigma, n)
    fss = 100.0 * (mean_bical * lb) * (cb * lc) * (mean_conf * lf) * (tf * lt)
    return np.clip(fss, 0.0, 100.0)


def classify_fss(fss_samples,
                 low_thr=FSS_LOW_THRESHOLD,
                 fav_thr=FSS_FAV_THRESHOLD):
    """Empirical probability mass in each band."""
    n = len(fss_samples)
    p_low = float(np.mean(fss_samples <  low_thr))
    p_mod = float(np.mean((fss_samples >= low_thr) & (fss_samples < fav_thr)))
    p_fav = float(np.mean(fss_samples >= fav_thr))
    return {"P_low": p_low, "P_moderate": p_mod, "P_favourable": p_fav}


def summarise_sample(name, brittle_prob, confidence, bical, valid,
                     clay_cal, om_cal):
    """Run the full Cb -> FSS -> Monte Carlo pipeline for one sample."""
    mask, fav_thr = compute_brittle_mask(brittle_prob, confidence, bical, valid)
    cb, large_px, brittle_px, n_comp = connectivity_index(mask)

    mean_bical = float(np.mean(bical[valid]))
    mean_conf  = float(np.mean(confidence[valid]))
    mean_unc   = 1.0 - mean_conf
    mean_clay  = float(np.mean(clay_cal[valid]))
    mean_om    = float(np.mean(om_cal[valid]))
    tf = toughness_factor(mean_clay, mean_om, mean_unc)

    fss_samples = fss_monte_carlo(mean_bical, cb, mean_conf, tf)
    p10, med, p90 = np.percentile(fss_samples, [10, 50, 90])
    bands = classify_fss(fss_samples)

    return {
        "sample":               name,
        "mean_BIcal":           round(mean_bical, 4),
        "Cb":                   round(cb, 4),
        "Cb_largest_pixels":    large_px,
        "Cb_brittle_pixels":    brittle_px,
        "Cb_n_components":      int(n_comp),
        "favorable_BI_thr":     round(fav_thr, 4),
        "mean_confidence":      round(mean_conf, 4),
        "Tf":                   round(tf, 4),
        "FSS_median":           round(float(med), 2),
        "FSS_P10":              round(float(p10), 2),
        "FSS_P90":              round(float(p90), 2),
        "P_low":                round(bands["P_low"], 4),
        "P_moderate":           round(bands["P_moderate"], 4),
        "P_favourable":         round(bands["P_favourable"], 4),
        "_fss_samples":         fss_samples,        # for plotting; not serialised
    }


def main():
    repo_root = Path(__file__).resolve().parent.parent
    results = Path(os.environ.get("DRP258_OUT", repo_root / "results"))
    figures = Path(os.environ.get("DRP258_FIGURES", repo_root / "figures"))
    results.mkdir(parents=True, exist_ok=True)
    figures.mkdir(parents=True, exist_ok=True)

    # Load EFS1 + EFS2 prediction arrays from the upstream scripts.
    # 04_make_spatial_maps.py writes both files.
    efs1_npz = results / "efs1_arrays.npz"
    efs2_npz = results / "efs2_arrays.npz"
    if not efs1_npz.exists() or not efs2_npz.exists():
        print("ERROR: missing prediction arrays. Run 04_make_spatial_maps.py first.")
        return 1

    e1 = np.load(efs1_npz)
    e2 = np.load(efs2_npz)

    s1 = summarise_sample("EFS1",
                          brittle_prob=e1["brittle_prob"],
                          confidence=e1["confidence"],
                          bical=e1["bical"],
                          valid=e1["valid"],
                          clay_cal=e1["clay_cal"],
                          om_cal=e1["om_cal"])
    s2 = summarise_sample("EFS2",
                          brittle_prob=e2["brittle_prob"],
                          confidence=e2["confidence"],
                          bical=e2["bical"],
                          valid=e2["valid"],
                          clay_cal=e2["clay_cal"],
                          om_cal=e2["om_cal"])

    out = {k: v for k, v in s1.items() if k != "_fss_samples"}, \
          {k: v for k, v in s2.items() if k != "_fss_samples"}

    payload = {
        "_note": (
            "Python sensitivity analysis using K/S proxy calibration; not the "
            "archived MATLAB lineage reported as the manuscript FSS."
        ),
        "EFS1": out[0],
        "EFS2": out[1],
    }
    output_json = results / "python_fss_cb_results.json"
    with open(output_json, "w") as f:
        json.dump(payload, f, indent=2)
    print(f"Wrote {output_json}")
    print(json.dumps(payload, indent=2))

    # Plot Monte Carlo histograms
    fig, ax = plt.subplots(figsize=(7.0, 4.0), constrained_layout=True)
    bins = np.linspace(0, 100, 51)
    ax.hist(s1["_fss_samples"], bins=bins, alpha=0.55, label="EFS1", color="#3b75af")
    ax.hist(s2["_fss_samples"], bins=bins, alpha=0.55, label="EFS2", color="#c1392b")
    ax.axvline(FSS_LOW_THRESHOLD, color="k", linestyle=":", linewidth=0.8)
    ax.axvline(FSS_FAV_THRESHOLD, color="k", linestyle=":", linewidth=0.8)
    ax.set_xlabel("Frackability Screening Score")
    ax.set_ylabel("Monte Carlo count (3000 iters)")
    ax.legend(frameon=False)
    output_figure = figures / "python_fss_monte_carlo.png"
    fig.savefig(output_figure, dpi=200)
    print(f"Wrote {output_figure}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
