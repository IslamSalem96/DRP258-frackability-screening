# Audit Reconciliation — DRP-258 Frackability Screening

**Date:** 13 July 2026
**Repository HEAD audited:** `535610694874d98db82ad82db503b63a8c0b86e6`
**Auditor:** Provenance reconciliation of manuscript values against repository code and outputs.
**Status of manuscript:** Under review at Applied Computing & Geosciences (ACAGS-D-26-00196). The submitted PDF is frozen and is NOT edited by this audit.

---

## Executive verdict

The manuscript combines results from **two distinct analysis lineages** that were never unified into a single reproducible pipeline:

1. A **MATLAB-era analysis** (~May 2026) that produced the EFS1 validation metrics, the brittle-group metrics, the calibration curve, the connectivity (Cb), and the FSS results.
2. A **later Python re-implementation** that produced the headline EFS2 strict-transfer macro-F1 (0.715) and the normalised confusion matrix (55% Calcite→Quartz).

The repository as committed contains the Python lineage's code and cached JSON outputs. Several manuscript numbers **originate from the MATLAB lineage and are not reproduced by the Python code in the repository.** In addition, the principal figure script hardcodes several manuscript values rather than reading them from computed outputs.

**This does not mean the results are fabricated.** The central empirical finding (55% Calcite→Quartz strict-transfer failure) is genuine and reproducible from the repository (`transfer_results.json`, `cm_normalized[1][0] = 0.5503`). But the manuscript's numeric provenance is mixed, and the repository cannot currently regenerate every manuscript value from a fresh checkout.

---

## Provenance table for headline results

| Manuscript claim | Value in MS | Repo computed value | Source in repo | Lineage | Status |
|---|---|---|---|---|---|
| EFS1 spatial-block macro-F1 | 0.922 | **0.9807** (mean of `efs1_cv_results.json` folds) | JSON present, but `03_make_figures.py:28` hardcodes 0.922 | MATLAB-era number; Python JSON disagrees | **CONTRADICTED by repo** |
| EFS1 brittle-group F1 | 0.995 | 0.9994 (Python) / 0.9949 (MATLAB CSV) | `efs1_cv_results.json` | MATLAB-era | Approximately reproduced |
| EFS2 strict-transfer macro-F1 | 0.715 | 0.7152 | `transfer_results.json` `bagged.macro_f1` | Python | **Exactly reproduced** |
| EFS2 strict-transfer brittle F1 | 0.993 | **0.9979** (Python) | `transfer_results.json` `bagged.brittle_f1` | MS matches MATLAB CSV (0.9934); Python outputs 0.998 | **MISMATCH — MS and repo disagree** |
| EFS2 BIcal correlation | 0.970 | (from MATLAB CSV) | not in transfer JSON | MATLAB-era | Historical-only |
| Calibration macro-F1 (0% / 10%) | 0.651 / 0.808 | hardcoded `03_make_figures.py:69` | no calibration output file in repo | MATLAB-era | **Hardcoded — not computed by repo** |
| 55% Calcite→Quartz | 55.0% | 0.5503 | `transfer_results.json` `cm_normalized[1][0]` | Python | **Exactly reproduced** |
| FSS medians (42.5 / 48.7) | 42.5 / 48.7 | hardcoded `03_make_figures.py:143-144`; also in `fss_cb_results.json` | partial | MATLAB-era | Historical / hardcoded in figure |
| Cb (0.681 / 0.821) | 0.681 / 0.821 | `fss_cb_results.json` | `05_fss_monte_carlo.py` | needs .npz inputs to regenerate | Approximately reproduced |
| ROI totals (8/14/10/0) | 8/14/10/0 | no 32-ROI table in repo | absent | MATLAB-era | **Historical-only, not reproducible** |

---

## The EFS2 brittle F1 provenance knot (important)

- The repository's Python pipeline computes **0.998** (`transfer_results.json`: bagged 0.99791, histgb 0.99831).
- The MATLAB-era figure-package CSVs report **0.9934**.
- The submitted manuscript reports **0.993** (matching the MATLAB CSV).
- The GitHub README was updated (July 2026) to **0.993** to match the manuscript.

**Consequence:** the README (0.993) and the repository's own computed output (0.998) now disagree. A reviewer running `02_transfer_confusion.py` obtains 0.998, not 0.993.

**Recommended resolution (for the revision, NOT the frozen PDF):** decide which lineage is canonical. Because the headline macro-F1 (0.715) and the confusion matrix are the Python lineage, the internally consistent choice is to report the **Python** value 0.998 for brittle F1 as well, and to note that the MATLAB full-field evaluation gave 0.993 — OR to regenerate the entire results table from one pipeline. Either way, the manuscript and repo must report the same number from the same computation.

---

## Confirmed repository defects

| # | Defect | Status | Evidence |
|---|---|---|---|
| 1 | Scripts at root, README said `python/` | Already fixed in current README | README updated July 2026 |
| 2 | Figures at root, README said `figures/` | Already fixed | README updated |
| 3 | README brittle F1 vs manuscript | Now inverted: README 0.993 vs repo output 0.998 | see knot above |
| 4 | Absolute `/home/claude/...` paths | **CONFIRMED** | `01..04_*.py` lines: `OUT="/home/claude/drp258/results"`, `DRP="/home/claude/drp258/DRP-258"` |
| 5 | Does not run end-to-end from fresh checkout | **CONFIRMED** | absolute paths + missing .npz inputs |
| 6 | Plotting script embeds manuscript values | **CONFIRMED** | `03_make_figures.py:28-30` `cv_macro_f1=0.922`, `cv_brittle_f1=0.9949`, `cv_bical_corr=0.9825` |
| 7 | Calibration + FSS embedded in plotting code | **CONFIRMED** | `03_make_figures.py:69,101,143-144` |
| 8 | FSS script needs missing prediction/confidence arrays | **CONFIRMED** | `05_fss_monte_carlo.py:33-34` requires `.npz` under `results/`; not auto-generated |
| 9 | 200k EFS2 subset random, not balanced | **CONFIRMED** | `02_transfer_confusion.py:118-119` `rng.choice(len(y_test), 200000, replace=False)` — random |
| 10 | Cached outputs insufficient to regenerate all figures/tables | **CONFIRMED** | no calibration output file; no ROI table |
| 11 | No completed 32-ROI audit table | **DISPROVED** | `manual_roi_audit_completed.csv` (32 records) found in figures package; now added to `legacy_matlab_outputs/` |
| 12 | ROI totals without underlying records | **PARTIALLY DISPROVED** | 32 ROI records exist (ID, label, reasoning, confidence, sample) and match 8/14/10/0 exactly; per-ROI pixel coordinates are not included, but the audit itself is genuine |
| 15 | Powder-XRD "mole percent" vs source weight percent | **UNRESOLVED** — needs primary-source check | Fig 9 caption says mole %; XRD Rietveld convention is wt% |
| 16 | EFS1/EFS2 same specimen vs different | **UNRESOLVED** — needs DRP-258 metadata check | manuscript wording ambiguous |

---

## What is genuinely solid

- The **central finding is real and reproducible**: 55.0% Calcite→Quartz strict-transfer confusion, from `transfer_results.json`, classifier-invariant (HistGB gives 54.0%).
- EFS2 macro-F1 = 0.715 is **exactly reproduced**.
- The code, while it has path and hardcoding defects, is **not fraudulent** — the JSON outputs are real computed values that largely corroborate the manuscript's Python-lineage claims.

## What cannot currently be reproduced from the repository

- EFS1 macro-F1 = 0.922 (repo computes 0.9807)
- The calibration curve (hardcoded, no output file)
- The 32-ROI audit (absent)
- Exact MATLAB outputs (MATLAB not re-run; Python approximation differs)
