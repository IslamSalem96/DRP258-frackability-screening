# DRP-258 Frackability Screening

An uncertainty-aware digital-rock workflow for mineralogy-based frackability
screening of Eagle Ford shale, demonstrated on the public DRP-258 dataset.

Accompanies the manuscript (under review, *Applied Computing and Geosciences*):
> Salem, I. (2026). *An uncertainty-aware digital-rock workflow for mineralogy-based
> frackability screening of Eagle Ford shale: spatial-block domain-shift evaluation
> and Monte Carlo score propagation.*

---

## Two analysis lineages (read this first)

This study was produced with **two complementary pipelines**, and the manuscript
reports numbers from **both**. This repository keeps them clearly separated so that
every manuscript value can be traced to the exact code and output that produced it.

| Manuscript quantity | Value | Lineage | Produced by | Archived output |
|---|---|---|---|---|
| EFS1 spatial-block macro-F1 | 0.922 | MATLAB | `matlab/drp258_frackability_calibrated_pipeline.m` | `legacy_matlab_outputs/final_integrated_results_summary.csv` |
| EFS1 brittle-group F1 | 0.995 | MATLAB | same | `legacy_matlab_outputs/table_2_brittle_group_validation.csv` (0.99487) |
| EFS2 strict-transfer brittle-group F1 | 0.993 | MATLAB | same | `legacy_matlab_outputs/table_2_brittle_group_validation.csv` (0.99337) |
| EFS2 BIcal correlation | 0.970 | MATLAB | same | `legacy_matlab_outputs/table_3_calibrated_BI_validation.csv` |
| Calibration curve (0.651 → 0.808) | — | MATLAB | same | `legacy_matlab_outputs/table_4_domain_adaptation.csv` |
| FSS medians (42.5 / 48.7), Cb | — | MATLAB | same | `legacy_matlab_outputs/table_5_FSS_uncertainty.csv`, `table_6_brittle_connectivity.csv` |
| EFS2 strict-transfer macro-F1 | 0.715 | Python | `python/02_transfer_confusion.py` | `results/transfer_results.json` |
| 55% Calcite→Quartz confusion | 55.0% | Python | `python/02_transfer_confusion.py` | `results/transfer_results.json` |
| EFS2 HistGB comparator (0.726) | 0.726 | Python | same | `results/transfer_results.json` |

**Why two brittle-F1 numbers exist.** The MATLAB pipeline evaluates over *all valid
EFS2 pixels* (full field) and reports brittle F1 = 0.9934 → **0.993** (the manuscript
value). The Python pipeline evaluates over a *200,000-pixel random subset* and reports
0.998. These are different evaluation populations of the same underlying effect, not a
contradiction. The manuscript uses the MATLAB full-field value (0.993); the Python
subset value (0.998) is documented in `results/transfer_results.json` and
`AUDIT_RECONCILIATION.md`.

---

## Reproducing the Python-lineage results (runnable end-to-end)

Requires Python 3.10+ and the DRP-258 data (see *Data* below).

```bash
pip install -r requirements.txt

# optional: point at your data / output locations (defaults are repo-relative)
export DRP258_DATA=/path/to/DRP-258      # default: ./data/DRP-258
export DRP258_OUT=/path/to/results        # default: ./results

python python/01_train_evaluate.py       # EFS1 spatial-block CV -> results/efs1_cv_results.json
python python/02_transfer_confusion.py   # EFS1->EFS2 strict transfer -> results/transfer_results.json
python python/04_make_spatial_maps.py    # spatial mineral / BIcal / confidence maps
python python/05_fss_monte_carlo.py      # Cb + Monte Carlo FSS -> results/fss_cb_results.json
python python/03_make_figures.py         # figures, reading results/ and legacy_matlab_outputs/
```

Prevalence-aware grouped metrics and the invariance test:

```bash
python python/compute_grouped_metrics.py   # all-brittle baseline, balanced acc, MCC, etc.
python python/test_bical_invariance.py     # proves BIcal invariant to quartz<->calcite swap
```

## Reproducing the MATLAB-lineage results

Requires MATLAB R2024a+ with Statistics and Machine Learning Toolbox, plus the
DRP-258 data and the external Eagle Ford calibration sources.

```matlab
% from the matlab/ directory
RUN_ME_FIRST     % calls drp258_frackability_calibrated_pipeline.m
```

The MATLAB pipeline regenerates the EFS1/brittle/calibration/FSS/Cb outputs archived
under `legacy_matlab_outputs/`. MATLAB was NOT re-run when preparing this repository
release; the archived CSVs are the outputs from the original run and are the source of
the manuscript's MATLAB-lineage numbers.

---

## Important reproducibility notes

- **The EFS2 200k evaluation subset is a *random* subsample** (`02_transfer_confusion.py`,
  `rng.choice(..., replace=False)`, seed 519), **not class-balanced.** Only the EFS1
  *training* set uses balanced subsampling. Earlier documentation describing the
  evaluation subset as "balanced" was inaccurate and is corrected here.
- **Figures read values from output files**, not from hardcoded literals. `03_make_figures.py`
  loads MATLAB-lineage numbers from `legacy_matlab_outputs/*.csv` and Python-lineage
  numbers from `results/*.json`.
- **The 32-ROI manual audit** (8 reliable / 14 mixed / 10 ambiguous / 0 mismatch) is
  documented at the record level in `legacy_matlab_outputs/manual_roi_audit_completed.csv`
  (32 ROIs, 16 per sample, each with audit label, reasoning summary, and judgment
  confidence). The totals reproduce the manuscript's 8/14/10/0 exactly. Per-ROI pixel
  coordinates are not included; the audit is a manual expert judgement, not an
  algorithmic output, so it is provided as a documented record rather than as
  regenerable code.
- **Brittle-group F1 and BIcal are structurally insensitive to quartz↔calcite exchange**
  (`test_bical_invariance.py`). Preserved brittle F1 under transfer therefore reflects
  metric coarseness at ~98% brittle prevalence, not demonstrated classifier robustness.
  See `compute_grouped_metrics.py` for prevalence-aware metrics (all-brittle baseline
  F1 ≈ 0.992; model balanced accuracy ≈ 0.97; MCC ≈ 0.88).

See `AUDIT_RECONCILIATION.md` for the full per-claim provenance audit.

## Data

DRP-258 Eagle Ford dataset (not redistributed here):
https://doi.org/10.17612/T3A6-6356 — place under `data/DRP-258/`.

## Repository layout

```
matlab/                  MATLAB analysis pipeline (EFS1/brittle/calibration/FSS/Cb)
python/                  Python pipeline (EFS2 transfer, confusion matrix) + tests
results/                 cached Python-lineage JSON outputs + provenance_manifest.csv
legacy_matlab_outputs/   archived MATLAB-lineage CSV outputs (manuscript source)
figures/                 generated figures
AUDIT_RECONCILIATION.md  full provenance audit
```

## License
MIT. See `LICENSE`.

## Citation
- Peters, C.A., Kim, J.J., 2020. Eagle Ford Shale: Synchrotron-Based Element and Mineral Maps [dataset]. Digital Rocks Portal. https://doi.org/10.17612/T3A6-6356
- Kim, J.J., et al., 2021. SMART mineral mapping. Computers & Geosciences 156, 104898. https://doi.org/10.1016/j.cageo.2021.104898
- Kim, J.J., et al., 2022. Quantification of mineral reactivity using machine learning interpretation of micro-XRF data. Applied Geochemistry 136, 105162. https://doi.org/10.1016/j.apgeochem.2021.105162

Zenodo (code v1.0.1): https://doi.org/10.5281/zenodo.20258217

## Contact
Islam Salem — g202423800@kfupm.edu.sa
Department of Petroleum Engineering, CPG, KFUPM, Dhahran 31261, Saudi Arabia
