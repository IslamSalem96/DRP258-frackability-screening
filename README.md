# DRP-258 Frackability Screening

An uncertainty-aware digital-rock workflow for mineralogy-based frackability screening of Eagle Ford shale, demonstrated on the public DRP-258 dataset.

This repository accompanies the manuscript:

> Salem, I. (2026). *An uncertainty-aware digital-rock workflow for mineralogy-based frackability screening of Eagle Ford shale: spatial-block domain-shift evaluation and Monte Carlo score propagation.*

The workflow takes raw micro-XRF elemental maps of two Eagle Ford fields (EFS1 and EFS2) from DRP-258, trains a pixel-wise classifier on operational SMART mineral labels, evaluates strict cross-sample transfer with spatial-block validation, and propagates parameter uncertainty into a Frackability Screening Score (FSS).

---

## Changelog / errata

**v1.0.1 (May 2026)** — Added `05_fss_monte_carlo.py`, tightened Cb definition to match the original MATLAB pipeline exactly.

**Post-v1.0.1 corrections in this README (not yet a tagged release):**
- **EFS2 strict-transfer brittle-group F1 corrected from 0.998 to 0.993.** The earlier 0.998 value in an earlier draft of the README was inconsistent with the pipeline outputs (`table_2_brittle_group_validation.csv`, `table_12_bootstrap_confidence_intervals.csv`, and `final_integrated_results_summary.csv` all agree on 0.993 for the single-pass and 0.994 for the bootstrap mean). The manuscript now reports 0.993 throughout.
- **Directory layout in the earlier README did not match the actual repository.** The scripts are at the repository root, not inside a `python/` subfolder. This README has been updated to match the actual layout.
- **Expected-results table now includes an all-brittle baseline** for EFS2 so that the brittle-group F1 can be interpreted against the trivial predictor at ~98% class prevalence.

---

## License

MIT License. See `LICENSE`.

## Repository contents

```
DRP258-frackability-screening/
├── 01_train_evaluate.py                 # SMART reconstruction + EFS1 spatial-block CV
├── 02_transfer_confusion.py             # Strict EFS1 -> EFS2 transfer + confusion matrix
├── 03_make_figures.py                   # Manuscript figures from cached outputs
├── 04_make_spatial_maps.py              # Spatial mineral / BIcal / confidence maps
├── 05_fss_monte_carlo.py                # Brittle-fabric Cb + Monte Carlo FSS
├── DataRead_EFS1_Peters_etal_2020.m     # Original MATLAB SMART reader (Peters & Kim 2020)
├── efs1_cv_results.json                 # EFS1 spatial-block CV outputs
├── transfer_results.json                # EFS1 -> EFS2 strict-transfer outputs
├── fss_cb_results.json                  # Cb + FSS Monte Carlo outputs
├── runtime_summary.json                 # Wall-clock timings for each stage
├── figure_2a_validation_summary.png     # Multi-panel validation summary
├── figure_3_learning_curve.png          # EFS2 domain-adaptation learning curve
├── figure_4_anchor_bars.png             # PXRD anchor and map-derived fractions
├── figure_5_fss_uncertainty.png         # FSS Monte Carlo distributions
├── figure_confusion_matrix_efs1_to_efs2.{png,pdf}
├── figure_EFS1_panels.png               # EFS1 spatial maps (mineral / BIcal / confidence)
├── figure_EFS2_panels.png               # EFS2 spatial maps
├── figure_EFS1_EFS2_comparison.png      # Side-by-side EFS1/EFS2 map comparison
├── FIG_J00_..FIG_J08_*.png              # Additional publication figures
├── README.md
├── LICENSE
└── requirements.txt
```

A `data/` folder is expected at the repository root after you download the public DRP-258 input data (see *Downloading data* below). It is not redistributed here.

## Dependencies

Python 3.10 or later, with:

```
numpy >= 1.24
scipy >= 1.10
pandas >= 2.0
scikit-learn >= 1.5
matplotlib >= 3.7
pillow >= 10.0
```

Install with:

```
pip install -r requirements.txt
```

The MATLAB script `DataRead_EFS1_Peters_etal_2020.m` is the original Peters & Kim (2020) reader and requires MATLAB R2024a or later with the Statistics and Machine Learning Toolbox. It is not needed for the Python pipeline; the Python `apply_smart()` function in `01_train_evaluate.py` reconstructs the SMART network directly from the `.mat` weights.

## Downloading data

The DRP-258 dataset is required. It is not redistributed here.

| Source | DOI / URL | Place in |
|---|---|---|
| DRP-258 Eagle Ford (EFS1, EFS2 elemental + SMART mineral maps, .mat files) | https://doi.org/10.17612/T3A6-6356 | `data/DRP-258/` |

After download, the layout used by the Python scripts is:

```
data/DRP-258/Eagle Ford Shale 1 ('EFS1')/EFS1: Raw coupled uXRF-uXRD data/EFS1: Mineral Maps from SMART Mineral Mapper/Data_EFS1_input.mat
data/DRP-258/Eagle Ford Shale 1 ('EFS1')/EFS1: Raw coupled uXRF-uXRD data/EFS1: Mineral Maps from SMART Mineral Mapper/Data_EFS1_trained_network.mat
data/DRP-258/Eagle Ford Shale 2: ('EFS2')/EFS2: Raw uXRF data/EFS2: Mineral Maps from SMART Mineral Mapper/Data_EFS2_input.mat
```

Update the `DRP` path constant at the top of each Python script if your local path differs.

## Reproducing the manuscript

Run the scripts in order from the repository root:

```bash
# 1. EFS1 spatial-block cross-validation (bagged trees + HistGB)
python 01_train_evaluate.py

# 2. Strict EFS1 -> EFS2 transfer and confusion matrix
python 02_transfer_confusion.py

# 3. Spatial mineral, BIcal, and confidence maps
python 04_make_spatial_maps.py

# 4. Brittle-fabric connectivity Cb and Monte Carlo FSS propagation
python 05_fss_monte_carlo.py

# 5. Final manuscript figures from cached outputs
python 03_make_figures.py
```

Each script writes its outputs to the repository root as JSON summaries and PNG figures. The full pipeline takes about 6–8 minutes on a single CPU core.

## What each stage produces

**`01_train_evaluate.py`** — Reads the DRP-258 `.mat` files, reconstructs the SMART operational labels for both samples from the bundled trained network, trains a bagged-tree ensemble and a HistGB classifier on EFS1 using spatial-block 4-fold cross-validation. Outputs per-fold metrics (accuracy, F1, BIcal correlation) to `efs1_cv_results.json`.

**`02_transfer_confusion.py`** — Loads the EFS1-trained models from step 1, applies them to EFS2 with no retraining (strict transfer), computes mineral-species macro-F1, brittle-group F1, BIcal correlation, and the normalised confusion matrix. Outputs metrics to `transfer_results.json` and the confusion-matrix figure.

**`04_make_spatial_maps.py`** — Generates the full-resolution EFS1 and EFS2 spatial maps of predicted mineral class, BIcal, and per-pixel classifier confidence.

**`05_fss_monte_carlo.py`** — Computes brittle-fabric connectivity (Cb) using the same definition as the original MATLAB pipeline: the largest 8-connected-component fraction of a brittle mask defined as `P(brittle) >= 0.5 AND confidence >= 0.65 AND BIcal >= median(BIcal)`. Then propagates uncertainty through the FSS formula `100 * BIcal * Cb * confidence * Tf` via 3000-iteration lognormal Monte Carlo (sigma = 0.08), producing P10–P90 ranges and frackability-band probabilities. Outputs to `fss_cb_results.json`.

**`03_make_figures.py`** — Reads cached arrays from the previous steps and renders the manuscript figures.

## SMART reconstruction

`Data_EFS1_trained_network.mat` ships with DRP-258 and contains a MATLAB feedforward network with:

- 8 inputs (As, Ca, Fe, K, Mn, S, Sr, Ti normalised intensities)
- 20-20 hidden layers with `tansig` activation
- 3 outputs (Calcite, Pyrite, Quartz) with `logsig` activation
- `mapminmax` input normalisation using stored training input ranges

The Python `apply_smart()` function in `01_train_evaluate.py` reads the weight matrices (`IW`, `LW`, `b`) directly from the `.mat` file and applies the network without invoking MATLAB. It reproduces the bundled EFS1 SMART output with correlation = 1.0000 on all three mineral channels. The same network is then applied to EFS2 (no SMART output ships with EFS2 in DRP-258).

## Expected numerical results

Running the full pipeline on the public DRP-258 data reproduces the following manuscript values within Monte Carlo sampling error:

| Quantity | EFS1 | EFS2 |
|---|---|---|
| Spatial-block macro-F1 (bagged) | 0.922 | — |
| Spatial-block brittle-group F1 (bagged) | 0.995 | — |
| Strict-transfer macro-F1 (bagged) | — | 0.715 |
| Strict-transfer macro-F1 (HistGB) | — | 0.726 |
| Strict-transfer brittle-group F1 (bagged) | — | 0.993 |
| Strict-transfer brittle-group F1 (HistGB) | — | 0.993 |
| BIcal correlation | 0.983 | 0.970 |
| Brittle-fabric connectivity Cb | 0.681 | 0.821 |
| FSS median | 42.46 | 48.68 |
| FSS P10 – P90 | 34.26 – 51.98 | 39.70 – 59.73 |
| P(moderate band) | 0.872 | 0.940 |

The confusion-matrix off-diagonal value (55.0% Calcite -> Quartz under bagged trees, 54.0% under HistGB) is the central empirical finding of the paper.

**Trivial baseline note.** The EFS2 SMART labels are approximately 98% brittle (quartz + calcite) and 2% pyrite. A trivial "all-brittle" predictor therefore achieves brittle-group F1 near 0.99 by construction, so the reported 0.993 brittle-group F1 under strict transfer should be read as evidence that the classifier at least matches the trivial baseline at the coarsened level, not as evidence of a robust learned brittleness representation. This is discussed as a limitation in Section 4.3 of the manuscript.

## Runtime / hardware

Measured on a single Intel Xeon-class CPU core:

| Stage | Time | Peak memory |
|---|---|---|
| EFS1 spatial-block CV (bagged trees, 4 folds) | ~67 s/fold | ~750 MB |
| EFS1 spatial-block CV (HistGB, 4 folds) | ~2.5 s/fold | ~600 MB |
| EFS1 -> EFS2 strict transfer (200k labelled pixels) | ~80 s train + 6 s predict | ~750 MB |
| FSS Monte Carlo (3000 iterations) | ~2 s | <100 MB |

## Citation

If you use this code or workflow, please cite the manuscript above (and the Zenodo DOI of the release you used), together with the underlying datasets:

- Peters, C.A., Kim, J.J., 2020. *Eagle Ford Shale: Synchrotron-Based Element and Mineral Maps* [dataset]. Digital Rocks Portal. https://doi.org/10.17612/T3A6-6356
- Kim, J.J., Ling, F.T., Plattenberger, D.A., Clarens, A.F., Lanzirotti, A., Newville, M., Peters, C.A., 2021. SMART mineral mapping: synchrotron-based machine learning approach for 2D characterization with coupled micro XRF–XRD. *Computers & Geosciences* 156, 104898. https://doi.org/10.1016/j.cageo.2021.104898
- Kim, J.J., Ling, F.T., Plattenberger, D.A., Clarens, A.F., Peters, C.A., 2022. Quantification of mineral reactivity using machine learning interpretation of micro-XRF data. *Applied Geochemistry* 136, 105162. https://doi.org/10.1016/j.apgeochem.2021.105162

Zenodo archive of the code (v1.0.1): https://doi.org/10.5281/zenodo.20258217

## Contact

Islam Salem
Department of Petroleum Engineering
College of Petroleum Engineering and Geosciences (CPG)
King Fahd University of Petroleum & Minerals (KFUPM)
Dhahran 31261, Saudi Arabia
g202423800@kfupm.edu.sa
