# DRP-258 Frackability Screening

An uncertainty-aware digital-rock workflow for mineralogy-based frackability screening of Eagle Ford shale, demonstrated on the public DRP-258 dataset.

This repository accompanies the manuscript:

> Salem, I. (2026). An uncertainty-aware digital-rock workflow for mineralogy-based frackability screening of Eagle Ford shale: spatial-block domain-shift evaluation and Monte Carlo score propagation. *Submitted to Applied Computing & Geosciences.*

## License

MIT License. See `LICENSE`.

## What this repository contains

```
DRP258-frackability-screening/
├── python/                # Python reimplementation (the part you can run end-to-end)
│   ├── 01_train_evaluate.py        # Loads DRP-258, reconstructs SMART, EFS1 spatial-block CV (bagged + HistGB)
│   ├── 02_transfer_confusion.py    # EFS1->EFS2 strict transfer + confusion matrix figure
│   ├── 03_make_figures.py          # Generates the manuscript figures from cached pipeline outputs
│   ├── 04_make_spatial_maps.py     # Generates spatial mineral / BIcal / FSS maps
│   └── 05_fss_monte_carlo.py       # Brittle-fabric connectivity Cb + Monte Carlo FSS propagation
├── matlab/                # Original MATLAB SMART script from the DRP-258 dataset
│   └── DataRead_EFS1_Peters_etal_2020.m
├── results/               # JSON outputs of pipeline runs
│   ├── efs1_cv_results.json
│   ├── transfer_results.json
│   └── runtime_summary.json
└── figures/               # Publication-quality figures (PNG / PDF)
```
│   ├── figure_2a_validation_summary.png
│   ├── figure_confusion_matrix_efs1_to_efs2.{png,pdf}   # Figure 2b
│   ├── figure_3_learning_curve.png
│   ├── figure_4_anchor_bars.png
│   └── figure_5_fss_uncertainty.png
└── data/                  # (raw DRP-258 and NETL data go here; see "Downloading data")
```

The Python pipeline is self-contained and reproduces all main-text numerical results and Figures 2–5. The MATLAB pipeline is the original implementation that also produces Figures B1–B3, 6, 7, 8, D1–D3 in the manuscript; consolidate it from the iteration packages and drop into `matlab/`.

## Dependencies

**Python (recommended, fast):**
- Python 3.10+
- numpy, scipy, pandas, scikit-learn ≥ 1.5, matplotlib, Pillow

Install with:
```bash
pip install numpy scipy pandas scikit-learn matplotlib pillow
```

**MATLAB:**
- MATLAB R2024a or later
- Statistics and Machine Learning Toolbox
- Image Processing Toolbox

## Downloading data

Three public datasets are required. None are redistributed here; place them under `data/` following the layout below.

| Source | DOI / URL | Place in |
|---|---|---|
| DRP-258 Eagle Ford (EFS1, EFS2 elemental + SMART mineral maps, .mat files) | https://doi.org/10.17612/T3A6-6356 | `data/DRP-258/` |
| USGS Eagle Ford geochemistry (GC-3, S/Fe, West Woodway) | https://doi.org/10.5066/P9TPG0VY and related releases | `data/USGS/` |

After download, the DRP-258 path used by the Python scripts is:
```
data/DRP-258/Eagle Ford Shale 1 ('EFS1')/EFS1: Raw coupled µXRF-µXRD data/EFS1: Mineral Maps from SMART Mineral Mapper/Data_EFS1_input.mat
```

Update the `DRP` variable at the top of each Python script to match your local path.

## Reproducing the manuscript

Run from the repository root:

```bash
# Step 1: EFS1 spatial-block CV with bagged trees and HistGB (~6 min)
python python/01_train_evaluate.py

# Step 2: EFS1->EFS2 strict transfer + confusion matrix (Figure 2b) (~2 min)
python python/02_transfer_confusion.py

# Step 3: Figures 2a, 3, 4, 5 (~10 s)
python python/03_make_figures.py
```

Outputs land in `results/` (JSON) and `figures/` (PNG/PDF). All four figures embedded in the manuscript are byte-for-byte reproducible.

For Figures B1–B3, 6, 7, 8 and D1–D3, plus the full BIcal/FSS map generation, run the MATLAB pipeline (see `matlab/README.md` once you consolidate your iteration packages there).

## What the SMART reconstruction does

`Data_EFS1_trained_network.mat` ships with DRP-258 and contains a MATLAB feedforward network (`net_new_EFS_v7`) with:
- 8 inputs (As, Ca, Fe, K, Mn, S, Sr, Ti normalised intensities)
- 20-20 hidden layers with `tansig` activation
- 3 outputs (Calcite, Pyrite, Quartz) with `logsig` activation
- `mapminmax` input normalisation using training input ranges (xmin, xmax stored in `inputs`)

The Python `apply_smart()` function in `01_train_evaluate.py` reads the weight matrices (`IW`, `LW`, `b`) directly from the .mat file and applies the network without invoking MATLAB. It reproduces the bundled EFS1 SMART output with correlation = 1.0000 on all three primary mineral channels.

The same network is applied to EFS2 input data (`Data_EFS2_input.mat`) to generate SMART labels for EFS2 (no SMART output ships with EFS2 in DRP-258).

## Runtime / hardware (measured on a single Intel Xeon core)

| Stage | Bagged trees | HistGB |
|---|---|---|
| EFS1 spatial-block CV (4 folds) | ~67 s/fold | ~2.5 s/fold |
| EFS1→EFS2 strict transfer (200k pixel eval) | ~80 s train + 6 s predict | ~3 s train + 4 s predict |
| Peak RSS memory | ~750 MB | ~600 MB |

Multi-core MATLAB workstations finish the equivalent runs in similar time.

## Citation

If you use this code or workflow, please cite the manuscript above and the underlying datasets:

- Peters, C.A., Kim, J.J., 2020. Eagle Ford Shale: Synchrotron-Based Element and Mineral Maps. Digital Rocks Portal. https://doi.org/10.17612/T3A6-6356
- Kim, J.J., et al., 2021. SMART mineral mapping. Computers & Geosciences 156, 104898. https://doi.org/10.1016/j.cageo.2021.104898

## Contact

Islam Salem  
Department of Petroleum Engineering, CPG  
King Fahd University of Petroleum & Minerals (KFUPM)  
g202423800@kfupm.edu.sa
