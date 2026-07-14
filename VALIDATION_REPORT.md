# Validation report — public Python workflow

**Run date:** 14 July 2026

**Scope:** Python pipeline and provenance-backed figure generation

**Public data:** DRP-258, downloaded separately and not redistributed

## Environment

| Component | Version |
|---|---:|
| Python | 3.12.13 |
| NumPy | 2.3.5 |
| SciPy | 1.17.0 |
| pandas | 2.2.3 |
| scikit-learn | 1.8.0 |
| Matplotlib | 3.10.8 |

## Input integrity

| Input | SHA-256 |
|---|---|
| `Data_EFS1_input.mat` | `5fa1f24721d1843fadda8429e356a9bf65f29501712e2b3e54fe6dabbc388f5d` |
| `Data_EFS1_trained_network.mat` | `4c82da99ac0a81124ed5c1e8e9d8a60706d11a7db9e0f6f4ca0258c2c6f45c81` |
| `Data_EFS2_input.mat` | `3f4964d4accbc79b28ea9b6b2c56f16d293aaa7eb769e8bd2b0127758918c6c4` |

Loaded array shapes were EFS1 `(10, 63001)`, SMART training inputs `(8, 191)`,
and EFS2 `(10, 877251)`.

## Commands

With `DRP258_DATA`, `DRP258_OUT`, and `DRP258_FIGURES` set to clean directories:

```bash
python -m compileall -q python
python python/test_bical_invariance.py
python python/01_train_evaluate.py
python python/02_transfer_confusion.py
python python/compute_grouped_metrics.py
python python/04_make_spatial_maps.py
python python/05_fss_monte_carlo.py
python python/03_make_figures.py
```

Every command completed successfully after the intact input files were staged.

## Recomputed Python metrics

| Metric | Value |
|---|---:|
| EFS1 bagged spatial-block macro-F1 | 0.9807373675 |
| EFS1 bagged brittle-group F1 | 0.9994386704 |
| EFS2 bagged strict-transfer macro-F1 | 0.7151526500 |
| EFS2 Calcite→Quartz row fraction | 0.5503460406 |
| EFS2 bagged brittle-group F1 | 0.9979081202 |
| EFS2 all-brittle baseline F1 | 0.9916889966 |
| EFS2 grouped balanced accuracy | 0.9707723326 |
| EFS2 grouped MCC | 0.8832865584 |

The two compressed prediction files were generated with shapes `(251, 251)`
and `(501, 1752)` and the required keys `bical`, `brittle_prob`, `clay_cal`,
`confidence`, `om_cal`, and `valid`.

## Python FSS sensitivity (not manuscript lineage)

The validated step 05 completed and produced medians 57.56 (EFS1) and 70.54
(EFS2). These values intentionally differ from the archived MATLAB manuscript
values 42.5 and 48.7 because the Python map stage uses non-equivalent K/S proxy
calibration. The JSON filename and metadata label this distinction explicitly.

## Figure and contract checks

- Four summary figures were regenerated from CSV/JSON artifacts without
  embedded result arrays.
- Three spatial-map figures, the transfer confusion matrix (PNG/PDF), and the
  Python sensitivity histogram were generated.
- The BIcal invariance, brittle-membership invariance, and zero-denominator
  safety checks passed using the production implementation.
- No machine-specific absolute path or silent fallback metric remains in the
  runnable Python code.

## Excluded validation

MATLAB execution was not available. Archived MATLAB outputs and manual audit
records were inspected for consistency but were not regenerated.
