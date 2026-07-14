# Provenance and validation — DRP-258 frackability screening

**Validation date:** 14 July 2026

**Reference public base:** `535610694874d98db82ad82db503b63a8c0b86e6`

**Manuscript status:** under review; the submitted PDF is not modified here.

## Workflow scope

The repository preserves two distinct analysis lineages used during the
project's development:

1. an archived MATLAB-era lineage for EFS1 validation, grouped brittleness,
   BIcal, calibration, connectivity, manual audit, and FSS; and
2. a later Python lineage for the EFS1-to-EFS2 strict-transfer macro-F1 and
   normalized mineral confusion matrix.

Both lineages are retained with explicit provenance rather than being treated
as outputs of one nominal pipeline. The Python transfer finding is reproducible
from the public DRP-258 inputs: macro-F1 = 0.71515 and Calcite→Quartz = 0.55035.
Several other manuscript quantities remain archived MATLAB outputs. Exact
regeneration of the historical EFS1 macro-F1 = 0.922 would require the original
MATLAB model state; the companion Python implementation gives 0.98074 and is
therefore documented separately.

## Headline provenance

| Manuscript claim | Submitted value | Archived source | Companion Python result | Provenance note |
|---|---:|---|---:|---|
| EFS1 spatial-block macro-F1 | 0.922 | MATLAB-era; exact raw table unavailable | 0.98074 | Historical MATLAB result; Python calculation reported separately |
| EFS1 brittle-group F1 | 0.995 | `table_2_brittle_group_validation.csv` (0.99487) | 0.99944 | Separate lineages documented |
| EFS2 strict-transfer macro-F1 | 0.715 | Python transfer JSON | 0.71515 | Reproduced |
| Calcite→Quartz confusion | 55% | Python transfer JSON | 0.55035 | Reproduced |
| EFS2 brittle-group F1 | 0.993 | MATLAB full-field CSV (0.99337) | 0.99791 on random 200k subset | Different lineage and population |
| EFS2 BIcal correlation | 0.970 | MATLAB CSV (0.96954) | not computed by transfer script | Archived |
| Calibration macro-F1, 0% / 10% | 0.651 / 0.808 | MATLAB calibration CSV | not re-run | Archived |
| FSS median, EFS1 / EFS2 | 42.5 / 48.7 | MATLAB FSS CSV | 57.56 / 70.54 with non-equivalent Python K/S proxies | Archived; Python result labelled sensitivity only |
| ROI totals | 8 / 14 / 10 / 0 | 32 record-level audit rows | totals verified | Records present; pixel coordinates unavailable |

## Repository improvements included in this update

| Area | Update |
|---|---|
| Repository organization | Scripts and artifacts are organized under `python/`, `matlab/`, `results/`, `legacy_matlab_outputs/`, and `figures/`; reproduction commands match the tree. |
| Portable paths | Repository-relative defaults and `DRP258_DATA`, `DRP258_OUT`, and `DRP258_FIGURES` overrides support local reruns. |
| Figure provenance | Figure code reads CSV/JSON artifacts and requires explicit provenance for plotted metrics. |
| FSS intermediate artifacts | `04_make_spatial_maps.py` writes both compressed NPZ files consumed by step 05. |
| Output-lineage separation | Python sensitivity outputs use distinct filenames, while archived manuscript references remain under `legacy_matlab_outputs/`. |
| EFS1 visualization semantics | The map is labelled as a full-model visualization and is explicitly separated from cross-validation evaluation. |
| EFS2 sampling | The 200,000-pixel evaluation set is documented as a seeded random subset without class balancing; only EFS1 training is class-balanced. |
| Grouped-metric context | All-brittle baseline, balanced accuracy, MCC, sensitivity, and specificity are reported alongside grouped F1. |
| BIcal implementation check | The invariance test imports the same `compute_bical` function used by the production map code. |
| Manual ROI archive | The 32 record-level judgements are included and their totals independently verified. |

## Workflow validation

The Python workflow was executed end to end against intact public
DRP-258 inputs on 14 July 2026. All stages completed, including NPZ generation,
the Python sensitivity FSS stage, and all provenance-backed figures. See
`VALIDATION_REPORT.md` for input hashes, package versions, commands, and exact
outputs.

## Scope and provenance notes

- The exact source table/model state behind EFS1 macro-F1 = 0.922 is not part
  of the current archive; the historical value and companion Python result are
  therefore documented as separate lineages.
- MATLAB was not available for this validation; archived MATLAB tables were checked
  for internal consistency but not regenerated.
- The ROI audit lacks pixel coordinates, so its judgement records are auditable
  but not algorithmically rerunnable.
- The available powder-XRD archive says only `Percent`; weight-percent versus
  mole-percent wording requires verification against the primary source.
- Available metadata does not definitively resolve the EFS1/EFS2 specimen
  relationship; the documentation therefore uses the neutral term “fields.”

These provenance notes should be considered in future manuscript revisions or
repository releases.
