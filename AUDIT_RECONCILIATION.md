# Audit reconciliation — DRP-258 frackability screening

**Audit date:** 14 July 2026

**Audited public base:** `535610694874d98db82ad82db503b63a8c0b86e6`

**Manuscript status:** under review; the submitted PDF is not modified here.

## Reconciled verdict

The submitted manuscript combines two non-identical analysis lineages:

1. an archived MATLAB-era lineage for EFS1 validation, grouped brittleness,
   BIcal, calibration, connectivity, manual audit, and FSS; and
2. a later Python lineage for the EFS1-to-EFS2 strict-transfer macro-F1 and
   normalized mineral confusion matrix.

The repair preserves that history rather than forcing the values into one
nominal pipeline. The Python transfer finding is reproducible from the public
DRP-258 inputs: macro-F1 = 0.71515 and Calcite→Quartz = 0.55035. Several other
manuscript quantities remain archived MATLAB outputs, not independently
regenerated results. Most importantly, the manuscript's EFS1 macro-F1 = 0.922
is not reproduced by the Python implementation, which gives 0.98074.

## Headline provenance

| Manuscript claim | Submitted value | Reconciled source | Independent Python result | Status |
|---|---:|---|---:|---|
| EFS1 spatial-block macro-F1 | 0.922 | MATLAB-era; exact raw table unavailable | 0.98074 | Historical reported value; not reproduced by Python |
| EFS1 brittle-group F1 | 0.995 | `table_2_brittle_group_validation.csv` (0.99487) | 0.99944 | Separate lineages documented |
| EFS2 strict-transfer macro-F1 | 0.715 | Python transfer JSON | 0.71515 | Reproduced |
| Calcite→Quartz confusion | 55% | Python transfer JSON | 0.55035 | Reproduced |
| EFS2 brittle-group F1 | 0.993 | MATLAB full-field CSV (0.99337) | 0.99791 on random 200k subset | Different lineage and population |
| EFS2 BIcal correlation | 0.970 | MATLAB CSV (0.96954) | not computed by transfer script | Archived |
| Calibration macro-F1, 0% / 10% | 0.651 / 0.808 | MATLAB calibration CSV | not re-run | Archived |
| FSS median, EFS1 / EFS2 | 42.5 / 48.7 | MATLAB FSS CSV | 57.56 / 70.54 with non-equivalent Python K/S proxies | Archived; Python result labelled sensitivity only |
| ROI totals | 8 / 14 / 10 / 0 | 32 record-level audit rows | totals verified | Records present; pixel coordinates unavailable |

## Repository defects and repair status

| Original problem | Repair |
|---|---|
| README commands referenced a directory structure that did not exist | Scripts and artifacts are organized under `python/`, `matlab/`, `results/`, `legacy_matlab_outputs/`, and `figures/`; commands match the tree. |
| Machine-specific `/home/claude/...` paths | Replaced with repository-relative defaults and `DRP258_DATA`, `DRP258_OUT`, and `DRP258_FIGURES` overrides. |
| Figure code embedded calibration, XRD, FSS, and fallback metric literals | Figure code now reads CSV/JSON artifacts and fails on missing provenance instead of silently substituting values. The unsupported illustrative tornado widths were removed. |
| FSS stage required NPZ files that no upstream stage generated | `04_make_spatial_maps.py` now writes both compressed NPZ files consumed by step 05. |
| Python FSS output was presented as if it reproduced the manuscript lineage | It now writes `python_fss_cb_results.json` and states that K/S proxy calibration is non-equivalent. The archived manuscript reference was moved to `legacy_matlab_outputs/`. |
| EFS1 visualization was labelled as cross-validation despite using a full-EFS1 model | Relabelled as a full-model visualization and explicitly excluded from evaluation claims. |
| EFS2 200k subset described ambiguously | Documented as a seeded random subset without class balancing; only EFS1 training is class-balanced. |
| No prevalence-aware grouped comparison | Added all-brittle baseline, balanced accuracy, MCC, sensitivity, and specificity. |
| BIcal invariance test duplicated a toy implementation | Test now imports the same `compute_bical` function used by production map code. |
| ROI audit thought to be absent | Recovered 32 record-level judgements; totals independently verified. |

## Clean-run evidence

The repaired Python workflow was executed end to end against intact public
DRP-258 inputs on 14 July 2026. All stages completed, including NPZ generation,
the Python sensitivity FSS stage, and all provenance-backed figures. See
`VALIDATION_REPORT.md` for input hashes, package versions, commands, and exact
outputs.

## Remaining limitations that code cannot resolve

- The exact source table/model state behind EFS1 macro-F1 = 0.922 was not
  archived, so that value cannot be claimed as freshly reproducible.
- MATLAB was not available for this repair; archived MATLAB tables were checked
  for internal consistency but not regenerated.
- The ROI audit lacks pixel coordinates, so its judgement records are auditable
  but not algorithmically rerunnable.
- The available powder-XRD archive says only `Percent`; weight-percent versus
  mole-percent wording requires verification against the primary source.
- Available metadata does not definitively resolve the EFS1/EFS2 specimen
  relationship; the repaired documentation avoids overclaiming it.

These limitations should be addressed transparently in any journal revision.
