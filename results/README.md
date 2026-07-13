# Python-lineage results

The JSON files in this directory are cached outputs from the Python analysis
lineage. They are not interchangeable with the archived MATLAB results in
`../legacy_matlab_outputs/`.

- `efs1_cv_results.json`: Python EFS1 spatial-block cross-validation.
- `transfer_results.json`: Python EFS1-to-EFS2 transfer on the seeded random
  200,000-pixel EFS2 evaluation subset.
- `runtime_summary.json`: machine-dependent timing from the cached run.
- `provenance_manifest.csv`: claim-level reconciliation across both lineages.

Running the scripts may also create `grouped_metrics.json`,
`python_fss_cb_results.json`, and large `efs1_arrays.npz` / `efs2_arrays.npz`
files. The NPZ files are intentionally ignored by git.
