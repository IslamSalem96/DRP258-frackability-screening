# Archived MATLAB-lineage outputs

These CSV/JSON files preserve the result lineage used for the corresponding
quantities in the submitted manuscript. They are archival artifacts, not
outputs from the Python scripts.

The MATLAB pipeline was not executed during the July 2026 repository validation.
The Python reimplementation differs in model/evaluation details and does not
reproduce every archived MATLAB value, most visibly EFS1 macro-F1 and the FSS
summary. `fss_cb_reference.json` is therefore kept here rather than under the
Python `results/` directory.

`manual_roi_audit_completed.csv` contains 32 documented judgement records and
reproduces the reported 8 reliable / 14 mixed / 10 ambiguous / 0 mismatch
totals. Pixel coordinates for those manually selected ROIs were not archived.
