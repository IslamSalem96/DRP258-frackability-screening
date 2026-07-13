import os
"""
Prevalence-aware grouped metrics for EFS2 strict transfer.

Computes, from the raw confusion matrix in transfer_results.json:
  - class prevalence
  - all-brittle trivial baseline F1
  - model brittle-group F1
  - balanced accuracy, MCC, sensitivity, specificity

These characterise the brittle/non-brittle grouped evaluation under strong
class imbalance and make the trivial all-brittle comparison explicit.

Run:  python compute_grouped_metrics.py   (expects transfer_results.json alongside)
"""
import json
import numpy as np
from pathlib import Path


def grouped_metrics_from_cm(cm_raw):
    """cm_raw: 3x3 [true][pred], classes 0=Q,1=C,2=Py. Brittle={Q,C}, non-brittle={Py}."""
    cm = np.array(cm_raw, dtype=float)
    # Collapse to brittle (Q+C) vs non-brittle (Py)
    # true brittle = rows 0,1 ; true non-brittle = row 2
    # pred brittle = cols 0,1 ; pred non-brittle = col 2
    TP = cm[0:2, 0:2].sum()   # true brittle, pred brittle
    FN = cm[0:2, 2].sum()     # true brittle, pred non-brittle
    FP = cm[2, 0:2].sum()     # true non-brittle, pred brittle
    TN = cm[2, 2]             # true non-brittle, pred non-brittle

    total = TP + FN + FP + TN
    prevalence_brittle = (TP + FN) / total

    # Model brittle-group F1
    precision = TP / (TP + FP) if (TP + FP) else 0
    recall = TP / (TP + FN) if (TP + FN) else 0
    f1 = 2 * precision * recall / (precision + recall) if (precision + recall) else 0

    # All-brittle trivial baseline: predict everything brittle
    tb_TP = TP + FN   # all true brittle now correctly "predicted" brittle
    tb_FP = FP + TN   # all true non-brittle wrongly predicted brittle
    tb_FN = 0
    tb_precision = tb_TP / (tb_TP + tb_FP)
    tb_recall = 1.0
    tb_f1 = 2 * tb_precision * tb_recall / (tb_precision + tb_recall)

    sensitivity = recall                      # TPR for brittle
    specificity = TN / (TN + FP) if (TN + FP) else 0
    balanced_acc = 0.5 * (sensitivity + specificity)

    # MCC
    num = (TP * TN) - (FP * FN)
    den = np.sqrt((TP + FP) * (TP + FN) * (TN + FP) * (TN + FN))
    mcc = num / den if den else 0

    return {
        "prevalence_brittle": prevalence_brittle,
        "model_brittle_f1": f1,
        "all_brittle_baseline_f1": tb_f1,
        "balanced_accuracy": balanced_acc,
        "mcc": mcc,
        "sensitivity": sensitivity,
        "specificity": specificity,
    }


if __name__ == "__main__":
    repo_root = Path(__file__).resolve().parent.parent
    results_dir = Path(os.environ.get("DRP258_OUT", repo_root / "results"))
    transfer_path = results_dir / "transfer_results.json"
    try:
        with transfer_path.open(encoding="utf-8") as handle:
            tr = json.load(handle)
    except FileNotFoundError:
        raise SystemExit(f"Missing {transfer_path}; run 02_transfer_confusion.py first.")

    output = {}
    for model in ("bagged", "histgb"):
        cm_raw = tr[model]["cm_raw"]
        m = grouped_metrics_from_cm(cm_raw)
        output[model] = m
        print(f"\n=== EFS2 strict transfer, {model} ===")
        for k, v in m.items():
            print(f"  {k:26s}: {v:.4f}")
        gap = m["model_brittle_f1"] - m["all_brittle_baseline_f1"]
        print(f"  --> model beats trivial baseline by only {gap:+.4f} in F1")

    output_path = results_dir / "grouped_metrics.json"
    with output_path.open("w", encoding="utf-8") as handle:
        json.dump(output, handle, indent=2)
    print(f"\nWrote {output_path}")
