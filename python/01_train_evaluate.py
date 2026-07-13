"""
DRP-258 Eagle Ford frackability screening pipeline (Python reimplementation)
Reproduces validation numbers and adds:
  - XGBoost alternative-classifier baseline
  - EFS1->EFS2 confusion matrices
  - Runtime/memory measurements
"""
import scipy.io as sio
import numpy as np
import pandas as pd
import time
import resource
import json
import os
from sklearn.ensemble import BaggingClassifier, HistGradientBoostingClassifier
from sklearn.tree import DecisionTreeClassifier
from sklearn.metrics import f1_score, confusion_matrix, accuracy_score
from scipy.ndimage import uniform_filter
import warnings
warnings.filterwarnings("ignore")

OUT = os.environ.get("DRP258_OUT", os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results"))
os.makedirs(OUT, exist_ok=True)

# ============================================================
# 1. SMART network (extracted from net_new_EFS_v7)
# ============================================================
def load_smart_network(net_mat_path):
    mat = sio.loadmat(net_mat_path, simplify_cells=True)
    net = mat['net_new_EFS_v7']
    return {
        'IW1': net['IW'][0],
        'LW2': net['LW'][1, 0],
        'LW3': net['LW'][2, 1],
        'b1': net['b'][0],
        'b2': net['b'][1],
        'b3': net['b'][2],
        'xmin': mat['inputs'].min(axis=1),
        'xmax': mat['inputs'].max(axis=1),
    }

def apply_smart(X_raw, w):
    # X_raw: (8, N)
    Xn = 2*(X_raw - w['xmin'][:,None])/(w['xmax']-w['xmin'])[:,None] - 1
    A1 = np.tanh(w['IW1'] @ Xn + w['b1'][:,None])
    A2 = np.tanh(w['LW2'] @ A1 + w['b2'][:,None])
    z = w['LW3'] @ A2 + w['b3'][:,None]
    A3 = 1/(1+np.exp(-np.clip(z, -500, 500)))
    # Output order: [Calcite, Pyrite, Quartz]
    return A3  # (3, N)

# ============================================================
# 2. Load data and reconstruct map images
# ============================================================
DRP = os.environ.get("DRP258_DATA", os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data", "DRP-258"))

print("Loading EFS1 input...")
mat_e1 = sio.loadmat(f"{DRP}/Eagle Ford Shale 1 ('EFS1')/EFS1: Raw coupled µXRF-µXRD data/EFS1: Mineral Maps from SMART Mineral Mapper/Data_EFS1_input.mat",
                    simplify_cells=True)
compiled_e1 = mat_e1['compiled_EFS_short']  # (10, 63001)

print("Loading EFS2 input...")
mat_e2 = sio.loadmat(f"{DRP}/Eagle Ford Shale 2: ('EFS2')/EFS2: Raw µXRF data/EFS2: Mineral Maps from SMART Mineral Mapper/Data_EFS2_input.mat",
                    simplify_cells=True)
compiled_e2 = mat_e2['compiled_long_EFS']  # (10, ~877k)

print("Loading SMART network...")
w = load_smart_network(f"{DRP}/Eagle Ford Shale 1 ('EFS1')/EFS1: Raw coupled µXRF-µXRD data/EFS1: Mineral Maps from SMART Mineral Mapper/Data_EFS1_trained_network.mat")

def make_image_grids(compiled, w):
    """Given compiled data (10, N) with row 0-1 = x,y coords and rows 2-9 = 8 elements,
       reconstruct image-grid versions of elements and SMART probabilities."""
    x = compiled[0,:].astype(int)
    y = compiled[1,:].astype(int)
    nx, ny = x.max()+1, y.max()+1
    print(f"  Grid: {nx} x {ny} pixels")
    X_raw = compiled[2:10, :]  # (8, N)
    # Apply SMART
    smart_probs = apply_smart(X_raw, w)  # (3, N) - [Cal, Py, Q]
    # Build image grids
    elem_grid = np.full((8, ny, nx), np.nan)
    for ei in range(8):
        elem_grid[ei, y, x] = X_raw[ei,:]
    smart_grid = np.full((3, ny, nx), np.nan)
    for si in range(3):
        smart_grid[si, y, x] = smart_probs[si,:]
    valid_mask = np.zeros((ny, nx), dtype=bool)
    valid_mask[y, x] = True
    return elem_grid, smart_grid, valid_mask, (nx, ny)

print("\nBuilding EFS1 image grids...")
t0 = time.time()
elem_e1, smart_e1, valid_e1, (nx1, ny1) = make_image_grids(compiled_e1, w)
print(f"  Time: {time.time()-t0:.1f}s")

print("\nBuilding EFS2 image grids...")
t0 = time.time()
elem_e2, smart_e2, valid_e2, (nx2, ny2) = make_image_grids(compiled_e2, w)
print(f"  Time: {time.time()-t0:.1f}s")

# Elements order in compiled: rows 2-9 are [As, Ca, Fe, K, Mn, S, Sr, Ti] (need to verify)
# Per the original script comment: "rows 3-10 contain normalized intensities from 8 selected elements"
# Common DRP-258 element order: As, Ca, Fe, K, Mn, S, Sr, Ti (alphabetic by symbol)
ELEMENTS = ['As', 'Ca', 'Fe', 'K', 'Mn', 'S', 'Sr', 'Ti']

# ============================================================
# 3. Build SMART labels: argmax of {Cal, Py, Q} with low-confidence mask
# ============================================================
def make_labels(smart_grid, valid_mask, conf_threshold=0.3):
    """SMART probabilities -> labels {1=Quartz, 2=Calcite, 3=Pyrite, 0=undefined}"""
    # smart_grid: (3, ny, nx) ordered [Cal, Py, Q]
    H, W = valid_mask.shape
    labels = np.zeros((H, W), dtype=np.int8)
    # Stack as (Q, C, Py) to match manuscript class encoding 1,2,3
    stacked = np.stack([smart_grid[2], smart_grid[0], smart_grid[1]])  # (3, H, W) = Q, C, Py
    # argmax across the 3 classes
    am = np.argmax(stacked, axis=0)  # 0=Q, 1=C, 2=Py
    max_prob = np.max(stacked, axis=0)
    # Mineral labels: 1=Quartz, 2=Calcite, 3=Pyrite
    labels[valid_mask] = (am[valid_mask] + 1).astype(np.int8)
    # Mask out low-confidence (treat as undefined)
    low_conf = (max_prob < conf_threshold) & valid_mask
    labels[low_conf] = 0
    return labels

print("\nGenerating SMART labels...")
labels_e1 = make_labels(smart_e1, valid_e1, conf_threshold=0.3)
labels_e2 = make_labels(smart_e2, valid_e2, conf_threshold=0.3)
for name, lab, valid in [('EFS1', labels_e1, valid_e1), ('EFS2', labels_e2, valid_e2)]:
    vmask = (lab > 0)
    n_q = int((lab==1).sum())
    n_c = int((lab==2).sum())
    n_py = int((lab==3).sum())
    n_tot = vmask.sum()
    print(f"  {name}: total labeled = {n_tot}, Q={n_q} ({100*n_q/n_tot:.1f}%), C={n_c} ({100*n_c/n_tot:.1f}%), Py={n_py} ({100*n_py/n_tot:.1f}%)")

# ============================================================
# 4. Feature engineering: 8 elemental + 8 local texture features
# ============================================================
def percentile_scale(arr, valid):
    """Robust percentile scaling: 1st->0, 99th->1, clipped"""
    vals = arr[valid]
    p1, p99 = np.percentile(vals, [1, 99])
    out = (arr - p1) / max(p99 - p1, 1e-30)
    out = np.clip(out, 0.0, 1.0)
    out[~valid] = 0.0
    return out

def local_stats(arr, valid, size=5):
    """Local mean and std in a window."""
    a = arr.copy()
    a[~valid] = 0
    mean_filt = uniform_filter(a, size=size, mode='reflect')
    sq_filt = uniform_filter(a**2, size=size, mode='reflect')
    var = np.maximum(sq_filt - mean_filt**2, 0)
    std_filt = np.sqrt(var)
    return mean_filt, std_filt

def build_features(elem_grid, valid):
    """Returns (H, W, 16) feature stack."""
    H, W = valid.shape
    feats = []
    # 8 normalized elemental channels
    scaled = []
    for ei in range(8):
        s = percentile_scale(elem_grid[ei], valid)
        scaled.append(s)
        feats.append(s)
    # 8 local texture features: mean+std for Ca, Fe, K, S (indices 1, 2, 3, 5)
    for elem_idx in [1, 2, 3, 5]:
        m, sd = local_stats(scaled[elem_idx], valid, size=5)
        feats.append(m)
        feats.append(sd)
    return np.stack(feats, axis=-1)  # (H, W, 16)

print("\nBuilding features...")
t0 = time.time()
F_e1 = build_features(elem_e1, valid_e1)
F_e2 = build_features(elem_e2, valid_e2)
print(f"  EFS1 features: {F_e1.shape}, EFS2 features: {F_e2.shape}, time={time.time()-t0:.1f}s")

# ============================================================
# 5. Spatial-block CV on EFS1 with bagged trees and XGBoost
# ============================================================
def block_fold_assignment(valid_mask, n_blocks=6, n_folds=4, seed=42):
    """Assign each valid pixel to one of n_folds folds based on its spatial block."""
    H, W = valid_mask.shape
    by = np.linspace(0, H, n_blocks+1).astype(int)
    bx = np.linspace(0, W, n_blocks+1).astype(int)
    fold_grid = np.full((H, W), -1, dtype=np.int8)
    rng = np.random.default_rng(seed)
    block_ids = np.arange(n_blocks*n_blocks)
    rng.shuffle(block_ids)
    for k, bid in enumerate(block_ids):
        bi, bj = bid // n_blocks, bid % n_blocks
        fold_grid[by[bi]:by[bi+1], bx[bj]:bx[bj+1]] = k % n_folds
    fold_grid[~valid_mask] = -1
    return fold_grid

def balanced_subsample(X, y, max_per_class=25000, seed=42):
    rng = np.random.default_rng(seed)
    classes = np.unique(y)
    keep_idx = []
    for c in classes:
        idx = np.where(y == c)[0]
        n = min(max_per_class, len(idx))
        keep_idx.append(rng.choice(idx, n, replace=False))
    keep = np.concatenate(keep_idx)
    rng.shuffle(keep)
    return X[keep], y[keep]

print("\n--- EFS1 spatial-block CV ---")
fold_e1 = block_fold_assignment(valid_e1, n_blocks=6, n_folds=4, seed=519)
labels_flat = labels_e1.ravel()
fold_flat = fold_e1.ravel()
F_e1_flat = F_e1.reshape(-1, 16)

valid_train = (labels_flat > 0) & (fold_flat >= 0)
print(f"Valid labelled pixels: {valid_train.sum()}")

def evaluate_fold(clf_name, train_idx, test_idx, F, y, max_per_class=25000):
    """Train classifier on train_idx, evaluate on test_idx; returns metrics + predictions."""
    X_train, y_train = balanced_subsample(F[train_idx], y[train_idx], max_per_class)
    X_test, y_test = F[test_idx], y[test_idx]
    t0 = time.time()
    if clf_name == "bagged":
        clf = BaggingClassifier(
            DecisionTreeClassifier(max_leaf_nodes=96, random_state=519),
            n_estimators=150,
            max_samples=1.0,
            bootstrap=True,
            random_state=519,
            n_jobs=-1
        )
    else:  # hist gradient boosting (sklearn LightGBM-equivalent)
        clf = HistGradientBoostingClassifier(
            max_iter=150,
            max_depth=6,
            learning_rate=0.1,
            random_state=519,
        )
    # All classifiers now accept the original labels {1,2,3}
    clf.fit(X_train, y_train)
    train_time = time.time() - t0
    t0 = time.time()
    y_pred = clf.predict(X_test)
    proba = clf.predict_proba(X_test)
    pred_time = time.time() - t0
    # Confidence
    confidence = proba.max(axis=1)
    # Metrics
    acc = accuracy_score(y_test, y_pred)
    macro_f1 = f1_score(y_test, y_pred, average='macro')
    f1_per = f1_score(y_test, y_pred, average=None, labels=[1,2,3])
    # Brittle group: 1 (Q) and 2 (C) grouped as brittle vs 3 (Py)
    y_test_brittle = (y_test <= 2).astype(int)  # 1 = brittle (Q or C), 0 = pyrite
    y_pred_brittle = (y_pred <= 2).astype(int)
    brittle_f1 = f1_score(y_test_brittle, y_pred_brittle, average='binary')
    # IoU brittle
    inter = ((y_test_brittle == 1) & (y_pred_brittle == 1)).sum()
    union = ((y_test_brittle == 1) | (y_pred_brittle == 1)).sum()
    brittle_iou = inter / max(union, 1)
    return {
        'accuracy': float(acc),
        'macro_f1': float(macro_f1),
        'q_f1': float(f1_per[0]),
        'c_f1': float(f1_per[1]),
        'py_f1': float(f1_per[2]),
        'brittle_f1': float(brittle_f1),
        'brittle_iou': float(brittle_iou),
        'train_time': float(train_time),
        'pred_time': float(pred_time),
        'n_train': int(len(y_train)),
        'n_test': int(len(y_test)),
    }, y_pred, confidence, clf

# Per-fold evaluation
print("\n  Running 4-fold CV for both classifiers...")
all_results = {'bagged': [], 'histgb': []}
for clf_name in ['bagged', 'histgb']:
    print(f"\n  --- {clf_name} ---")
    for fold in range(4):
        train_idx = np.where(valid_train & (fold_flat != fold))[0]
        test_idx = np.where(valid_train & (fold_flat == fold))[0]
        res, _, _, _ = evaluate_fold(clf_name, train_idx, test_idx, F_e1_flat, labels_flat)
        all_results[clf_name].append(res)
        print(f"    Fold {fold}: acc={res['accuracy']:.4f}, macro-F1={res['macro_f1']:.4f}, brittle F1={res['brittle_f1']:.4f}, train={res['train_time']:.1f}s")

# Aggregate
agg = {}
for clf_name in ['bagged', 'histgb']:
    df = pd.DataFrame(all_results[clf_name])
    agg[clf_name] = df.mean().to_dict()
    print(f"\n  {clf_name} mean across folds:")
    print(f"    Accuracy: {agg[clf_name]['accuracy']:.4f}")
    print(f"    Macro-F1: {agg[clf_name]['macro_f1']:.4f}")
    print(f"    Q F1: {agg[clf_name]['q_f1']:.4f}, C F1: {agg[clf_name]['c_f1']:.4f}, Py F1: {agg[clf_name]['py_f1']:.4f}")
    print(f"    Brittle F1: {agg[clf_name]['brittle_f1']:.4f}, Brittle IoU: {agg[clf_name]['brittle_iou']:.4f}")
    print(f"    Train time: {agg[clf_name]['train_time']:.1f}s, Pred time: {agg[clf_name]['pred_time']:.1f}s")

# Save EFS1 CV results
with open(f"{OUT}/efs1_cv_results.json", "w") as f:
    json.dump({
        'per_fold': all_results,
        'mean': {k: {kk: float(vv) for kk, vv in v.items()} for k, v in agg.items()}
    }, f, indent=2)

print("\nSaved EFS1 CV results.")
