import os
"""
Part 2 of the DRP-258 pipeline.
Computes:
  - EFS1->EFS2 strict transfer for bagged trees and HistGB (alternative-classifier baseline)
  - EFS1->EFS2 confusion matrix (the missing figure)
  - Memory + total runtime summary
"""
import scipy.io as sio
import numpy as np
import pandas as pd
import time, json, os, resource
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from sklearn.ensemble import BaggingClassifier, HistGradientBoostingClassifier
from sklearn.tree import DecisionTreeClassifier
from sklearn.metrics import f1_score, confusion_matrix, accuracy_score
from scipy.ndimage import uniform_filter
import warnings
from pathlib import Path
warnings.filterwarnings("ignore")

REPO_ROOT = Path(__file__).resolve().parent.parent
OUT = Path(os.environ.get("DRP258_OUT", REPO_ROOT / "results"))
FIGURES = Path(os.environ.get("DRP258_FIGURES", REPO_ROOT / "figures"))
OUT.mkdir(parents=True, exist_ok=True)
FIGURES.mkdir(parents=True, exist_ok=True)

# Re-load helpers & data (same as part1)
DRP = Path(os.environ.get("DRP258_DATA", REPO_ROOT / "data" / "DRP-258"))

def load_smart_network(p):
    mat = sio.loadmat(p, simplify_cells=True)
    net = mat['net_new_EFS_v7']
    return {'IW1': net['IW'][0], 'LW2': net['LW'][1,0], 'LW3': net['LW'][2,1],
            'b1': net['b'][0], 'b2': net['b'][1], 'b3': net['b'][2],
            'xmin': mat['inputs'].min(axis=1), 'xmax': mat['inputs'].max(axis=1)}

def apply_smart(X_raw, w):
    Xn = 2*(X_raw - w['xmin'][:,None])/(w['xmax']-w['xmin'])[:,None] - 1
    A1 = np.tanh(w['IW1'] @ Xn + w['b1'][:,None])
    A2 = np.tanh(w['LW2'] @ A1 + w['b2'][:,None])
    z = w['LW3'] @ A2 + w['b3'][:,None]
    return 1/(1+np.exp(-np.clip(z, -500, 500)))

def make_image_grids(compiled, w):
    x = compiled[0,:].astype(int); y = compiled[1,:].astype(int)
    nx, ny = x.max()+1, y.max()+1
    X_raw = compiled[2:10,:]
    sp = apply_smart(X_raw, w)
    eg = np.full((8, ny, nx), np.nan); sg = np.full((3, ny, nx), np.nan)
    for ei in range(8): eg[ei, y, x] = X_raw[ei,:]
    for si in range(3): sg[si, y, x] = sp[si,:]
    vm = np.zeros((ny, nx), dtype=bool); vm[y,x] = True
    return eg, sg, vm

def make_labels(sg, vm, ct=0.3):
    H, W = vm.shape
    lab = np.zeros((H,W), dtype=np.int8)
    st = np.stack([sg[2], sg[0], sg[1]])  # Q, C, Py
    am = np.argmax(st, axis=0); mp = np.max(st, axis=0)
    lab[vm] = (am[vm]+1).astype(np.int8)
    lab[(mp < ct) & vm] = 0
    return lab

def percentile_scale(a, v):
    p1, p99 = np.percentile(a[v], [1, 99])
    o = np.clip((a-p1)/max(p99-p1, 1e-30), 0, 1); o[~v] = 0; return o

def local_stats(a, v, size=5):
    aa = a.copy(); aa[~v] = 0
    mf = uniform_filter(aa, size=size, mode='reflect')
    sq = uniform_filter(aa**2, size=size, mode='reflect')
    return mf, np.sqrt(np.maximum(sq-mf**2, 0))

def build_features(eg, v):
    feats = []; scaled = []
    for ei in range(8):
        s = percentile_scale(eg[ei], v); scaled.append(s); feats.append(s)
    for ei in [1,2,3,5]:  # Ca, Fe, K, S
        m, sd = local_stats(scaled[ei], v); feats.append(m); feats.append(sd)
    return np.stack(feats, axis=-1)

def balanced_subsample(X, y, max_per_class=25000, seed=42):
    rng = np.random.default_rng(seed); cs = np.unique(y); k = []
    for c in cs:
        idx = np.where(y==c)[0]; n = min(max_per_class, len(idx))
        k.append(rng.choice(idx, n, replace=False))
    k = np.concatenate(k); rng.shuffle(k); return X[k], y[k]

# ============ LOAD ============
print("Loading data...")
t_total_start = time.time()
mat_e1 = sio.loadmat(f"{DRP}/Eagle Ford Shale 1 ('EFS1')/EFS1: Raw coupled µXRF-µXRD data/EFS1: Mineral Maps from SMART Mineral Mapper/Data_EFS1_input.mat", simplify_cells=True)
mat_e2 = sio.loadmat(f"{DRP}/Eagle Ford Shale 2: ('EFS2')/EFS2: Raw µXRF data/EFS2: Mineral Maps from SMART Mineral Mapper/Data_EFS2_input.mat", simplify_cells=True)
w = load_smart_network(f"{DRP}/Eagle Ford Shale 1 ('EFS1')/EFS1: Raw coupled µXRF-µXRD data/EFS1: Mineral Maps from SMART Mineral Mapper/Data_EFS1_trained_network.mat")
elem_e1, smart_e1, valid_e1 = make_image_grids(mat_e1['compiled_EFS_short'], w)
elem_e2, smart_e2, valid_e2 = make_image_grids(mat_e2['compiled_long_EFS'], w)
labels_e1 = make_labels(smart_e1, valid_e1)
labels_e2 = make_labels(smart_e2, valid_e2)
F_e1 = build_features(elem_e1, valid_e1)
F_e2 = build_features(elem_e2, valid_e2)

# ============ STRICT TRANSFER ============
print("\n--- EFS1 -> EFS2 strict transfer ---")
# Use all EFS1 labelled pixels for training (with balanced subsampling)
y_train_full = labels_e1.ravel()
X_train_full = F_e1.reshape(-1, 16)
valid_train = y_train_full > 0

y_test_full = labels_e2.ravel()
X_test_full = F_e2.reshape(-1, 16)
valid_test = y_test_full > 0

# Subsample EFS1 training set
X_train, y_train = balanced_subsample(X_train_full[valid_train], y_train_full[valid_train], 25000, seed=519)
X_test, y_test = X_test_full[valid_test], y_test_full[valid_test]
print(f"  Train: {len(y_train)} pixels (EFS1), Test: {len(y_test)} pixels (EFS2)")

# Also subsample EFS2 test set to keep evaluation fast (still very large)
rng = np.random.default_rng(519)
if len(y_test) > 200000:
    sub_idx = rng.choice(len(y_test), 200000, replace=False)
    X_test_eval = X_test[sub_idx]; y_test_eval = y_test[sub_idx]
else:
    X_test_eval = X_test; y_test_eval = y_test
print(f"  Eval subset: {len(y_test_eval)} pixels")

results = {}
predictions = {}
for clf_name in ['bagged', 'histgb']:
    print(f"\n  {clf_name}:")
    t0 = time.time()
    if clf_name == 'bagged':
        clf = BaggingClassifier(
            DecisionTreeClassifier(max_leaf_nodes=96, random_state=519),
            n_estimators=150, random_state=519, n_jobs=-1
        )
    else:
        clf = HistGradientBoostingClassifier(
            max_iter=150, max_depth=6, learning_rate=0.1, random_state=519
        )
    clf.fit(X_train, y_train)
    train_t = time.time() - t0
    t0 = time.time()
    y_pred = clf.predict(X_test_eval)
    pred_t = time.time() - t0
    
    acc = accuracy_score(y_test_eval, y_pred)
    mf1 = f1_score(y_test_eval, y_pred, average='macro')
    f1p = f1_score(y_test_eval, y_pred, average=None, labels=[1,2,3])
    y_b = (y_test_eval<=2).astype(int); p_b = (y_pred<=2).astype(int)
    bf1 = f1_score(y_b, p_b, average='binary')
    inter = ((y_b==1)&(p_b==1)).sum(); union = ((y_b==1)|(p_b==1)).sum()
    biou = inter / max(union, 1)
    cm = confusion_matrix(y_test_eval, y_pred, labels=[1,2,3])
    cm_norm = cm / cm.sum(axis=1, keepdims=True)
    
    print(f"    Train: {train_t:.1f}s, Predict {len(X_test_eval)} pixels: {pred_t:.1f}s")
    print(f"    Accuracy: {acc:.4f}")
    print(f"    Macro-F1: {mf1:.4f}")
    print(f"    Q F1: {f1p[0]:.4f}, C F1: {f1p[1]:.4f}, Py F1: {f1p[2]:.4f}")
    print(f"    Brittle F1: {bf1:.4f}, Brittle IoU: {biou:.4f}")
    print(f"    Confusion matrix (rows=true, cols=pred, labels Q,C,Py):")
    for row in cm_norm:
        print(f"      [{row[0]:.3f}  {row[1]:.3f}  {row[2]:.3f}]")
    
    results[clf_name] = {
        'accuracy': float(acc), 'macro_f1': float(mf1),
        'q_f1': float(f1p[0]), 'c_f1': float(f1p[1]), 'py_f1': float(f1p[2]),
        'brittle_f1': float(bf1), 'brittle_iou': float(biou),
        'train_time_s': float(train_t), 'pred_time_s': float(pred_t),
        'cm_normalized': cm_norm.tolist(),
        'cm_raw': cm.tolist(),
    }
    predictions[clf_name] = (y_pred, y_test_eval)

results["_metadata"] = {
    "training_population": "class-balanced EFS1 subset, max 25,000 pixels per class",
    "evaluation_population": "random 200,000-pixel EFS2 subset without class balancing",
    "random_seed": 519,
    "models_retrained_in_this_script": True,
}

with open(OUT / "transfer_results.json", "w") as f:
    json.dump(results, f, indent=2)

# ============ CONFUSION MATRIX FIGURE ============
print("\nMaking confusion matrix figure...")
fig, axes = plt.subplots(1, 2, figsize=(11, 5))
labels_str = ['Quartz', 'Calcite', 'Pyrite']
for ax, clf_name, title in [(axes[0], 'bagged', 'Bagged trees (manuscript)'),
                             (axes[1], 'histgb', 'Hist. gradient boosting')]:
    cm_norm = np.array(results[clf_name]['cm_normalized'])
    im = ax.imshow(cm_norm, cmap='Blues', vmin=0, vmax=1)
    ax.set_xticks([0,1,2]); ax.set_xticklabels(labels_str)
    ax.set_yticks([0,1,2]); ax.set_yticklabels(labels_str)
    ax.set_xlabel('Predicted (EFS1-trained)')
    ax.set_ylabel('SMART operational reference (EFS2)')
    ax.set_title(f'{title}\nMacro-F1 = {results[clf_name]["macro_f1"]:.3f},  Brittle F1 = {results[clf_name]["brittle_f1"]:.3f}')
    for i in range(3):
        for j in range(3):
            v = cm_norm[i,j]
            txt_color = 'white' if v > 0.5 else 'black'
            ax.text(j, i, f'{v:.3f}', ha='center', va='center', color=txt_color, fontsize=11)
    plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
plt.suptitle('EFS1 -> EFS2 strict transfer: normalized confusion matrices', fontsize=12)
plt.tight_layout()
plt.savefig(FIGURES / "figure_confusion_matrix_efs1_to_efs2.png", dpi=200, bbox_inches='tight')
plt.savefig(FIGURES / "figure_confusion_matrix_efs1_to_efs2.pdf", bbox_inches='tight')
print(f"  Saved confusion matrix to {FIGURES}/figure_confusion_matrix_efs1_to_efs2.png/pdf")

# ============ TOTAL RUNTIME / MEMORY ============
total_time = time.time() - t_total_start
mem_kb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
mem_mb = mem_kb / 1024 if os.uname().sysname == 'Linux' else mem_kb / (1024*1024)
print(f"\n=== Resource summary ===")
print(f"Total wall-clock time for this script: {total_time:.1f}s")
print(f"Peak RSS memory: {mem_mb:.0f} MB")

# Hardware info
print("\n=== System info ===")
import platform
print(f"  Platform: {platform.platform()}")
print(f"  Python: {platform.python_version()}")
# CPU
try:
    with open('/proc/cpuinfo') as f:
        for line in f:
            if 'model name' in line:
                print(f"  CPU: {line.split(':')[1].strip()}")
                break
    n_cores = os.cpu_count()
    print(f"  Cores: {n_cores}")
except Exception:
    pass

with open(OUT / "runtime_summary.json", "w") as f:
    json.dump({
        'total_time_s': float(total_time),
        'peak_memory_mb': float(mem_mb),
        'cpu_cores': int(os.cpu_count()),
        'platform': platform.platform(),
        'python_version': platform.python_version()
    }, f, indent=2)
print(f"Saved {OUT}/runtime_summary.json")
