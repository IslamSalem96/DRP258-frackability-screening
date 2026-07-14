"""
Generate spatial map panels for the manuscript:
  - EFS1: Ca, Fe, S maps + SMART labels + ML prediction + BIcal + confidence
  - EFS2: same panel set
These are the "nice visuals" that show readers what the data actually looks like.
"""
import scipy.io as sio
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from sklearn.ensemble import BaggingClassifier
from sklearn.tree import DecisionTreeClassifier
from scipy.ndimage import uniform_filter
import os, time, warnings
from pathlib import Path

from brittleness import compute_bical

warnings.filterwarnings("ignore")

REPO_ROOT = Path(__file__).resolve().parent.parent
OUT = Path(os.environ.get("DRP258_OUT", REPO_ROOT / "results"))
FIGURES = Path(os.environ.get("DRP258_FIGURES", REPO_ROOT / "figures"))
OUT.mkdir(parents=True, exist_ok=True)
FIGURES.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({'font.size': 9, 'font.family': 'serif'})

DRP = Path(os.environ.get("DRP258_DATA", REPO_ROOT / "data" / "DRP-258"))

# --- SMART network helper ---
def load_smart(p):
    m = sio.loadmat(p, simplify_cells=True); n = m['net_new_EFS_v7']
    return {'IW1':n['IW'][0],'LW2':n['LW'][1,0],'LW3':n['LW'][2,1],
            'b1':n['b'][0],'b2':n['b'][1],'b3':n['b'][2],
            'xmin':m['inputs'].min(axis=1),'xmax':m['inputs'].max(axis=1)}

def smart(X, w):
    Xn = 2*(X-w['xmin'][:,None])/(w['xmax']-w['xmin'])[:,None]-1
    A1 = np.tanh(w['IW1']@Xn+w['b1'][:,None])
    A2 = np.tanh(w['LW2']@A1+w['b2'][:,None])
    return 1/(1+np.exp(-np.clip(w['LW3']@A2+w['b3'][:,None],-500,500)))

def grids(compiled, w):
    x = compiled[0,:].astype(int); y = compiled[1,:].astype(int)
    nx, ny = x.max()+1, y.max()+1
    X = compiled[2:10,:]; sp = smart(X, w)
    eg = np.full((8,ny,nx), np.nan); sg = np.full((3,ny,nx), np.nan)
    for i in range(8): eg[i,y,x] = X[i,:]
    for i in range(3): sg[i,y,x] = sp[i,:]
    vm = np.zeros((ny,nx), dtype=bool); vm[y,x] = True
    return eg, sg, vm

def labels_from_smart(sg, vm, ct=0.3):
    H, W = vm.shape; lab = np.zeros((H,W), dtype=np.int8)
    stacked = np.stack([sg[2], sg[0], sg[1]])  # Q, C, Py
    am = np.argmax(stacked, axis=0); mp = np.max(stacked, axis=0)
    lab[vm] = (am[vm]+1).astype(np.int8)
    lab[(mp<ct) & vm] = 0
    return lab

def pscale(a, v):
    p1,p99 = np.percentile(a[v],[1,99])
    o = np.clip((a-p1)/max(p99-p1,1e-30),0,1); o[~v]=0; return o

def features(eg, v):
    F = []; sc = []
    for i in range(8): s = pscale(eg[i],v); sc.append(s); F.append(s)
    for i in [1,2,3,5]:
        a = sc[i].copy(); a[~v]=0
        m = uniform_filter(a,5,mode='reflect')
        sq = uniform_filter(a**2,5,mode='reflect')
        sd = np.sqrt(np.maximum(sq-m**2,0))
        F.append(m); F.append(sd)
    return np.stack(F, axis=-1)

# --- Load + train ---
print("Loading...")
m1 = sio.loadmat(f"{DRP}/Eagle Ford Shale 1 ('EFS1')/EFS1: Raw coupled µXRF-µXRD data/EFS1: Mineral Maps from SMART Mineral Mapper/Data_EFS1_input.mat", simplify_cells=True)
m2 = sio.loadmat(f"{DRP}/Eagle Ford Shale 2: ('EFS2')/EFS2: Raw µXRF data/EFS2: Mineral Maps from SMART Mineral Mapper/Data_EFS2_input.mat", simplify_cells=True)
w = load_smart(f"{DRP}/Eagle Ford Shale 1 ('EFS1')/EFS1: Raw coupled µXRF-µXRD data/EFS1: Mineral Maps from SMART Mineral Mapper/Data_EFS1_trained_network.mat")

eg1, sg1, v1 = grids(m1['compiled_EFS_short'], w)
eg2, sg2, v2 = grids(m2['compiled_long_EFS'], w)
lab1 = labels_from_smart(sg1, v1)
lab2 = labels_from_smart(sg2, v2)
F1 = features(eg1, v1)
F2 = features(eg2, v2)

print("Training EFS1 bagged classifier on full EFS1...")
y1 = lab1.ravel(); X1 = F1.reshape(-1,16); vmask = y1>0
rng = np.random.default_rng(519)
# Balanced subsample for training
idx_list=[]
for c in [1,2,3]:
    cid = np.where(vmask & (y1==c))[0]
    idx_list.append(rng.choice(cid, min(25000, len(cid)), replace=False))
trn = np.concatenate(idx_list); rng.shuffle(trn)
clf = BaggingClassifier(DecisionTreeClassifier(max_leaf_nodes=96, random_state=519),
                       n_estimators=150, random_state=519, n_jobs=-1)
t0 = time.time(); clf.fit(X1[trn], y1[trn]); print(f"  Trained in {time.time()-t0:.1f}s")

# Predict full grids
def predict_grid(F, valid, clf):
    H, W, D = F.shape
    Xflat = F.reshape(-1, D)
    pred = np.zeros(H*W, dtype=np.int8)
    proba = np.zeros((H*W, 3))
    v = valid.ravel()
    p = clf.predict(Xflat[v])
    pr = clf.predict_proba(Xflat[v])
    pred[v] = p.astype(np.int8); proba[v] = pr
    return pred.reshape(H,W), proba.reshape(H,W,3)

print("Predicting EFS1 and EFS2 maps...")
pred1, pr1 = predict_grid(F1, v1, clf)
pred2, pr2 = predict_grid(F2, v2, clf)
conf1 = pr1.max(axis=2)
conf2 = pr2.max(axis=2)

# Python sensitivity proxy: Clay_cal from K and OM_cal from S. These are not
# the archived MATLAB calibration factors used for the manuscript FSS values.
def calibrated_maps(pr, eg, valid):
    # pr: (H,W,3), canonical order [Q=class 1, C=class 2, Py=class 3]
    q = pr[:, :, 0]
    c = pr[:, :, 1]
    brittle_prob = q + c
    K = pscale(eg[3], valid)
    S = pscale(eg[5], valid)
    clay_cal = 0.5*K
    om_cal = 0.3*S
    bical = compute_bical(q, c, clay_cal, om_cal)
    bical[~valid] = np.nan
    return brittle_prob, clay_cal, om_cal, bical

brittle1, clay1, om1, bical1 = calibrated_maps(pr1, eg1, v1)
brittle2, clay2, om2, bical2 = calibrated_maps(pr2, eg2, v2)

# Persist the complete prediction maps consumed by 05_fss_monte_carlo.py.
# The files are generated artifacts and are ignored by git.
np.savez_compressed(
    OUT / "efs1_arrays.npz",
    brittle_prob=brittle1,
    confidence=conf1,
    bical=bical1,
    valid=v1,
    clay_cal=clay1,
    om_cal=om1,
)
np.savez_compressed(
    OUT / "efs2_arrays.npz",
    brittle_prob=brittle2,
    confidence=conf2,
    bical=bical2,
    valid=v2,
    clay_cal=clay2,
    om_cal=om2,
)
print(f"Wrote prediction arrays to {OUT}")

print("Rendering maps...")

# ============================================================
# Figure 1: EFS1 spatial panels
# ============================================================
fig, axes = plt.subplots(2, 3, figsize=(11, 8))
panels = [
    ('Ca (norm.)', pscale(eg1[1], v1), 'YlOrBr'),
    ('Fe (norm.)', pscale(eg1[2], v1), 'YlGn'),
    ('S (norm.)',  pscale(eg1[5], v1), 'Purples'),
    ('SMART labels', lab1, ListedColormap(['white','#e1c16e','#5c8aa8','#d96b6b'])),
    ('ML prediction', pred1, ListedColormap(['white','#e1c16e','#5c8aa8','#d96b6b'])),
    (r'BI$_{cal}$', bical1, 'RdYlGn'),
]
for ax, (name, data, cmap) in zip(axes.ravel(), panels):
    d = data.astype(float)
    if name in ('SMART labels', 'ML prediction'):
        d = np.where(v1, d, 0)
        im = ax.imshow(d, cmap=cmap, vmin=0, vmax=3, interpolation='nearest')
    else:
        d = np.where(v1, d, np.nan)
        im = ax.imshow(d, cmap=cmap, interpolation='nearest')
    ax.set_title(name, fontsize=10)
    ax.set_xticks([]); ax.set_yticks([])
    if name in ('SMART labels', 'ML prediction'):
        from matplotlib.patches import Patch
        legend = [Patch(facecolor='#e1c16e', edgecolor='gray', label='Quartz'),
                  Patch(facecolor='#5c8aa8', edgecolor='gray', label='Calcite'),
                  Patch(facecolor='#d96b6b', edgecolor='gray', label='Pyrite')]
        ax.legend(handles=legend, loc='upper left', fontsize=7, framealpha=0.9, handlelength=1.2)
    else:
        cb = plt.colorbar(im, ax=ax, fraction=0.046, pad=0.02)
        cb.ax.tick_params(labelsize=7)
plt.suptitle('EFS1 spatial maps (251 × 251 pixels): elemental channels, SMART reference labels,\nML prediction, and calibrated brittleness proxy', fontsize=11, y=0.995)
plt.tight_layout()
plt.savefig(FIGURES / "figure_EFS1_panels.png", dpi=180, bbox_inches='tight')
plt.close()
print("Wrote figure_EFS1_panels.png")

# ============================================================
# Figure 2: EFS2 spatial panels (much larger; crop center for visibility)
# ============================================================
# EFS2 is 501 x 1752; downsample for figure
def ds(a, fy=2, fx=4):
    return a[::fy, ::fx]

fig, axes = plt.subplots(6, 1, figsize=(10, 9.5))
panels = [
    ('Ca (norm.)', pscale(eg2[1], v2), 'YlOrBr'),
    ('Fe (norm.)', pscale(eg2[2], v2), 'YlGn'),
    ('S (norm.)',  pscale(eg2[5], v2), 'Purples'),
    ('SMART labels (EFS2)', lab2, ListedColormap(['white','#e1c16e','#5c8aa8','#d96b6b'])),
    ('ML prediction (strict EFS1→EFS2 transfer)', pred2, ListedColormap(['white','#e1c16e','#5c8aa8','#d96b6b'])),
    (r'BI$_{cal}$ (strict transfer)', bical2, 'RdYlGn'),
]
for ax, (name, data, cmap) in zip(axes, panels):
    d = ds(data.astype(float))
    vmask_ds = ds(v2)
    if 'labels' in name or 'prediction' in name:
        d = np.where(vmask_ds, d, 0)
        im = ax.imshow(d, cmap=cmap, vmin=0, vmax=3, interpolation='nearest', aspect='auto')
    else:
        d = np.where(vmask_ds, d, np.nan)
        im = ax.imshow(d, cmap=cmap, interpolation='nearest', aspect='auto')
    ax.set_title(name, fontsize=10, loc='left', pad=2)
    ax.set_xticks([]); ax.set_yticks([])
    cb = plt.colorbar(im, ax=ax, fraction=0.025, pad=0.01)
    cb.ax.tick_params(labelsize=7)
plt.suptitle('EFS2 spatial maps (501 × 1752 pixels): SMART labels are carbonate-rich;\nstrict-transfer ML prediction over-classifies calcite as quartz', fontsize=11, y=0.998)
plt.tight_layout()
plt.savefig(FIGURES / "figure_EFS2_panels.png", dpi=180, bbox_inches='tight')
plt.close()
print("Wrote figure_EFS2_panels.png")

# ============================================================
# Figure 3: EFS1 vs EFS2 side-by-side mineral predictions (key visual)
# ============================================================
fig = plt.figure(figsize=(11.5, 5.2))
gs = fig.add_gridspec(2, 2, height_ratios=[1, 1], width_ratios=[1, 3.5], hspace=0.25, wspace=0.18)

# EFS1 SMART
ax = fig.add_subplot(gs[0, 0])
d = np.where(v1, lab1.astype(float), 0)
ax.imshow(d, cmap=ListedColormap(['white','#e1c16e','#5c8aa8','#d96b6b']), vmin=0, vmax=3, interpolation='nearest')
ax.set_title('EFS1 — SMART labels', fontsize=10); ax.set_xticks([]); ax.set_yticks([])

# EFS2 SMART
ax = fig.add_subplot(gs[0, 1])
d = np.where(ds(v2), ds(lab2).astype(float), 0)
ax.imshow(d, cmap=ListedColormap(['white','#e1c16e','#5c8aa8','#d96b6b']), vmin=0, vmax=3, interpolation='nearest', aspect='auto')
ax.set_title('EFS2 — SMART labels (carbonate-rich)', fontsize=10); ax.set_xticks([]); ax.set_yticks([])

# EFS1 ML
ax = fig.add_subplot(gs[1, 0])
d = np.where(v1, pred1.astype(float), 0)
ax.imshow(d, cmap=ListedColormap(['white','#e1c16e','#5c8aa8','#d96b6b']), vmin=0, vmax=3, interpolation='nearest')
ax.set_title('EFS1 — full-model prediction (visualization only)', fontsize=10); ax.set_xticks([]); ax.set_yticks([])

# EFS2 ML
ax = fig.add_subplot(gs[1, 1])
d = np.where(ds(v2), ds(pred2).astype(float), 0)
ax.imshow(d, cmap=ListedColormap(['white','#e1c16e','#5c8aa8','#d96b6b']), vmin=0, vmax=3, interpolation='nearest', aspect='auto')
ax.set_title('EFS2 — ML prediction (strict EFS1→EFS2 transfer: quartz-rich)', fontsize=10, color='#c1392b'); ax.set_xticks([]); ax.set_yticks([])

# Single legend
from matplotlib.patches import Patch
legend = [Patch(facecolor='#e1c16e', edgecolor='gray', label='Quartz'),
          Patch(facecolor='#5c8aa8', edgecolor='gray', label='Calcite'),
          Patch(facecolor='#d96b6b', edgecolor='gray', label='Pyrite')]
fig.legend(handles=legend, loc='lower center', ncol=3, fontsize=10, frameon=False, bbox_to_anchor=(0.5, -0.02))
plt.savefig(FIGURES / "figure_EFS1_EFS2_comparison.png", dpi=180, bbox_inches='tight')
plt.close()
print("Wrote figure_EFS1_EFS2_comparison.png")

# ============================================================
