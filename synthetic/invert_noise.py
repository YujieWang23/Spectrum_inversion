"""
Noise sensitivity test — SSIM misfit (blind inversion, coarse-grid recipe).

True model:  Vs = 0.40 km/s (0-30 m), 0.85 km/s (30-60 m), 1.35 km/s (60 m+).

Parameterization follows the proven blind-inversion recipe:
  - Coarse layer grid: 10 layers = 9 overburden (4->16 m, linear) + half-space.
  - 10 control points = 9 depth knots + 1 half-space Vs.
  - misfit = (1 - SSIM) over {f < fmax, c > 0.20 km/s} + first-difference smooth.
  - DE-only: popsize=20, maxiter=200, workers=-1.
  - Blind: uniform 0.80 km/s init, wide monotonic per-depth bounds.

Saves per-noise results to results/noise_sensitivity_ssim.npz (self-contained).
"""
import os, sys, time, uuid
import multiprocessing
multiprocessing.set_start_method("fork", force=True)

import numpy as np
from scipy.optimize import differential_evolution
from scipy.ndimage import gaussian_filter
from skimage.metrics import structural_similarity as ssim

_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
_PROJ_DIR = os.path.dirname(_SCRIPT_DIR)  # work/
RESULT_DIR = os.path.join(_SCRIPT_DIR, "results")   # self-contained output
os.makedirs(RESULT_DIR, exist_ok=True)

sys.path.insert(0, os.path.join(_PROJ_DIR, "forward_demo"))
from utils import *

# ================================================================
# 1. Coarse layer grid — 9 overburden + half-space = 10 layers
# ================================================================
TOTAL_DEPTH = 0.089  # km (89 m)
N_OVERBURDEN = 9
thk_linear = np.linspace(0.004, 0.016, N_OVERBURDEN)   # 4 m -> 16 m, linear
thk_linear = thk_linear / thk_linear.sum() * TOTAL_DEPTH
LAYER_TOPS = np.zeros(N_OVERBURDEN + 1)
for i in range(N_OVERBURDEN):
    LAYER_TOPS[i+1] = LAYER_TOPS[i] + thk_linear[i]
THK = np.append(thk_linear, 1.0)   # last = half-space (dummy thickness)
N_LAYERS = len(THK)                # 10
Z_MID = np.array([LAYER_TOPS[i] + THK[i] / 2.0 for i in range(N_LAYERS)])

# ================================================================
# 2. Simple true model — 3 layers
# ================================================================
def true_vs_at(z_m):
    return np.where(z_m < 30.0, 0.40, np.where(z_m < 60.0, 0.85, 1.35))


TRUE_VS = true_vs_at(Z_MID * 1000.0)
print(f"True model: {N_LAYERS} layers, 0-{LAYER_TOPS[-1]*1000:.0f}m, "
      f"Vs={TRUE_VS}")

# Forward settings
FW_FMIN, FW_FMAX = 0.50, 30.00
FW_CMIN, FW_CMAX = 0.10, 1.50
N_F, N_C = 90, 90

# ================================================================
# 3. Inversion setup — uniform initial model, wide per-depth bounds
# ================================================================
VS_MIN, VS_MAX = 0.15, 2.00   # absolute hard limits
INIT_VS = 0.80                # simple uniform initial model (flat line)
SMOOTH_W = 0.01               # first-difference smoothness weight

# Control points: 9 depth knots + 1 half-space = 10 params (blind, geometric)
CONTROL_DEPTHS_M = np.array([0, 11, 22, 33, 44, 55, 66, 78, 89])
CONTROL_DEPTHS_KM = CONTROL_DEPTHS_M / 1000.0
N_CONTROLS = len(CONTROL_DEPTHS_M) + 1          # 10
N_CTRL_OVERBURDEN = len(CONTROL_DEPTHS_M)       # 9
Z_MID_OVERBURDEN = Z_MID[:N_OVERBURDEN]         # midpoints of 9 overburden layers

# Wide monotonic per-depth bounds (8-point scheme -> interpolated to the 9
# depth knots; half-space reuses the deepest bound).
_B_OLD = np.array([0.0, 0.005, 0.015, 0.025, 0.035, 0.045, 0.060, 0.089])
_B_LO  = np.array([0.15, 0.15, 0.15, 0.20, 0.30, 0.40, 0.50, 0.60])
_B_HI  = np.array([0.70, 0.75, 0.80, 0.90, 1.20, 1.40, 1.80, 2.00])
BOUNDS_LO = np.append(np.interp(CONTROL_DEPTHS_KM, _B_OLD, _B_LO), _B_LO[-1])
BOUNDS_HI = np.append(np.interp(CONTROL_DEPTHS_KM, _B_OLD, _B_HI), _B_HI[-1])
BOUNDS = [(float(BOUNDS_LO[i]), float(BOUNDS_HI[i])) for i in range(N_CONTROLS)]


def controls_to_vs(controls):
    """Map 10 controls -> Vs over the 10-layer grid (9 interp + half-space)."""
    ctrl_vs = controls[:N_CTRL_OVERBURDEN]
    vs_hs = controls[N_CTRL_OVERBURDEN]
    vs_layers = np.interp(Z_MID_OVERBURDEN, CONTROL_DEPTHS_KM, ctrl_vs)
    return np.append(vs_layers, vs_hs)


def forward_vs(vs):
    vs_c = np.clip(vs, VS_MIN, VS_MAX)
    uid = uuid.uuid4().hex[:15]
    sm = os.path.join("/tmp/si", f"ns_{uid}.mod")
    sw = os.path.join("/tmp/si", f"ns_{uid}.wpz")
    mc = build_mod_content("NS", vs_c, THK)
    with open(sm, 'w') as f:
        f.write(mc)
    try:
        res = run_erzwp(sm, sw, n_phase=N_C, cmin=FW_CMIN, cmax=FW_CMAX,
                        n_freq=N_F, fmin=FW_FMIN, fmax=FW_FMAX,
                        wave_type=1, mode='PH')
        res.check_returncode()
        _, ru, rv, rw, _ = read_wpz(sw)
        return weighted_dispersion(ru, rv, rw)
    finally:
        for f in [sm, sw]:
            if os.path.exists(f):
                os.remove(f)


def _objective(ctrl, W_obs_box, W_obs_box_range, box):
    """Module-level masked-SSIM misfit (picklable for parallel DE)."""
    ctrl = np.asarray(ctrl)
    if np.any(ctrl < VS_MIN) or np.any(ctrl > VS_MAX):
        return 1e6
    vs = controls_to_vs(ctrl)
    W_pred = forward_vs(vs)
    if W_pred.max() == 0:
        return 1e6
    row_mask, col_mask = box
    W_pred_box = W_pred[np.ix_(row_mask, col_mask)]
    if W_pred_box.max() == 0:
        return 1e6
    s = float(ssim(W_obs_box, W_pred_box, data_range=W_obs_box_range))
    smooth = SMOOTH_W * np.sum(np.diff(vs) ** 2) / len(vs)
    return float((1.0 - s) + smooth)


def evaluate(ctrl, W_obs_clean, W_clean_norm, W_clean_fro, box, W_clean_box_range):
    """Report recovery quality of a control vector vs the clean observed data."""
    vs = controls_to_vs(ctrl)
    W_pred = forward_vs(vs)
    row_mask, col_mask = box
    W_obs_box = W_obs_clean[np.ix_(row_mask, col_mask)]
    W_pred_box = W_pred[np.ix_(row_mask, col_mask)]
    s = float(ssim(W_obs_box, W_pred_box, data_range=W_clean_box_range))
    ncc = float(np.sum(W_obs_clean * W_pred) /
                (W_clean_fro * np.linalg.norm(W_pred) + 1e-30))
    l2 = float(np.sum((W_obs_clean - W_pred) ** 2) / W_clean_norm)
    return s, ncc, l2, W_pred, vs


def build_init(popsize, seed=42):
    """pop[0] = simple uniform initial model (INIT_VS); rest spread over bounds."""
    rng = np.random.RandomState(seed)
    pop = np.zeros((popsize, N_CONTROLS))
    pop[0] = np.full(N_CONTROLS, INIT_VS)
    for i in range(1, popsize):
        for j in range(N_CONTROLS):
            lo, hi = BOUNDS[j]
            pop[i, j] = rng.uniform(lo, hi)
    return pop


# ================================================================
# 4. Forward true model -> clean observed data
# ================================================================
print(f"Forward modeling true model ({N_F}x{N_C})...")
mc = build_mod_content("TRUE", TRUE_VS, THK)
uid = uuid.uuid4().hex[:15]
sm = os.path.join("/tmp/si", f"ns_true_{uid}.mod")
sw = os.path.join("/tmp/si", f"ns_true_{uid}.wpz")
os.makedirs("/tmp/si", exist_ok=True)
with open(sm, 'w') as f:
    f.write(mc)
res = run_erzwp(sm, sw, n_phase=N_C, cmin=FW_CMIN, cmax=FW_CMAX,
                n_freq=N_F, fmin=FW_FMIN, fmax=FW_FMAX,
                wave_type=1, mode='PH')
freqs, _ru, _rv, _rw, cvels = read_wpz(sw)
W_obs = weighted_dispersion(_ru, _rv, _rw)
for f in [sm, sw]:
    if os.path.exists(f):
        os.remove(f)

W_obs_std = float(np.std(W_obs))
W_obs_range = float(W_obs.max() - W_obs.min())
print(f"  W_obs max={W_obs.max():.1f}, range={W_obs_range:.1f}, std={W_obs_std:.2f}")

# SSIM mask: {f < FW_FMAX, c > 0.20 km/s} (project convention).
row_mask = freqs < FW_FMAX
col_mask = cvels > 0.20
box = (row_mask, col_mask)
W_obs_box = W_obs[np.ix_(row_mask, col_mask)]
W_obs_box_range = float(W_obs_box.max() - W_obs_box.min())

W_clean_norm = np.sum(W_obs ** 2)
W_clean_fro = float(np.linalg.norm(W_obs))


def optimize_for_noise(W_noisy, seed):
    W_noisy_box = W_noisy[np.ix_(row_mask, col_mask)]
    W_noisy_box_range = float(W_noisy_box.max() - W_noisy_box.min())

    init_pop = build_init(20, seed=seed)

    t0 = time.time()
    res_de = differential_evolution(
        _objective, BOUNDS,
        args=(W_noisy_box, W_noisy_box_range, box),
        popsize=20, maxiter=int(os.getenv("SPECTRUM_MAXITER", "200")), tol=1e-4,
        seed=seed, polish=False, disp=False,
        mutation=(0.5, 1.5), recombination=0.9,
        init=init_pop, workers=int(os.getenv("SPECTRUM_WORKERS", "1")), updating="deferred"
    )
    n_evals = res_de.nfev
    elapsed = time.time() - t0

    best_ctrl = np.clip(res_de.x, VS_MIN, VS_MAX)
    s_clean, ncc_clean, l2_clean, W_pred, best_vs = evaluate(
        best_ctrl, W_obs, W_clean_norm, W_clean_fro, box, W_obs_box_range)

    recovery = np.abs(best_vs - TRUE_VS) / TRUE_VS * 100

    return dict(
        vs=best_vs, ctrl=best_ctrl, W_pred=W_pred,
        ssim=s_clean, ncc=ncc_clean, l2=l2_clean,
        recovery=recovery, n_evals=n_evals, elapsed=elapsed,
    )


# ================================================================
# 5. Degradation test: clean / amplitude noise / Gaussian peak blur
# ================================================================
DEGRADATIONS = [
    ("clean", 0.0),
    ("noise", 1.0),   # multiples of data std
    ("blur", 2.0),    # Gaussian sigma (px)
]


def degrade(obs, kind, param, seed):
    """Return a degraded observed spectrum for a given (kind, param)."""
    if kind == "clean":
        return obs.copy()
    if kind == "noise":
        rng = np.random.RandomState(seed)
        return np.clip(obs + rng.randn(*obs.shape) * param * W_obs_std, 0, None)
    if kind == "blur":
        Wb = gaussian_filter(obs, sigma=param, mode="reflect")
        Wb = Wb * (obs.sum() / Wb.sum())   # energy (sum) normalization
        return np.clip(Wb, 0, None)
    raise ValueError(kind)


def degrade_label(kind, param):
    if kind == "clean":
        return "Noise-free"
    if kind == "noise":
        return f"{int(param)}× std noise"
    if kind == "blur":
        return f"σ = {param:g} px blur"
    return kind


results = []
W_degs = []
deg_labels = []
base_seed = 200

print(f"\n{'='*60}")
print(f"Degradation Sensitivity — 10-D, masked-SSIM misfit, DE-only, uniform init")
print(f"  Levels: {[degrade_label(k, p) for k, p in DEGRADATIONS]}")
print(f"{'='*60}\n")

for i, (kind, param) in enumerate(DEGRADATIONS):
    seed = base_seed + i
    W_deg = degrade(W_obs, kind, param, seed)
    W_degs.append(W_deg)
    label = degrade_label(kind, param)
    deg_labels.append(label)

    print(f"[{i+1}/{len(DEGRADATIONS)}] {label} (seed={seed}) ...",
          end=" ", flush=True)
    res = optimize_for_noise(W_deg, seed)
    res['kind'] = kind
    res['param'] = param
    results.append(res)

    print(f"SSIM={res['ssim']:.4f}  NCC={res['ncc']:.4f}  "
          f"L2={res['l2']:.4f}  err={res['recovery'].mean():.1f}%  "
          f"({res['elapsed']:.0f}s, {res['n_evals']} evals)")

# ================================================================
# 6. Save
# ================================================================
bounds_lo_layers = np.append(
    np.interp(Z_MID_OVERBURDEN, CONTROL_DEPTHS_KM, BOUNDS_LO[:N_CTRL_OVERBURDEN]),
    BOUNDS_LO[N_CTRL_OVERBURDEN])
bounds_hi_layers = np.append(
    np.interp(Z_MID_OVERBURDEN, CONTROL_DEPTHS_KM, BOUNDS_HI[:N_CTRL_OVERBURDEN]),
    BOUNDS_HI[N_CTRL_OVERBURDEN])

save_path = os.path.join(RESULT_DIR, "noise_sensitivity_ssim.npz")
np.savez(save_path,
         W_deg=np.array(W_degs),
         deg_labels=np.array(deg_labels),
         W_obs_std=W_obs_std,
         true_vs=TRUE_VS, thk=THK, layer_tops=LAYER_TOPS,
         W_obs=W_obs, W_obs_range=W_obs_range,
         all_vs=np.array([r['vs'] for r in results]),
         all_ctrl=np.array([r['ctrl'] for r in results]),
         all_W_pred=np.array([r['W_pred'] for r in results]),
         all_ssim=np.array([r['ssim'] for r in results]),
         all_ncc=np.array([r['ncc'] for r in results]),
         all_l2=np.array([r['l2'] for r in results]),
         all_recovery=np.array([r['recovery'] for r in results]),
         all_n_evals=np.array([r['n_evals'] for r in results]),
         all_elapsed=np.array([r['elapsed'] for r in results]),
         fw_fmin=FW_FMIN, fw_fmax=FW_FMAX,
         fw_cmin=FW_CMIN, fw_cmax=FW_CMAX,
         ctrl_depths=CONTROL_DEPTHS_KM,
         init_vs=np.full(N_LAYERS, INIT_VS),
         bounds_lo=bounds_lo_layers,
         bounds_hi=bounds_hi_layers,
         )
print(f"\nSaved to {save_path}")
print("Done.")
