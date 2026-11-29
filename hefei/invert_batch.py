"""
Batch dispersion inversion -- v5 Lei-prior (control-point parameterization).

Misfit: SSIM over the fit box {FIT_FMIN < f < FIT_FMAX, c > FW_CMIN}.
Model:  FH2022 21 layers (20 overburden 0-89 m + halfspace).
Params: 18 control points (17 depth nodes + halfspace Vs) interpolated onto the
        21 layers via controls_to_vs -- fewer params than layers + smoothing.
Init:   member 0 = Lei ensemble mean (mapped onto the 18 controls), the rest
        uniform inside the search box.
Search box: Lei mean +/- LEIBOX_HALF per control point (ONE global box for all
        stations). Prior term disabled. Primary metric: ssim_box.
"""
import os, sys, time, uuid, glob, shutil, argparse
import numpy as np
from scipy.optimize import differential_evolution
from scipy.interpolate import RegularGridInterpolator
from scipy.ndimage import gaussian_filter
from skimage.metrics import structural_similarity as ssim

import tempfile
import multiprocessing
multiprocessing.set_start_method("fork", force=True)

import config as C
sys.path.insert(0, C.CORE_DIR)
from utils import build_mod_content, run_erzwp, read_wpz, weighted_dispersion

POST_DIR = "/tmp/si/posterior"   # reassigned per-station in run_station

# ================================================================
# Model: FH2022 21 layers (20 overburden 0-89 m + halfspace)
# ================================================================
THK_M = np.concatenate([C.FH_THK_M, [C.HALFSPACE_THK_M]])   # 21 layers (m)
THK = THK_M / 1000.0
N_LAYERS = len(THK)                                          # 21
cum_full = np.cumsum(THK)

over_top_m = np.insert(np.cumsum(C.FH_THK_M)[:-1], 0, 0.0)
over_bot_m = np.cumsum(C.FH_THK_M)
Z_MID_M = (over_top_m + over_bot_m) / 2.0                    # 20 overburden mid-depths
Z_MID_KM = Z_MID_M / 1000.0

# ================================================================
# Control points: 17 depth nodes (0-89 m) + halfspace Vs = 18 params
# ================================================================
CTRL_DEPTH_M = np.linspace(0.0, float(C.FH_THK_M.sum()), C.N_CTRL_DEPTH)  # 17 nodes
CTRL_DEPTH_KM = CTRL_DEPTH_M / 1000.0
N_CONTROLS = C.N_CONTROLS                                          # 18


def controls_to_vs(ctrl):
    """Map 18 controls -> 21-layer Vs (17 depth-node interp + halfspace)."""
    ctrl = np.asarray(ctrl)
    vs_over = np.interp(Z_MID_KM, CTRL_DEPTH_KM, ctrl[:C.N_CTRL_DEPTH])
    return np.append(vs_over, ctrl[C.N_CTRL_DEPTH])


# Lei mean 21 layers -> 18 control points (the initial model)
LEI_MEAN_21 = C.LEI_MEAN_21
lei_ctrl = np.interp(CTRL_DEPTH_KM, Z_MID_KM, LEI_MEAN_21[:20])
INIT_CTRL = np.append(lei_ctrl, LEI_MEAN_21[20])                 # 18 controls

# Search box: Lei mean +/- LEIBOX_HALF per control point
LO = np.clip(INIT_CTRL - C.LEIBOX_HALF, C.VS_MIN, C.VS_MAX)
HI = np.clip(INIT_CTRL + C.LEIBOX_HALF, C.VS_MIN, C.VS_MAX)
VS_FLOOR = float(LO.min())
bounds = list(zip(LO, HI))

print(f"Model: {N_LAYERS} FH layers (0-{cum_full[-1]*1000:.0f}m), "
      f"{N_CONTROLS} control points")
print(f"Search box: Lei mean +/- {C.LEIBOX_HALF}; "
      f"lo[:5]={np.round(LO[:5],3)} hi[:5]={np.round(HI[:5],3)}")
print(f"Init: member0 = Lei mean, {C.INIT_POPSIZE} individuals")

# ================================================================
# Grids, fit-box sub-region, per-station observed
# ================================================================
freqs_ds = np.linspace(C.FW_FMIN, C.FW_FMAX, C.N_F)
cvels_ds = np.linspace(C.FW_CMIN, C.FW_CMAX, C.N_C)
Fg, Cg = np.meshgrid(freqs_ds, cvels_ds, indexing="ij")   # (N_F, N_C)

W_obs = W_obs_sub = None
f_lo = f_cut = 0
W_OBS_NORM = W_OBS_FRO = 1.0
de_step_count = [0]
de_obj_hist = []


def forward_erzwp(vs):
    vs_full = np.clip(vs, 0.08, 1.50)
    uid = uuid.uuid4().hex[:15]
    os.makedirs("/tmp/si", exist_ok=True)
    sm = f"/tmp/si/b5_{uid}.mod"; sw = f"/tmp/si/b5_{uid}.wpz"
    with open(sm, "w") as f:
        f.write(build_mod_content("B5", vs_full, THK))
    try:
        res = run_erzwp(sm, sw, n_phase=C.N_C, cmin=C.FW_CMIN, cmax=C.FW_CMAX,
                        n_freq=C.N_F, fmin=C.FW_FMIN, fmax=C.FW_FMAX, wave_type=0, mode="PH")
        res.check_returncode()
        _, ru, rv, rw, _ = read_wpz(sw)
        return weighted_dispersion(ru, rv, rw, wW=0.0)
    finally:
        for ff in (sm, sw):
            if os.path.exists(ff):
                os.remove(ff)


def preprocess_W(W):
    if W.max() == 0:
        return W
    W = gaussian_filter(np.clip(W, 0, None), sigma=C.SIGMA)
    W = np.clip(W, 0, None) ** C.POWER
    m = W.max()
    return W / m if m > 1e-10 else W


def objective(x):
    x = np.asarray(x)
    if np.any(x < VS_FLOOR) or np.any(x > C.VS_MAX):
        return 1e6
    ctrl = np.clip(x, VS_FLOOR, C.VS_MAX)
    W_pred_p = preprocess_W(forward_erzwp(controls_to_vs(ctrl)))
    if W_pred_p.max() == 0:
        return 1e6
    s_box = float(ssim(W_obs_sub, W_pred_p[f_lo:f_cut, :], data_range=1.0))
    misfit = 1.0 - s_box
    tv = np.sum(np.abs(np.diff(ctrl)))
    val = float(misfit + C.TV_WEIGHT * tv)
    with open(os.path.join(POST_DIR, f"p_{os.getpid()}.csv"), "a") as pf:
        pf.write(",".join([f"{val:.6f}"] + [f"{xi:.5f}" for xi in ctrl]) + "\n")
    return val


def eval_full(x):
    ctrl = np.clip(x, VS_FLOOR, C.VS_MAX)
    vs = controls_to_vs(ctrl)
    W_pred_p = preprocess_W(forward_erzwp(vs))
    l2 = float(np.sum((W_obs - W_pred_p) ** 2) / W_OBS_NORM)
    ncc = float(np.sum(W_obs * W_pred_p) / (W_OBS_FRO * np.linalg.norm(W_pred_p) + 1e-30))
    s = float(ssim(W_obs, W_pred_p, data_range=1.0))
    ssim_box = float(ssim(W_obs_sub, W_pred_p[f_lo:f_cut, :], data_range=1.0))
    c_cut = int(np.searchsorted(cvels_ds, C.MISFIT_CMIN))
    f_cut_leg = int(np.searchsorted(freqs_ds, C.MISFIT_FMAX))
    wo, wp = W_obs[:f_cut_leg, c_cut:], W_pred_p[:f_cut_leg, c_cut:]
    ss = float(ssim(wo, wp, data_range=1.0))
    nccs = float(np.sum(wo * wp) / (np.linalg.norm(wo) * np.linalg.norm(wp) + 1e-30))
    return l2, ncc, s, ssim_box, ss, nccs, vs, W_pred_p


def load_observed(npz_path):
    global W_obs, W_obs_sub, f_lo, f_cut, W_OBS_NORM, W_OBS_FRO
    d = np.load(npz_path)
    f_raw = d["f"]; c_raw = d["c"] / 1000.0; amp = d["amp"]   # c m/s -> km/s
    interp = RegularGridInterpolator((f_raw, c_raw), amp, bounds_error=False, fill_value=0.0)
    Wr = np.clip(interp(np.stack([Fg, Cg], axis=-1)), 0, None)
    W = gaussian_filter(Wr, sigma=C.SIGMA)
    W = np.clip(W, 0, None) ** C.POWER
    if not np.isfinite(W).all() or W.max() <= 0:
        raise ValueError(f"No finite, nonzero dispersion image in {npz_path}")
    W_obs = W / W.max()
    f_lo = int(np.searchsorted(freqs_ds, C.FIT_FMIN))
    f_cut = int(np.searchsorted(freqs_ds, C.FIT_FMAX))
    W_obs_sub = W_obs[f_lo:f_cut, :]
    W_OBS_NORM = float(np.sum(W_obs ** 2))
    W_OBS_FRO = float(np.linalg.norm(W_obs))
    return str(d["station"])


def build_init(seed):
    rng = np.random.RandomState(seed)
    pop = np.zeros((C.INIT_POPSIZE, N_CONTROLS))
    pop[0] = INIT_CTRL
    for i in range(1, C.INIT_POPSIZE):
        pop[i] = rng.uniform(LO, HI)
    return pop


def run_station(npz_path):
    global de_step_count, de_obj_hist, POST_DIR
    station = load_observed(npz_path)
    scratch = tempfile.TemporaryDirectory(prefix="posterior-")
    POST_DIR = scratch.name
    de_step_count = [0]; de_obj_hist = []

    def cb(xk, convergence):
        de_step_count[0] += 1
        de_obj_hist.append((de_step_count[0], float(objective(xk))))

    print(f"\n=== Station {station} ===  obs {W_obs.shape}, box sub {W_obs_sub.shape}")
    t0 = time.time()
    res = differential_evolution(
        objective, bounds, maxiter=C.MAXITER, tol=C.DE_TOL,
        seed=C.DE_SEED, polish=False, disp=False, workers=C.DE_WORKERS, updating="deferred",
        mutation=C.DE_MUTATION, recombination=C.DE_RECOMB,
        init=build_init(C.DE_SEED), callback=cb)
    best_ctrl = np.clip(res.x, VS_FLOOR, C.VS_MAX)
    l2, ncc, s, ssim_box, ss, nccs, VS_INV, W_pred = eval_full(best_ctrl)

    post_files = sorted(glob.glob(os.path.join(POST_DIR, "p_*.csv")))
    rows = [np.loadtxt(p, delimiter=",", ndmin=2) for p in post_files if os.path.getsize(p) > 0]
    post = np.vstack(rows) if rows else np.zeros((0, N_CONTROLS + 1))

    print(f"  {res.nfev} evals, {time.time()-t0:.0f}s | SSIM_box={ssim_box:.3f}"
          f" | SSIM={s:.3f} NCC={ncc:.3f} | posterior {post.shape[0]}")

    out = os.path.join(C.RESULT_DIR, f"{station}.npz")
    np.savez(out, station=station, true_vs=LEI_MEAN_21, inverted_vs=VS_INV,
             inverted_ctrl=best_ctrl, thicknesses=THK, cum_depth=cum_full,
             n_layers=N_LAYERS, n_controls=N_CONTROLS, n_ctrl_depth=C.N_CTRL_DEPTH,
             ctrl_depths=CTRL_DEPTH_M, z_mid=Z_MID_M,
             bounds_lo=LO, bounds_hi=HI,
             bounds_lo_21=controls_to_vs(LO), bounds_hi_21=controls_to_vs(HI),
             l2=l2, ncc=ncc, ssim=s, ssim_box=ssim_box, ssim_sub=ss, ncc_sub=nccs,
             W_obs=W_obs, W_pred=W_pred, fw_fmin=C.FW_FMIN, fw_fmax=C.FW_FMAX,
             fw_cmin=C.FW_CMIN, fw_cmax=C.FW_CMAX, fit_fmin=C.FIT_FMIN, fit_fmax=C.FIT_FMAX,
             vs_floor=VS_FLOOR, misfit_fmax=C.MISFIT_FMAX, misfit_cmin=C.MISFIT_CMIN,
             de_obj_hist=np.array(de_obj_hist), post_ensemble=post)
    scratch.cleanup()
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--shard", type=int, default=0, help="this shard index (0..nshards-1)")
    ap.add_argument("--nshards", type=int, default=1, help="total number of parallel shards")
    a = ap.parse_args()

    stations = sorted(glob.glob(os.path.join(C.EXTRACT_DIR, "*.npz")))
    mine = stations[a.shard::a.nshards]
    print(f"[shard {a.shard}/{a.nshards}] {len(mine)}/{len(stations)} stations, "
          f"DE workers={C.DE_WORKERS}")
    for s in mine:
        run_station(s)
    print(f"[shard {a.shard}/{a.nshards}] done.")


if __name__ == "__main__":
    main()
