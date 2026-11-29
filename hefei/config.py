"""
================================================================================
 CENTRAL CONFIG for batch dispersion-image inversion -- v5 Lei-prior
 (control-point parameterization).

 Misfit: SSIM over the fit box {FIT_FMIN < f < FIT_FMAX, c > FW_CMIN}.
 Model:  FH2022 21 layers (20 overburden 0-89 m + halfspace).
 Params: 18 control points (17 depth nodes + halfspace Vs) interpolated onto the
         21 layers via controls_to_vs -- fewer params than layers + smoothing.
 Init:   member 0 = Lei ensemble mean (mapped onto the 18 controls), the rest
         uniform inside the search box.
 Search box: Lei mean +/- LEIBOX_HALF per control point (ONE global box for all
         stations). Prior term disabled. Primary metric: ssim_box.

 Self-contained: every path is resolved relative to this file.
 Edit ONLY this file when tuning the run.
================================================================================
"""
import os
import numpy as np

# ----------------------------------------------------------------------------
# Paths (all relative to this package -- do not hard-code absolute paths)
# ----------------------------------------------------------------------------
ROOT        = os.path.dirname(os.path.abspath(__file__))       # .../inversion
DATA_DIR    = os.path.join(ROOT, "data_images")                # input dispersion images
EXTRACT_DIR = os.path.join(ROOT, "extracted")                  # extracted (f,c,amp) npz
RESULT_DIR  = os.path.join(ROOT, "results")                    # inversion result npz
FIG_DIR     = os.path.join(ROOT, "figures")                    # (unused on server)

# Shared resources inside the package
CORE_DIR    = os.path.join(ROOT, "..", "forward_demo")                 # utils.py  -> erzwp/bin/erzwp
IMAGE_GLOB  = "*.png"          # which files in DATA_DIR to process

# ----------------------------------------------------------------------------
# 1. IMAGE -> DISPERSION extraction calibration
#    (plot box pixel coords + axis value ranges; all images share these)
# ----------------------------------------------------------------------------
# Plot-box pixel coordinates (left/right cols, top/bottom rows of the axes frame)
IMG_X_LEFT   = 219
IMG_X_RIGHT  = 1516
IMG_Y_TOP    = 92
IMG_Y_BOTTOM = 1016

# Axis value ranges at the box edges
FREQ_MIN = 0.0      # Hz  at x = IMG_X_LEFT
FREQ_MAX = 40.0     # Hz  at x = IMG_X_RIGHT
VEL_MIN  = 150.0    # m/s at y = IMG_Y_BOTTOM
VEL_MAX  = 800.0    # m/s at y = IMG_Y_TOP
FREQ_LOG = False    # linear frequency axis
VEL_LOG  = False    # linear velocity axis

# Colormap of the energy image (amplitude is colorbar 0..1)
COLORMAP   = "jet"
CBAR_MIN   = 0.0
CBAR_MAX   = 1.0
GRAY_SAT_THRESH = 25   # pixels with (max-min channel) below this = grid/text -> amp 0

# Extracted output grid (mimics the original h5: f[Nf], c[Nc] m/s, amp[Nf,Nc])
EXTRACT_NF = 600
EXTRACT_NC = 300

# ----------------------------------------------------------------------------
# 2. INVERSION  (v5 Lei-prior: SSIM over box, control-point parameterization)
# ----------------------------------------------------------------------------
# Forward / observed grid
FW_FMIN, FW_FMAX = 0.20, 40.00     # Hz
FW_CMIN, FW_CMAX = 0.20, 0.80      # km/s
N_F, N_C = 100, 100

# Preprocessing
SIGMA = 2.0
POWER = 1.0          # power transform disabled

# ---- v5 SSIM misfit: SSIM over the fit box {FIT_FMIN < f < FIT_FMAX, c > FW_CMIN} ----
FIT_FMIN = 2.0         # Hz  low-f cutoff: below ~2 Hz the fundamental-mode ridge
                       #     exceeds the c-axis top (0.8 km/s) and is truncated, so
                       #     that band is excluded from the misfit.
FIT_FMAX = 20.0        # Hz  (FW_CMIN=0.20 so the box is {2<f<20, c>0.20})

# ---- Search box: symmetric +/- LEIBOX_HALF around LEI_MEAN_21 (per control point) ----
LEIBOX_HALF = 0.25     # km/s  LO = LEI_MEAN_21 - this, HI = LEI_MEAN_21 + this

# Lei ensemble (108 channels) mean model on the FH2022 21 layers (20 overburden
# 0-89 m + halfspace).  km/s.  (= FH_VS_AVG + FH_HS, the Lei mean ~= FH average.)
LEI_MEAN_21 = np.array([0.15837, 0.18212, 0.21940, 0.24751, 0.27403, 0.29289,
                        0.31037, 0.34425, 0.40066, 0.47293, 0.56007, 0.63971,
                        0.69761, 0.75244, 0.80678, 0.86153, 0.92615, 0.99271,
                        1.07112, 1.20474, 1.29091])

# Control-point parameterization: 17 depth nodes (0-89 m) + 1 halfspace Vs =
# 18 parameters, interpolated onto the 21 FH layers.  Fewer parameters than
# layers + smoothing of adjacent layers.
N_CTRL_DEPTH = 17              # depth nodes over the 0-89 m overburden
N_CONTROLS   = N_CTRL_DEPTH + 1  # = 18 (the extra one is the halfspace Vs)
HALFSPACE_THK_M = 100.0        # placeholder thickness (m) of the halfspace layer

# Legacy sub-region (UNUSED in v5; kept for back-compat eval_full / npz)
MISFIT_FMAX = 25.0     # Hz
MISFIT_CMIN = 0.25     # km/s
PHASE_SWITCH = 10**9   # unused (no two-phase switching)

# Vs bounds & regularization
VS_MIN, VS_MAX = 0.08, 1.50
PRIOR_STD    = 0.15
PRIOR_WEIGHT = 0.0     # prior term DISABLED
TV_WEIGHT    = 0.30    # layer-to-layer Vs change penalty (only regulariser)

# Differential Evolution
# We supply an EXPLICIT initial population (init=...) of INIT_POPSIZE individuals,
# which overrides scipy's `popsize` multiplier entirely.  INIT_POPSIZE is the
# REAL number of individuals: member 0 = Lei mean, rest uniform in [lo, hi].
INIT_POPSIZE  = 20
MAXITER      = int(os.getenv("SPECTRUM_MAXITER", "180"))
DE_TOL       = 1e-5
DE_SEED      = 7
DE_MUTATION  = (0.5, 1.5)
DE_RECOMB    = 0.9

# Parallelism (server). Each station's DE uses DE_WORKERS cores; N_SHARDS
# independent station-processes run concurrently. Keep DE_WORKERS*N_SHARDS
# below the core count (nproc).
DE_WORKERS   = int(os.getenv("SPECTRUM_WORKERS", "1"))
N_SHARDS     = 25

# Posterior envelope (near-optimal acceptance margin on the objective)
POST_MARGIN  = 0.03

# ----------------------------------------------------------------------------
# 3. FH2022 average prior model (20 layers 0-89 m + half-space)
# ----------------------------------------------------------------------------
FH_VS_AVG = np.array([0.1584, 0.1821, 0.2194, 0.2475, 0.2740, 0.2929, 0.3104, 0.3443,
                      0.4007, 0.4729, 0.5601, 0.6397, 0.6976, 0.7524, 0.8068, 0.8615,
                      0.9262, 0.9927, 1.0711, 1.2047])
FH_HS     = 1.2909
FH_THK_M  = np.array([1, 1, 2, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5])

for _d in (EXTRACT_DIR, RESULT_DIR, FIG_DIR):
    os.makedirs(_d, exist_ok=True)
