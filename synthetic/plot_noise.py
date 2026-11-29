"""
plot_noise_sensitivity.py (SSIM-misfit variant, 3x3 Matrix Layout)

Layout (3 rows x 3 columns):
  - Rows: 3 representative noise levels (e.g., Noise-free, Mid-noise, Max-noise).
  - Col 0: Vs Profile (Search bounds, Initial, True, Inverted)
  - Col 1: Observed Spectrum (with added noise)
  - Col 2: Predicted Spectrum (from the inverted model)

- Extremely compact GridSpec (shared X/Y axes where applicable).
- rasterized=True on spectra to keep PDF < 1MB.
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.ticker import MultipleLocator
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
RESULT_DIR = os.path.join(_SCRIPT_DIR, "results")
FIG_DIR = os.path.join(_SCRIPT_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

# ---------------------------------------------------------------------------
# Load Data
# ---------------------------------------------------------------------------
d = np.load(os.path.join(RESULT_DIR, "noise_sensitivity_ssim.npz"))
true_vs = d["true_vs"]
W_obs = d["W_obs"]
all_W_pred = d["all_W_pred"]
all_vs = d["all_vs"]  # shape (N, num_layers)
all_ssim = d["all_ssim"]
W_deg = d["W_deg"]    # degraded observed spectra (N, nf, nc)
deg_labels = [str(s) for s in d["deg_labels"]]
fw_fmin, fw_fmax = float(d["fw_fmin"]), float(d["fw_fmax"])
fw_cmin, fw_cmax = float(d["fw_cmin"]), float(d["fw_cmax"])

vmax = float(np.percentile(W_obs, 95))
extent = [fw_fmin, fw_fmax, fw_cmin, fw_cmax]
N = len(deg_labels)

warm_vs = d["init_vs"]
lo_vs = d["bounds_lo"]
hi_vs = d["bounds_hi"]

# Select 3 representative noise levels for the 3 rows (e.g., Min, Mid, Max)
if N >= 3:
    rep_idx = [0, N // 2, N - 1]
else:
    rep_idx = list(range(N))

# ---------------------------------------------------------------------------
# Style Definitions
# ---------------------------------------------------------------------------
plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Times New Roman", "STIXGeneral", "DejaVu Serif"],
    "font.size": 13,
    "axes.labelsize": 14,
    "axes.titlesize": 14,
    "xtick.labelsize": 12,
    "ytick.labelsize": 12,
    "legend.fontsize": 11,
    "mathtext.fontset": "stix",
    "figure.dpi": 300,
    "axes.linewidth": 1.0,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

def _step(v, z):
    """Staircase coords for len(v) layers with top-depth boundaries z (m).

    The last layer (half-space) is drawn flat at its top depth, so its value
    appears at the profile base.
    """
    xs, ys = [], []
    for i in range(len(v)):
        z_top = z[i]
        z_bot = z[i + 1] if (i + 1) < len(v) else z_top
        xs.extend([v[i], v[i]])
        ys.extend([z_top, z_bot])
    return xs, ys

# ---------------------------------------------------------------------------
# Figure Layout
# ---------------------------------------------------------------------------
fig = plt.figure(figsize=(12.0, 9.5))

# 3 Rows x 3 Columns Grid
gs = GridSpec(3, 3, figure=fig, width_ratios=[0.75, 1.0, 1.0],
              hspace=0.12, wspace=0.12,
              left=0.07, right=0.90, top=0.94, bottom=0.08)

def add_panel_tag(ax, tag):
    # No bold text, semi-transparent white box for clean look
    ax.text(0.04, 0.96, tag, transform=ax.transAxes, fontsize=14,
            va="top", ha="left", bbox=dict(facecolor="white", alpha=0.85, edgecolor="none", pad=3.0), zorder=20)

tags = ["(a)", "(b)", "(c)", "(d)", "(e)", "(f)", "(g)", "(h)", "(i)"]
depth_m = d["layer_tops"] * 1000.0  # layer-top boundaries (m), incl. half-space top
zmax = float(depth_m[-1])

im = None # For colorbar

for r_i, idx in enumerate(rep_idx):
    is_last_row = (r_i == len(rep_idx) - 1)

    # ==========================================
    # Col 0: Vs Profile
    # ==========================================
    ax_v = fig.add_subplot(gs[r_i, 0])

    # 1. Search Bounds
    lo_stair, depth_stair = _step(lo_vs, depth_m)
    hi_stair, _ = _step(hi_vs, depth_m)
    ax_v.fill_betweenx(depth_stair, lo_stair, hi_stair, color='#f0f0f0', zorder=0)

    # 2. Initial Model
    warm_x, warm_y = _step(warm_vs, depth_m)
    ax_v.plot(warm_x, warm_y, ':', color='#888888', linewidth=1.5, zorder=3)

    # 3. True Model
    xt, yt = _step(true_vs, depth_m)
    ax_v.plot(xt, yt, color='k', linewidth=2.0, zorder=4)

    # 4. Inverted Model for this specific noise level
    xi, yi = _step(all_vs[idx], depth_m)
    ax_v.plot(xi, yi, color='#d62728', linewidth=1.8, ls='--', zorder=5)

    ax_v.set_ylim([zmax, 0])
    ax_v.set_xlim([0.0, 2.1])
    ax_v.xaxis.set_major_locator(MultipleLocator(0.5))
    ax_v.xaxis.set_minor_locator(MultipleLocator(0.1))
    ax_v.yaxis.set_major_locator(MultipleLocator(20))
    ax_v.yaxis.set_minor_locator(MultipleLocator(5))
    ax_v.tick_params(which='both', direction='in', top=True, right=True)

    if is_last_row:
        ax_v.set_xlabel('Shear Velocity (km s$^{-1}$)')
    else:
        ax_v.set_xticklabels([])
    ax_v.set_ylabel('Depth (m)')

    add_panel_tag(ax_v, tags[r_i * 3 + 0])

    noise_label = deg_labels[idx]
    ax_v.text(0.96, 0.04, noise_label, transform=ax_v.transAxes, fontsize=12,
              va='bottom', ha='right', bbox=dict(facecolor='white', alpha=0.85, edgecolor='#ccc', pad=0.3), zorder=20)

    if r_i == 0:
        ax_v.set_title("Inverted $V_S$ Profiles", fontsize=15, pad=10)
        handles_v = [
            Patch(facecolor='#f0f0f0', label='Search bounds'),
            Line2D([0], [0], color='#888888', lw=1.5, ls=':', label='Initial model'),
            Line2D([0], [0], color='k', lw=2.0, label='True model'),
            Line2D([0], [0], color='#d62728', lw=1.8, ls='--', label='Inverted model')
        ]
        ax_v.legend(handles=handles_v, loc='lower left', fontsize=11, framealpha=0.9, edgecolor='#ccc')

    # ==========================================
    # Col 1: Observed Spectra (Noise-added)
    # ==========================================
    ax_obs = fig.add_subplot(gs[r_i, 1])
    im = ax_obs.imshow(W_deg[idx].T, aspect='auto', extent=extent, origin='lower',
                       cmap='Greys', vmin=0, vmax=vmax, interpolation='bilinear', rasterized=True)
    ax_obs.set_xlim(0, 30)
    ax_obs.set_ylim(0.1, 1.5)
    ax_obs.xaxis.set_major_locator(MultipleLocator(10))
    ax_obs.xaxis.set_minor_locator(MultipleLocator(2))
    ax_obs.yaxis.set_major_locator(MultipleLocator(0.4))
    ax_obs.yaxis.set_minor_locator(MultipleLocator(0.1))
    ax_obs.tick_params(which='both', direction='in', top=True, right=True)

    if is_last_row:
        ax_obs.set_xlabel('Frequency (Hz)')
    else:
        ax_obs.set_xticklabels([])
    ax_obs.set_ylabel('Phase Velocity (km s$^{-1}$)')

    add_panel_tag(ax_obs, tags[r_i * 3 + 1])

    if r_i == 0:
        ax_obs.set_title("Observed Spectra", fontsize=15, pad=10)

    # ==========================================
    # Col 2: Predicted Spectra
    # ==========================================
    ax_pred = fig.add_subplot(gs[r_i, 2])
    ax_pred.imshow(all_W_pred[idx].T, aspect='auto', extent=extent, origin='lower',
                   cmap='Greys', vmin=0, vmax=vmax, interpolation='bilinear', rasterized=True)
    ax_pred.set_xlim(0, 30)
    ax_pred.set_ylim(0.1, 1.5)
    ax_pred.xaxis.set_major_locator(MultipleLocator(10))
    ax_pred.xaxis.set_minor_locator(MultipleLocator(2))
    ax_pred.yaxis.set_major_locator(MultipleLocator(0.4))
    ax_pred.yaxis.set_minor_locator(MultipleLocator(0.1))
    ax_pred.tick_params(which='both', direction='in', top=True, right=True)

    if is_last_row:
        ax_pred.set_xlabel('Frequency (Hz)')
    else:
        ax_pred.set_xticklabels([])
    ax_pred.set_yticklabels([]) # Never show Y labels for col 2 to save space

    add_panel_tag(ax_pred, tags[r_i * 3 + 2])

    ax_pred.text(0.96, 0.96, f'SSIM = {all_ssim[idx]:.4f}', transform=ax_pred.transAxes,
                 fontsize=12, va='top', ha='right',
                 bbox=dict(facecolor='white', alpha=0.85, edgecolor='#ccc', pad=0.3), zorder=20)

    if r_i == 0:
        ax_pred.set_title("Predicted Spectra", fontsize=15, pad=10)

# Right-side vertical colorbar spanning all rows
if im is not None:
    cax = fig.add_axes([0.915, 0.08, 0.012, 0.86])
    cb = fig.colorbar(im, cax=cax, orientation="vertical")
    cb.set_label("Normalized Amplitude", fontsize=14, labelpad=10)
    cb.ax.tick_params(labelsize=12)

out = os.path.join(FIG_DIR, "noise_sensitivity_ssim_final")
for ext in ("pdf", "png"):
    path = out + "." + ext
    fig.savefig(path, dpi=300, bbox_inches="tight", facecolor="white")
    print(f"Saved: {path}")
plt.close(fig)
