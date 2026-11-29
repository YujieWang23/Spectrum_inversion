"""Forward-model figure (article Fig. 1).

Computes the three-component frequency-slowness dispersion spectra of a simple
layered model with the ERZWP reflectivity solver, overlays the theoretical
Rayleigh and Love dispersion curves, and saves the figure.

This is a portable port of ``figure1/forward_validation/plot_forward_simple.py``:
the compiled CPS ``surfdisp96`` shared library used there is replaced by the
pure-Python ``disba`` package so the script runs on any platform.

Model (3 finite layers + half-space, 100 m overburden):
    L1  0 -  20 m   Vs = 0.30 km/s
    L2 20 -  60 m   Vs = 0.60 km/s
    L3 60 - 100 m   Vs = 1.00 km/s
    L4 >= 100 m     Vs = 1.20 km/s  (half-space)

Usage:
    python forward_model.py
"""
import os
import uuid

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.ticker import MultipleLocator

from utils import (vp_from_vs, rho_from_vp, build_mod_content, run_erzwp,
                   read_wpz, weighted_dispersion)
from dispersion import dispersion_curves

ROOT = os.path.dirname(os.path.abspath(__file__))
FIG_DIR = os.path.join(ROOT, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

# =====================================================================
# Global style: Times New Roman, larger fonts, full box frame
# =====================================================================
plt.rcParams.update({
    'font.family': 'serif',
    'font.serif': ['Times New Roman', 'Times', 'DejaVu Serif'],
    'font.size': 14,
    'axes.titlesize': 15,
    'axes.labelsize': 14,
    'xtick.labelsize': 12,
    'ytick.labelsize': 12,
    'legend.fontsize': 11,
    'mathtext.fontset': 'stix',
    'axes.linewidth': 1.0,
    'axes.edgecolor': 'black',
    'axes.spines.top': True,
    'axes.spines.right': True,
    'axes.spines.bottom': True,
    'axes.spines.left': True,
    'xtick.direction': 'out',
    'ytick.direction': 'out',
    'xtick.major.width': 1.0,
    'ytick.major.width': 1.0,
    'xtick.minor.width': 0.8,
    'ytick.minor.width': 0.8,
    'xtick.major.size': 5.0,
    'ytick.major.size': 5.0,
    'xtick.minor.size': 3.0,
    'ytick.minor.size': 3.0,
    'pdf.fonttype': 42,
    'ps.fonttype': 42,
})

# ---- Simple 4-layer model (3 finite + half-space, 100 m) ----
vs = np.array([0.30, 0.60, 1.00, 1.20])          # km/s
thk = np.array([0.020, 0.040, 0.040, 1.000])     # km, last = half-space placeholder
vp = vp_from_vs(vs)
rho = rho_from_vp(vp)
n_layers = len(vs)

cum_thk = np.cumsum(np.concatenate([[0], thk])) * 1000   # m

print(f"Simple model: {n_layers} layers, 0-{cum_thk[3]:.1f}m overburden, half-space below")
for i in range(n_layers):
    tag = "half-space" if i == n_layers - 1 else "layer"
    print(f"  L{i+1}: z={cum_thk[i]:.1f}-{cum_thk[i+1]:.1f} m "
          f"Vs={vs[i]:.3f} Vp={vp[i]:.3f} rho={rho[i]:.3f}  ({tag})")

# ---- Forward settings ----
FW_FMIN, FW_FMAX = 0.50, 30.00
FW_CMIN, FW_CMAX = 0.10, 1.50
N_F, N_C = 450, 450
extent = [FW_FMIN, FW_FMAX, FW_CMIN, FW_CMAX]

# ---- Run ERZWP ----
print("\nRunning ERZWP...")
uid = str(uuid.uuid4())[:6]
sm = os.path.join("/tmp/si", f"simple_{uid}.mod")
sw = os.path.join("/tmp/si", f"simple_{uid}.wpz")
os.makedirs("/tmp/si", exist_ok=True)
with open(sm, 'w') as f:
    f.write(build_mod_content("SIMPLE", vs, thk))
res = run_erzwp(sm, sw,
                n_phase=N_C, cmin=FW_CMIN, cmax=FW_CMAX,
                n_freq=N_F, fmin=FW_FMIN, fmax=FW_FMAX,
                wave_type=1, mode='PH')
freqs, ru, rv, rw, cvels = read_wpz(sw)
for f in [sm, sw]:
    if os.path.exists(f):
        os.remove(f)

print(f"RU max={ru.max():.2e}, RV max={rv.max():.2e}, RW max={rw.max():.2e}")

# ---- Theoretical dispersion curves (disba, replaces CPS surfdisp96) ----
periods_curve = np.logspace(np.log10(0.025), np.log10(5.0), 500)

print("\nComputing Rayleigh dispersion curves...")
curves_rayleigh = dispersion_curves(thk, vp, vs, rho, periods_curve,
                                    modes=(0, 1, 2, 3), wave="rayleigh")
print("Computing Love dispersion curves...")
curves_love = dispersion_curves(thk, vp, vs, rho, periods_curve,
                                modes=(0, 1, 2, 3), wave="love")

print(f"Rayleigh modes found: {sorted(curves_rayleigh.keys())}")
print(f"Love modes found: {sorted(curves_love.keys())}")

# ---- Weighted dispersion ----
WU, WV, WW = 0.1, 1.0, 0.2
W_weighted = weighted_dispersion(ru, rv, rw, wU=WU, wV=WV, wW=WW)

# ---- Per-panel 98th percentile vmax ----
vmax_u = np.percentile(ru, 98)
vmax_v = np.percentile(rv, 98)
vmax_w = np.percentile(rw, 98)
vmax_wt = np.percentile(W_weighted, 98)
print(f"\nvmax(98p): RU={vmax_u:.1f}, RV={vmax_v:.1f}, RW={vmax_w:.1f}, W={vmax_wt:.1f}")

# ---- Curve masking (only show curve segments with spectral energy) ----
def interp2d(array, freqs, cvels, f_pts, c_pts):
    nf, nc = len(freqs), len(cvels)
    fi = np.interp(f_pts, freqs, np.arange(nf))
    ci = np.interp(c_pts, cvels, np.arange(nc))
    f0 = np.clip(np.floor(fi).astype(int), 0, nf - 2)
    c0 = np.clip(np.floor(ci).astype(int), 0, nc - 2)
    df = fi - f0
    dc = ci - c0
    return (array[f0, c0] * (1 - df) * (1 - dc)
            + array[f0, c0 + 1] * (1 - df) * dc
            + array[f0 + 1, c0] * df * (1 - dc)
            + array[f0 + 1, c0 + 1] * df * dc)


def mask_curve(f_curve, c_curve, array, freqs, cvels, frac=0.10):
    thr = frac * array.max()
    vals = interp2d(array, freqs, cvels, f_curve, c_curve)
    m = vals >= thr
    m_s = np.convolve(m.astype(float), np.ones(5) / 5, mode='same') > 0.5
    return np.where(m_s, f_curve, np.nan), np.where(m_s, c_curve, np.nan)


# =====================================================================
# Figure — compact scientific, publication / PPT ready, full box frame
# =====================================================================
fig = plt.figure(figsize=(10.5, 5.8), dpi=300)
gs = GridSpec(2, 3, figure=fig,
              width_ratios=[0.55, 1.0, 1.0],
              height_ratios=[1.0, 1.0],
              hspace=0.18,
              wspace=0.24,
              top=0.94, bottom=0.13,
              left=0.08, right=0.98)

ax_vs = fig.add_subplot(gs[:, 0])    # velocity model
ax_ru = fig.add_subplot(gs[0, 1])    # RU (b)
ax_rv = fig.add_subplot(gs[0, 2])    # RV (c)
ax_rw = fig.add_subplot(gs[1, 1])    # RW (d)
ax_wt = fig.add_subplot(gs[1, 2])    # Weighted (e)

# ---- Velocity model ----
vs_step = np.append(vs, vs[-1])
z_step = cum_thk.copy()
ax_vs.step(vs_step, z_step, 'b-', where='pre', linewidth=2.0, label='Vs')
ax_vs.set_xlabel('Vs (km/s)', labelpad=4)
ax_vs.set_ylabel('Depth (m)', labelpad=4)
ax_vs.set_ylim([150, 0])
ax_vs.set_xlim([0, 1.3])
ax_vs.legend(loc='lower left', frameon=False)
ax_vs.yaxis.set_major_locator(MultipleLocator(50))
ax_vs.yaxis.set_minor_locator(MultipleLocator(10))
ax_vs.xaxis.set_major_locator(MultipleLocator(0.2))
ax_vs.xaxis.set_minor_locator(MultipleLocator(0.05))
ax_vs.tick_params(which='both', direction='out')
ax_vs.set_title('Velocity model', loc='center', pad=8)
ax_vs.text(0.03, 0.97, '(a)', transform=ax_vs.transAxes,
           fontsize=16, fontweight='bold', va='top', ha='left')

# ---- Dispersion panels (2x2) ----
arrays = [ru, rv, rw, W_weighted]
vmx = [vmax_u, vmax_v, vmax_w, vmax_wt]
titles = ['RU (Vertical)', 'RV (Radial)', 'RW (Transverse)', 'Weighted']
letters = ['b', 'c', 'd', 'e']
axes = [ax_ru, ax_rv, ax_rw, ax_wt]
cmaps = ['Reds', 'Blues', 'Greens', 'Greys']

curves_list = [
    ('Rayleigh', curves_rayleigh),  # (b) RU
    ('Rayleigh', curves_rayleigh),  # (c) RV
    ('Love', curves_love),          # (d) RW
    (None, {}),                     # (e) Weighted, no curves
]

mode_colors = ['#e41a1c', '#377eb8', '#4daf4a', '#984ea3', '#ff7f00', '#a65628']

for ax, array, vmx_i, title, cmap, (curve_type, curves), letter in zip(
        axes, arrays, vmx, titles, cmaps, curves_list, letters):

    im = ax.imshow(array.T, aspect='auto',
                   extent=[FW_FMIN, FW_FMAX, FW_CMIN, FW_CMAX],
                   origin='lower', cmap=cmap, vmin=0, vmax=vmx_i,
                   interpolation='nearest')
    ax.set_xlim([FW_FMIN, FW_FMAX])
    ax.set_ylim([FW_CMIN, FW_CMAX])
    ax.xaxis.set_major_locator(MultipleLocator(5))
    ax.xaxis.set_minor_locator(MultipleLocator(1))
    ax.yaxis.set_major_locator(MultipleLocator(0.3))
    ax.yaxis.set_minor_locator(MultipleLocator(0.1))
    ax.tick_params(which='both', direction='out')

    if curves:
        for mode, (f_curve, c_curve) in curves.items():
            lab = f'{curve_type} M{mode}' if curve_type else None
            ax.plot(f_curve, c_curve, color=mode_colors[mode % len(mode_colors)],
                    linewidth=1.8, alpha=0.7, linestyle='--', label=lab, zorder=5)

    ax.scatter(np.ones(len(vs)) * FW_FMIN, vs, s=25, color='black',
               marker='<', zorder=10, clip_on=False)
    ax.scatter(np.ones(len(vs)) * FW_FMAX, vs, s=25, color='black',
               marker='>', zorder=10, clip_on=False)

    ax.set_title(title, loc='center', pad=8)
    ax.text(0.03, 0.97, f'({letter})', transform=ax.transAxes,
            fontsize=16, fontweight='bold', va='top', ha='left')

# ---- Shared axis labels ----
ax_ru.set_ylabel('Phase velocity (km/s)', labelpad=4)
ax_rw.set_ylabel('Phase velocity (km/s)', labelpad=4)
ax_rw.set_xlabel('Frequency (Hz)', labelpad=4)
ax_wt.set_xlabel('Frequency (Hz)', labelpad=4)
for a in (ax_ru, ax_rv):
    a.tick_params(labelbottom=False)
for a in (ax_rv, ax_wt):
    a.tick_params(labelleft=False)

# Legends
ax_ru.legend(loc='upper right', frameon=False, ncol=2,
             handlelength=1.5, columnspacing=0.8)
ax_rv.legend(loc='upper right', frameon=False, ncol=2,
             handlelength=1.5, columnspacing=0.8)
ax_rw.legend(loc='upper right', frameon=False, ncol=2,
             handlelength=1.5, columnspacing=0.8)

# =====================================================================
# Save: PNG (300 dpi raster) + PDF (vector)
# =====================================================================
BASE = os.path.join(FIG_DIR, "forward_model")
save_kw = dict(bbox_inches='tight', facecolor='white')

out_png = BASE + ".png"
fig.savefig(out_png, dpi=300, **save_kw)
print(f"\nSaved PNG  (raster, 300 dpi): {out_png}")

out_pdf = BASE + ".pdf"
fig.savefig(out_pdf, format='pdf', **save_kw)
print(f"Saved PDF  (vector)          : {out_pdf}")

plt.close(fig)
