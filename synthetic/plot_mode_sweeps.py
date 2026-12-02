"""Panel layouts, line colours and spectral scaling used in manuscript Figures 4 and 6."""

import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.ticker import MultipleLocator
import numpy as np


def plot_sweep(case, records, output):
    kissing = case == "kissing"
    model_colors = (
        ["#E64B35", "#4DBBD5", "#00A087", "#3C5488"]
        if kissing
        else ["#2ca02c", "#1f77b4", "#d62728"]
    )
    mode_colors = (
        ["#1f77b4", "#d62728", "#2ca02c"]
        if kissing
        else ["#d62728", "#1f77b4", "#2ca02c", "#ff7f0e", "#9467bd", "#8c564b"]
    )
    plt.rcParams.update(
        {
            "font.family": "serif",
            "font.serif": ["Times New Roman", "STIXGeneral", "DejaVu Serif"],
            "mathtext.fontset": "stix",
            "font.size": 12,
            "pdf.fonttype": 42,
            "xtick.direction": "in",
            "ytick.direction": "in",
            "xtick.top": True,
            "ytick.right": True,
        }
    )
    fig = plt.figure(figsize=(11, 6) if kissing else (12, 6.8))
    outer = fig.add_gridspec(
        1,
        2,
        width_ratios=[0.75, 2.05] if kissing else [0.9, 3.1],
        left=0.075,
        right=0.975 if kissing else 0.89,
        top=0.93,
        bottom=0.12,
        wspace=0.25,
    )
    profile = fig.add_subplot(outer[0])
    cols = 2 if kissing else 3
    panels = outer[1].subgridspec(2, cols, wspace=0.08, hspace=0.13)
    zmax = 250 if kissing else 80
    profile.set(
        xlim=(0, 1.4 if kissing else 1.6),
        ylim=(zmax, 0),
        ylabel="Depth (m)",
        xlabel=r"$V_s$ (km s$^{-1}$)",
    )
    profile.text(-0.19, 1.01, "(a)", transform=profile.transAxes)
    profile.xaxis.set_major_locator(MultipleLocator(0.4))
    if kissing:
        profile.axhspan(60, 160, color="#fff4e6", alpha=0.55)
    for idx, data in enumerate(records):
        vs = data["vs_kms"]
        edges = np.r_[0, np.cumsum(data["thickness_km"][:-1]) * 1000, zmax]
        var = vs[2] if kissing else vs[-1]
        label = rf"$V_{{s3}}={var:.2f}$" if kissing else rf"$\beta_2={var:.2f}$"
        z, v = np.repeat(edges, 2)[1:-1], np.repeat(vs, 2)
        profile.plot(v, z, color=model_colors[idx], lw=1.7, label=label)
        if kissing and idx == len(records) - 1:
            profile.plot(v[:4], z[:4], color="black", lw=1.7)
            profile.plot(v[-2:], z[-2:], color="black", lw=1.7)
        f, c = data["frequency_hz"], data["phase_velocity_kms"]
        for component in ["radial"] if kissing else ["transverse", "radial"]:
            love = component == "transverse"
            row, col = divmod(idx, 2) if kissing else (int(not love), idx)
            ax = fig.add_subplot(panels[row, col])
            values = data[component]
            scaled = np.clip(values / np.percentile(values, 95), 0, 1)
            im = ax.imshow(
                scaled.T,
                origin="lower",
                aspect="auto",
                cmap="Greys",
                extent=(f[0], f[-1], c[0], c[-1]),
                vmin=0,
                vmax=1,
                rasterized=True,
            )
            for m, color in enumerate(mode_colors):
                key = f"love_mode{m}" if love else f"mode{m}"
                if key + "_hz" not in data:
                    continue
                fx, cy = data[key + "_hz"], data[key + "_kms"]
                if not kissing:
                    fi = np.searchsorted(f, fx).clip(0, len(f) - 1)
                    ci = np.searchsorted(c, cy).clip(0, len(c) - 1)
                    cy = np.where(scaled[fi, ci] >= 0.25, cy, np.nan)
                ax.plot(
                    fx,
                    cy,
                    color=color,
                    lw=1.4,
                    ls=(0, (4, 2)),
                    label=f"Mode {m}",
                    path_effects=[pe.withStroke(linewidth=2, foreground="#343434")],
                )
            ax.axhline(vs[-1], color=".25", ls=":", lw=1)
            ax.set(xlim=(0, f[-1]), ylim=(0.2 if kissing else 0.15, 1.6))
            ax.xaxis.set_major_locator(MultipleLocator(2 if kissing else 10))
            ax.yaxis.set_major_locator(MultipleLocator(0.2 if kissing else 0.3))
            ax.minorticks_on()
            ax.tick_params(
                which="both", top=True, right=True, labelbottom=row == 1, labelleft=col == 0
            )
            if row == 1:
                ax.set_xlabel("Frequency (Hz)")
            if col == 0:
                ax.set_ylabel(r"Phase Velocity (km s$^{-1}$)")
            tag = chr(ord("b") + row * cols + col)
            ax.text(
                0.03 if kissing else -0.10,
                0.95 if kissing else 1.02,
                f"({tag})",
                transform=ax.transAxes,
                va="top" if kissing else "bottom",
                bbox=dict(facecolor="white", alpha=0.8, edgecolor="none", pad=1),
            )
            if kissing or love:
                panel_label = rf"$V_{{s3}}={var*1000:.0f}$ m/s" if kissing else label
                ax.text(
                    0.97,
                    0.05,
                    panel_label,
                    transform=ax.transAxes,
                    ha="right",
                    color=model_colors[idx] if kissing else "black",
                    bbox=dict(facecolor="white", alpha=0.85, edgecolor=".8", pad=1),
                )
            if kissing and idx == 1:
                ax.text(
                    0.98,
                    0.65,
                    r"$V_{s,\max}$ (1.20)",
                    transform=ax.transAxes,
                    ha="right",
                    va="bottom",
                    fontsize=10,
                )
            if col == 0 and (not kissing or row == 0):
                ax.legend(
                    loc="center right" if kissing else "upper right",
                    fontsize=9,
                    ncol=1 if kissing else 2,
                    title=None if kissing else ("Love Waves" if love else "Rayleigh Waves"),
                    handlelength=1.5,
                )
    profile.yaxis.set_major_locator(MultipleLocator(50 if kissing else 20))
    profile.minorticks_on()
    profile.legend(loc="lower left" if kissing else "upper right", fontsize=10)
    if not kissing:
        fig.colorbar(
            im, cax=fig.add_axes([0.91, 0.12, 0.012, 0.81]), label="Normalized Spectral Energy"
        )
    for ext in ["png", "pdf"]:
        fig.savefig(output.with_suffix("." + ext), dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
