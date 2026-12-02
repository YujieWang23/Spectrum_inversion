"""Plot one field inversion using the station-row layout of Figures 8 and 9."""

import argparse
from pathlib import Path
import sys

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "forward_demo"))
from dispersion import dispersion_curves
from utils import vp_from_vs, rho_from_vp


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("result", type=Path, nargs="?", default=ROOT / "results/0070.npz")
    args = parser.parse_args()
    plt.rcParams.update(
        {
            "font.family": "serif",
            "font.serif": ["Times New Roman", "STIXGeneral", "DejaVu Serif"],
            "mathtext.fontset": "stix",
            "font.size": 10,
            "axes.linewidth": 0.65,
            "pdf.fonttype": 42,
        }
    )
    fig = plt.figure(figsize=(10.6, 3.5))
    gs = fig.add_gridspec(
        1,
        7,
        width_ratios=[1.0, 0.31, 1.34, 0.13, 1.34, 0.07, 0.055],
        left=0.07,
        right=0.93,
        bottom=0.23,
        top=0.90,
        wspace=0,
    )
    profile, obs, pred, cb = [fig.add_subplot(gs[0, i]) for i in (0, 2, 4, 6)]
    with np.load(args.result) as result:
        thk, vs = result["thicknesses"], result["inverted_vs"]
        depth = np.repeat(np.r_[0, np.cumsum(thk) * 1000], 2)[1:-1]
        profile.fill_betweenx(
            depth,
            np.repeat(result["bounds_lo_21"], 2),
            np.repeat(result["bounds_hi_21"], 2),
            facecolor="#F2F2F1",
            edgecolor=".45",
            linewidth=0.35,
            label="Search range",
        )
        profile.plot(
            np.repeat(result["true_vs"], 2),
            depth,
            color="#3E454A",
            ls=(0, (4, 2)),
            lw=1.0,
            label="Regional prior",
        )
        profile.plot(np.repeat(vs, 2), depth, color="#C52130", lw=1.9, label="Inverted")
        profile.set(
            xlim=(0, 1.55),
            ylim=(95, -2),
            xticks=[0, 0.5, 1, 1.5],
            yticks=[0, 20, 40, 60, 80],
            xlabel=r"$V_s$ (km/s)",
            ylabel="Depth (m)",
        )
        profile.set_title(f"(a)  Channel {int(result['station'])}", loc="left")
        profile.legend(loc="upper right", fontsize=8, framealpha=0.9, edgecolor="none")
        extent = [float(result[k]) for k in ("fw_fmin", "fw_fmax", "fw_cmin", "fw_cmax")]
        vp = vp_from_vs(vs)
        periods = np.geomspace(1 / extent[1], 1 / extent[0], 500)
        curves = dispersion_curves(thk, vp, vs, rho_from_vp(vp), periods)
        colors = ["#CC591C", "#0072B2", "#00936F", "#A25592"]
        for ax, key, title in [(obs, "W_obs", "(b)  Observed"), (pred, "W_pred", "(c)  Predicted")]:
            a = result[key]
            vmax = np.percentile(a, 95)
            if vmax <= 0 or not np.isfinite(a).all():
                raise ValueError(f"Invalid spectrum in {key}")
            im = ax.imshow(
                np.clip(a.T / vmax, 0, 1),
                extent=extent,
                origin="lower",
                aspect="auto",
                cmap="Greys",
                interpolation="bilinear",
                vmin=0,
                vmax=1,
                rasterized=True,
            )
            for m, (f, c) in curves.items():
                ax.plot(f, c, ls=(0, (4, 2)), color=colors[m], lw=0.95, label=f"Mode {m}")
            ax.set(
                xlim=(extent[0], min(30, extent[1])),
                ylim=extent[2:],
                xlabel="Frequency (Hz)",
                xticks=[5, 10, 15, 20, 25, 30],
                yticks=[0.2, 0.4, 0.6, 0.8],
            )
            ax.set_title(title, loc="left")
        obs.set_ylabel("Phase velocity (km/s)")
        pred.tick_params(labelleft=False)
        pred.text(
            0.97,
            0.96,
            f"SSIM {result['ssim_box']:.3f}",
            transform=pred.transAxes,
            ha="right",
            va="top",
            bbox=dict(facecolor="white", alpha=0.85, edgecolor="none", pad=1),
        )
        handles, labels = pred.get_legend_handles_labels()
        fig.legend(
            handles, labels, loc="lower center", bbox_to_anchor=(0.60, 0.005), frameon=False, ncol=4
        )
        fig.colorbar(im, cax=cb, label="Normalized amplitude", ticks=[0, 0.25, 0.5, 0.75, 1])
    output = ROOT / "figures" / args.result.stem
    output.parent.mkdir(exist_ok=True)
    for ext in ["png", "pdf"]:
        fig.savefig(output.with_suffix("." + ext), dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(output.with_suffix(".png"))


if __name__ == "__main__":
    main()
