"""Plot the velocity profile and observed/predicted dispersion for one station."""
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    root = Path(__file__).resolve().parent
    parser.add_argument("result", type=Path, nargs="?", default=root / "results/0070.npz")
    args = parser.parse_args()
    with np.load(args.result) as result:
        fig, axes = plt.subplots(1, 3, figsize=(10, 3.7), constrained_layout=True)
        depth = np.r_[0, np.cumsum(result["thicknesses"][:-1])] * 1000
        # The last velocity describes a half-space, starting at the final interface.
        for key, label in [("true_vs", "Regional prior"), ("inverted_vs", "Inversion")]:
            axes[0].step(result[key], depth, where="pre", label=label)
            axes[0].plot(result[key][-1], depth[-1], ".")
        axes[0].invert_yaxis()
        axes[0].set(xlabel="Shear-wave velocity (km/s)", ylabel="Depth (m)")
        axes[0].legend(frameon=False)
        limits = [float(result[k]) for k in ("fw_fmin", "fw_fmax", "fw_cmin", "fw_cmax")]
        for ax, key, title in zip(axes[1:], ["W_obs", "W_pred"], ["Observed", "Predicted"]):
            ax.imshow(result[key].T, origin="lower", aspect="auto", extent=limits,
                      vmin=0, vmax=1, cmap="magma")
            ax.set(xlabel="Frequency (Hz)", ylabel="Phase velocity (km/s)", title=title)
        fig.suptitle(f"Hefei station {result['station']}   |   Fit-window SSIM {result['ssim_box']:.3f}")
    output = root / "figures" / (args.result.stem + ".png")
    output.parent.mkdir(exist_ok=True)
    fig.savefig(output, dpi=180)
    plt.close(fig)
    print(output)


if __name__ == "__main__":
    main()
