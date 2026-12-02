"""Forward simulations for the mode-kissing and mode-truncation model sweeps."""

import argparse
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "forward_demo"))
from dispersion import dispersion_curves
from utils import build_mod_content, read_wpz, rho_from_vp, run_erzwp, vp_from_vs


def simulate(case):
    if case == "kissing":
        thickness = np.array([0.010, 0.050, 0.100, 0.0])
        models = [[0.30, 0.50, v, 1.20] for v in [0.90, 0.70, 0.50, 0.40]]
        nf, nc, fmax, cmin, cmax = 400, 500, 10.0, 0.10, 1.65
    else:
        thickness = np.array([0.030, 0.0])
        models = [[0.20, v] for v in [0.60, 1.15, 1.50]]
        nf, nc, fmax, cmin, cmax = 220, 220, 40.0, 0.15, 1.60

    output = HERE / "results" / f"mode_{case}"
    output.mkdir(parents=True, exist_ok=True)
    fig, axes = plt.subplots(1, len(models), figsize=(3.3 * len(models), 3.5),
                             sharey=True, layout="constrained")
    periods = np.geomspace(1 / fmax, 1 / 0.2, 500)
    with TemporaryDirectory() as tmp:
        model, spectrum = Path(tmp) / "model.mod", Path(tmp) / "spectrum.wpz"
        for ax, velocities in zip(axes, models):
            vs = np.array(velocities)
            model.write_text(build_mod_content(case, vs, thickness))
            spectrum.unlink(missing_ok=True)
            run_erzwp(model, spectrum, n_phase=nc, cmin=cmin, cmax=cmax,
                      n_freq=nf, fmin=0.2, fmax=fmax, wave_type=0).check_returncode()
            freq, _, radial, _, velocity = read_wpz(spectrum)
            limit = np.percentile(np.clip(radial, 0, None), 95)
            if not np.isfinite(radial).all() or limit <= 0:
                raise ValueError(f"Invalid radial spectrum for {velocities}")
            ax.pcolormesh(freq, velocity, radial.T, shading="auto",
                          cmap="Greys", vmin=0, vmax=limit)
            vp = vp_from_vs(vs)
            curves = dispersion_curves(thickness, vp, vs, rho_from_vp(vp),
                                       periods, modes=(0, 1, 2))
            if 0 not in curves:
                raise RuntimeError(f"No fundamental-mode curve for {velocities}")
            data = {}
            for mode, (f, c) in curves.items():
                ax.plot(f, c, "--", linewidth=1.1, label=f"Mode {mode}")
                data[f"mode{mode}_hz"] = f
                data[f"mode{mode}_kms"] = c
            ax.axhline(vs[-1], color="0.35", linestyle=":", label="Half-space Vs")
            label = "Layer 3" if case == "kissing" else "Half-space"
            varied = vs[2] if case == "kissing" else vs[-1]
            ax.set(title=f"{label} Vs = {varied:.2f} km/s", xlabel="Frequency (Hz)",
                   xlim=(0.2, fmax), ylim=(cmin, cmax))
            np.savez_compressed(output / f"vs_{varied:.2f}.npz", frequency_hz=freq,
                                phase_velocity_kms=velocity, radial=radial,
                                vs_kms=vs, thickness_km=thickness, **data)
    axes[0].set_ylabel("Phase velocity (km/s)")
    axes[-1].legend(loc="lower right", fontsize=8)
    figures = HERE / "figures"
    figures.mkdir(exist_ok=True)
    fig.savefig(figures / f"mode_{case}.png", dpi=200)
    plt.close(fig)
    print(f"Saved {len(models)} model spectra in {output}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=["kissing", "truncation"])
    simulate(parser.parse_args().case)
