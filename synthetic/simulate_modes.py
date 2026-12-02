"""Forward simulations and manuscript-style figures for the two modal sweeps."""

import argparse
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "forward_demo"))
from dispersion import dispersion_curves
from utils import build_mod_content, read_wpz, rho_from_vp, run_erzwp, vp_from_vs
from plot_mode_sweeps import plot_sweep


def simulate(case):
    kissing = case == "kissing"
    if kissing:
        thickness = np.array([0.010, 0.050, 0.100, 0.0])
        models = [[0.30, 0.50, v, 1.20] for v in [0.90, 0.70, 0.50, 0.40]]
        nf, nc, fmax, cmin, cmax = 400, 500, 10.0, 0.10, 1.65
    else:
        thickness = np.array([0.030, 0.0])
        models = [[0.20, v] for v in [0.60, 1.15, 1.50]]
        nf, nc, fmax, cmin, cmax = 220, 220, 40.0, 0.15, 1.60

    output = HERE / "results" / f"mode_{case}"
    output.mkdir(parents=True, exist_ok=True)
    periods = np.geomspace(1 / fmax, 1 / 0.2, 500)
    records = []
    with TemporaryDirectory() as tmp:
        model, spectrum = Path(tmp) / "model.mod", Path(tmp) / "spectrum.wpz"
        for velocities in models:
            vs = np.array(velocities)
            model.write_text(build_mod_content(case, vs, thickness))
            data = dict(vs_kms=vs, thickness_km=thickness)
            vp = vp_from_vs(vs)
            for wave in ["rayleigh"] if kissing else ["rayleigh", "love"]:
                love = wave == "love"
                spectrum.unlink(missing_ok=True)
                run_erzwp(
                    model,
                    spectrum,
                    n_phase=nc,
                    cmin=cmin,
                    cmax=cmax,
                    n_freq=nf,
                    fmin=0.2,
                    fmax=fmax,
                    wave_type=int(love),
                ).check_returncode()
                freq, _, radial, transverse, velocity = read_wpz(spectrum)
                values = transverse if love else radial
                if not np.isfinite(values).all() or np.percentile(values, 95) <= 0:
                    raise ValueError(f"Invalid {wave} spectrum for {velocities}")
                data.update(frequency_hz=freq, phase_velocity_kms=velocity)
                data["transverse" if love else "radial"] = values
                modes = range(3 if kissing else (5 if love else 6))
                curves = dispersion_curves(
                    thickness, vp, vs, rho_from_vp(vp), periods, modes=modes, wave=wave
                )
                if 0 not in curves:
                    raise RuntimeError(f"No {wave} fundamental-mode curve for {velocities}")
                for mode, (f, c) in curves.items():
                    key = f"love_mode{mode}" if love else f"mode{mode}"
                    data[f"{key}_hz"] = f
                    data[f"{key}_kms"] = c
            varied = vs[2] if kissing else vs[-1]
            np.savez_compressed(output / f"vs_{varied:.2f}.npz", **data)
            records.append(data)

    figures = HERE / "figures"
    figures.mkdir(exist_ok=True)
    plot_sweep(case, records, figures / f"mode_{case}")
    print(f"Saved {len(models)} model spectra in {output}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=["kissing", "truncation"])
    simulate(parser.parse_args().case)
