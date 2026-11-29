# Spectrum_inversion

Estimate a layered shear-wave velocity profile directly from a surface-wave dispersion spectrum. The ERZWP Fortran solver predicts the frequency–phase-velocity image for a candidate model. Differential evolution (DE) searches velocity control points by comparing observed and predicted images with the structural similarity index (SSIM). The Hefei workflow adds a total-variation penalty to the velocity controls.

## Forward model

The [four-layer example](forward_demo/forward_model.py) computes vertical, radial and transverse spectra. Rayleigh and Love dispersion curves from disba provide an independent overlay. Layer thicknesses are in kilometres, velocities in km/s and frequencies in Hz.

![Forward spectra and theoretical dispersion curves](examples/forward_model.png)

## Build and run

Use macOS or Linux with Python 3.12 and GNU Fortran. Run these commands from the repository root.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
bash forward_demo/forward/build.sh
python forward_demo/forward_model.py
```

The compiler builds the local executable from the included Fortran source. The Python wrapper can also build it at first use. For a headless machine set `MPLBACKEND=Agg`.

## Synthetic recovery

The [synthetic experiment](synthetic/invert_noise.py) applies the same search to three versions of a known model's spectrum: the original, one with additive amplitude noise and one with Gaussian blur. Each inversion fits its own input. Recovery metrics compare the predictions with the clean spectrum and the known velocity profile.

```sh
python synthetic/invert_noise.py
python synthetic/plot_noise.py
```

Results are saved in `synthetic/results/` and figures in `synthetic/figures/`. The figure below is the reference figure supplied with the experiment.

![Velocity recovery and dispersion spectra for three noise conditions](examples/synthetic_noise.png)

## Hefei field example

[Image extraction](hefei/extract_dispersion.py) decodes the calibrated colour scale of the supplied station 0070 image into frequency (Hz), phase velocity (m/s) and amplitude. [Batch inversion](hefei/invert_batch.py) interpolates each observation onto the forward grid and fits the 2–20 Hz band using 18 velocity controls. The output includes the inferred profile, observed and predicted spectra, and fit metrics.

```sh
python hefei/extract_dispersion.py
python hefei/invert_batch.py
python hefei/plot_station.py
```

Place additional images in `hefei/data_images/`. Check the pixel bounds, axis limits and colour map in [config.py](hefei/config.py) when using another plotting format. Extracted spectra go to `hefei/extracted/` and station results to `hefei/results/`. The reference velocity profile in the field output is the regional prior.

![Station 0070 fit and velocity profile](examples/hefei_0070.png)

## Short verification run

Set `SPECTRUM_MAXITER=1` for either inversion to exercise the full input-to-output path quickly. Defaults are 200 generations for the synthetic experiment and 180 for Hefei. Both use 20 individuals. Set `SPECTRUM_WORKERS` to choose the worker count (default 1). Use the default iteration budgets for scientific comparisons.

The forward solver source cites B. L. N. Kennett (1980), *Seismic waves in a stratified half space — II. Theoretical seismograms*. Elastic-property conversions follow Brocher (2005). The code uses the SSIM measure of Wang et al. (2004).

## Verification

On macOS with Python 3.12 and GNU Fortran, a clean source build produced all three forward spectra and Rayleigh/Love modes 0–3. With three workers and the default iteration limits, the synthetic runs produced clean-reference SSIM scores of 0.999 (clean input), 0.940 (noise) and 0.942 (blur). Station 0070 produced a 21-layer velocity profile after 3,620 objective evaluations, with fit-window SSIM 0.378. Synthetic and field scores use different reference images and fit windows.
