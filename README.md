# Spectrum_inversion

Estimate a layered shear-wave velocity profile directly from a surface-wave dispersion spectrum. The ERZWP Fortran solver predicts the frequency–phase-velocity image for a candidate model. Differential evolution (DE) searches velocity control points by comparing observed and predicted images with the structural similarity index (SSIM). The Hefei workflow adds a total-variation penalty to the velocity controls.

## Forward model

**ERZWP was written by Brian L. N. Kennett.** The [Fortran source](forward_demo/forward/erzwp.f) carries his program and subroutine headers. His original software distribution, *Construction of Frequency-Slowness and Frequency-Phase speed diagrams*, includes the solver documentation. The Python examples in this repository call ERZWP to generate the synthetic spectra. [Original software and documentation](https://doi.org/10.5281/zenodo.7384357) · [Reflectivity calculation, Kennett (1980)](https://doi.org/10.1111/j.1365-246X.1980.tb04299.x)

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

## Mode kissing and mode truncation

The [forward simulations](synthetic/simulate_modes.py) generate the model profiles and spectra for Figures 4 and 6. Run from the repository root.

```sh
python synthetic/simulate_modes.py kissing
python synthetic/simulate_modes.py truncation
```

* **Mode kissing, Figure 4.** Compare four profiles with interfaces at 10, 60 and 160 m. The third-layer shear velocity decreases from 0.90 to 0.40 km/s while the half-space stays at 1.20 km/s. Follow the fundamental and first higher Rayleigh branches where they approach one another.
* **Mode truncation, Figure 6.** A 30 m layer with shear velocity 0.20 km/s overlies half-spaces with velocities of 0.60, 1.15 and 1.50 km/s. The horizontal dotted line marks the half-space shear velocity. Compare the termination of trapped-mode curves with the radial spectral response near and above that line.

Both figures are written as a 300 dpi PNG and a PDF in `synthetic/figures/`. The mode-kissing plot shows radial Rayleigh spectra. The mode-truncation plot pairs transverse Love spectra on the top row with radial Rayleigh spectra below. Dashed lines trace theoretical modes and the dotted lines mark the half-space shear velocity. Each model archive in `synthetic/results/mode_kissing/` or `synthetic/results/mode_truncation/` stores the layer model, frequency and velocity axes, unscaled radial amplitudes and modal curves. Truncation archives also include transverse amplitudes and Love-mode curves. The last thickness entry denotes the half-space.

![Mode kissing across the four third-layer velocities](examples/mode_kissing.png)

![Mode truncation across the three half-space velocities](examples/mode_truncation.png)

## Synthetic recovery

The [synthetic experiment](synthetic/invert_noise.py) applies the same search to three versions of a known model's spectrum: the original, one with additive amplitude noise and one with Gaussian blur. Each inversion fits its own input. Recovery metrics compare the predictions with the clean spectrum and the known velocity profile.

```sh
python synthetic/invert_noise.py
python synthetic/plot_noise.py
```

Results are saved in `synthetic/results/` and figures in `synthetic/figures/`. The figure below is the reference figure supplied with the experiment.

![Velocity recovery and dispersion spectra for three noise conditions](examples/synthetic_noise.png)

## Hefei field examples

[Image extraction](hefei/extract_dispersion.py) decodes the calibrated colour scale of each supplied channel image into frequency (Hz), phase velocity (m/s) and amplitude. [Batch inversion](hefei/invert_batch.py) interpolates each observation onto the forward grid and fits the 2–20 Hz band using 18 velocity controls. The output includes the inferred profile, observed and predicted spectra, and fit metrics.

```sh
python hefei/extract_dispersion.py
python hefei/invert_batch.py
python hefei/plot_station.py
```

The supplied inputs are dispersion-spectrum images from the Hefei study by Lei and Wang (2024). Channel **0070** is the field comparison in Figure 8. Channels **0410** and **0670** are the two locations in Figures 9a and 9b, respectively. The commands above extract and invert all three observations and plot channel 0070. To plot the other two results, run:

```sh
python hefei/plot_station.py hefei/results/0410.npz
python hefei/plot_station.py hefei/results/0670.npz
```

These commands run the field-data example with the repository settings. The synthetic self-inversion in the upper row of Figure 8 is a separate experiment. [Hefei data source: Lei and Wang (2024)](https://doi.org/10.1785/0220240050)

Place additional images in `hefei/data_images/`. Check the pixel bounds, axis limits and colour map in [config.py](hefei/config.py) when using another plotting format. Extracted spectra go to `hefei/extracted/` and station results to `hefei/results/`. The reference velocity profile in the field output is the regional prior.

The field plots follow the station-row layout of Figures 8–9. The red line is the inverted model, the dashed gray line is the regional starting profile and shading indicates the search range. The observed and predicted panels display the spectra saved by the inversion, scaled separately by their 95th percentiles for display. Dashed curves show the theoretical Rayleigh modes of the inverted model. The displayed score is the saved fit-window SSIM.

![Channel 70 field inversion](examples/hefei_0070.png)
![Channel 410 field inversion](examples/hefei_0410.png)
![Channel 670 field inversion](examples/hefei_0670.png)

## Short verification run

Set `SPECTRUM_MAXITER=1` for either inversion to exercise the full input-to-output path quickly. Defaults are 200 generations for the synthetic experiment and 180 for Hefei. Both use 20 individuals. Set `SPECTRUM_WORKERS` to choose the worker count (default 1). Use the default iteration budgets for scientific comparisons.

Elastic-property conversions follow Brocher (2005). The code uses the SSIM measure of Wang et al. (2004).

## Verification

On macOS with Python 3.12 and GNU Fortran, a clean source build produced all three forward spectra and Rayleigh/Love modes 0–3. With three workers and the default iteration limits, the synthetic runs produced clean-reference SSIM scores of 0.999 (clean input), 0.940 (noise) and 0.942 (blur). Station 0070 produced a 21-layer velocity profile after 3,620 objective evaluations, with fit-window SSIM 0.378. Synthetic and field scores use different reference images and fit windows.

## License

The authors license their original code and documentation under [Creative Commons Attribution-ShareAlike 4.0 International (CC BY-SA 4.0)](LICENSE). If you share an adaptation, credit the authors, indicate your changes, and distribute the adaptation under the same license or a compatible license.

Brian L. N. Kennett's ERZWP solver (`forward_demo/forward/erzwp.f` and `erzwp-iso.inc`) is separately licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Please credit [Kennett's original software release](https://doi.org/10.5281/zenodo.7384357) when reusing it.

The Hefei field spectra in `hefei/data_images/` come from [Lei and Wang (2024)](https://doi.org/10.1785/0220240050). Rights to those observations, including where they appear in example plots, remain with their respective rights holders.
