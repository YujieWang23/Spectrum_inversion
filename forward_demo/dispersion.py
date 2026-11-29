"""Theoretical surface-wave dispersion curves (disba).

The article overlays analytic Rayleigh/Love dispersion curves on the synthetic
spectra.  The original workflow used a compiled CPS ``surfdisp96`` shared
library; to keep this repository portable across platforms, the curves are
computed here with the pure-Python ``disba`` package instead.
"""
import numpy as np


def dispersion_curves(thickness, vp, vs, rho, periods, modes=(0, 1, 2, 3),
                       wave="rayleigh", algorithm="dunkin", dc=5e-5):
    """Compute phase-velocity dispersion curves for a layered model.

    Parameters
    ----------
    thickness : array_like — layer thicknesses (km); the last value is the
        half-space and must be 0.0.
    vp, vs, rho : array_like — P velocity (km/s), S velocity (km/s) and
        density (g/cm^3) per layer.
    periods : array_like — periods (s).
    modes : sequence of int — mode indices (0 = fundamental).
    wave : str — "rayleigh" or "love".
    algorithm : str — disba root solver ("dunkin" or "fast-delta").
    dc : float — phase-velocity root-search step (km/s).  A small value
        resolves the fundamental mode of strong shallow contrasts.

    Returns
    -------
    curves : dict — {mode: (f, c)} where ``f`` (Hz) and ``c`` (km/s) are
        equal-length arrays containing only the roots that were found.
    """
    from disba import PhaseDispersion

    thickness = np.asarray(thickness, dtype=float)
    vp = np.asarray(vp, dtype=float)
    vs = np.asarray(vs, dtype=float)
    rho = np.asarray(rho, dtype=float)
    periods = np.asarray(periods, dtype=float)

    if thickness[-1] != 0.0:
        thickness = thickness.copy()
        thickness[-1] = 0.0

    pd = PhaseDispersion(thickness, vp, vs, rho,
                         algorithm=algorithm, dc=dc)
    curves = {}
    for m in modes:
        try:
            curve = pd(periods, m, wave)
            f = 1.0 / np.asarray(curve.period, dtype=float)
            c = np.asarray(curve.velocity, dtype=float)
            if len(c) > 3:
                curves[m] = (f, c)
        except Exception:
            pass
    return curves
