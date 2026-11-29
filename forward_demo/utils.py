"""
Shared utilities for synthetic inversion workflow.

- Velocity model construction (Vp/Vs/Rho relations)
- ERZWP Fortran forward-modeling interface
- WZ dispersion data I/O
- Plotting helpers
"""
import os, subprocess, tempfile, shutil
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator

# ---- paths ----
WORK_DIR = os.path.dirname(os.path.abspath(__file__))
ERZWP_BIN = os.path.join(WORK_DIR, "forward", "bin", "erzwp")

SI_TMP = "/tmp/si"
os.makedirs(SI_TMP, exist_ok=True)


def _ensure_binary():
    """Compile the ERZWP Fortran solver from source if the binary is missing."""
    if not os.path.exists(ERZWP_BIN):
        build_sh = os.path.join(WORK_DIR, "forward", "build.sh")
        subprocess.run(["bash", build_sh], check=True)
    if not os.path.exists(ERZWP_BIN):
        raise FileNotFoundError(
            f"Forward solver not found at {ERZWP_BIN}. Run forward/build.sh "
            "with gfortran installed.")
    return ERZWP_BIN

# ---- Vp/Vs/Rho relations (matching ERZ-code reference) ----
def vp_from_vs(vs):
    """Vs to Vp (km/s), Brocher (2005) polynomial fit (Eq. 1)."""
    return (0.9409 + 2.0947*vs - 0.8206*(vs**2)
            + 0.2683*(vs**3) - 0.0251*(vs**4))

def rho_from_vp(vp):
    """Vp to density (g/cm^3), Brocher (2005) polynomial fit (Eq. 5)."""
    return (1.6612*vp - 0.4721*(vp**2) + 0.0671*(vp**3)
            - 0.0043*(vp**4) + 0.000106*(vp**5))

# ---- Model file I/O ----
def build_mod_content(model_name, vs_array, thk_array, qp=None, qs=None):
    """
    Build .mod file content for ERZWP.

    Parameters
    ----------
    model_name : str
    vs_array : list[float]  — Vs for each layer (km/s)
    thk_array : list[float] — thickness for each layer (km)
        The last thickness is the half-space (ignored by ERZWP but included for depth calc)

    Returns
    -------
    str : multi-line .mod content
    """
    nlay = len(vs_array)
    if qp is None or qs is None:
        # Depth-based Q: same attenuation for same depth regardless of discretization
        cum_thk = np.cumsum(thk_array)
        qp_d = np.ones(nlay) * 0.001
        qs_d = np.ones(nlay) * 0.002
        for i in range(nlay):
            z_top = cum_thk[i] - thk_array[i]
            z_bot = cum_thk[i]
            z_mid = (z_top + z_bot) / 2.0
            if z_mid < 0.010:
                qp_d[i], qs_d[i] = 0.012, 0.024
            elif z_mid < 0.080:
                qp_d[i], qs_d[i] = 0.004, 0.008
            elif z_mid < 0.150:
                qp_d[i], qs_d[i] = 0.002, 0.004
        if qp is None:
            qp = list(qp_d)
        if qs is None:
            qs = list(qs_d)

    lines = [model_name, f"          {nlay}           0"]
    for i in range(nlay):
        vp = vp_from_vs(vs_array[i])
        rho = rho_from_vp(vp)
        lines.append(f"3   {vp:0.3f}     {vs_array[i]:0.3f}     {rho:0.3f}   {thk_array[i]:0.3f}    {qp[i]:0.3f}    {qs[i]:0.3f}")
    return "\n".join(lines)

def read_mod_file(filepath, nskip=2):
    """Read .mod file, return list of dicts."""
    with open(filepath, 'r') as f:
        lines = f.readlines()
    data = []
    for i in range(nskip, len(lines)):
        p = lines[i].strip().split()
        if len(p) >= 6:
            data.append({'Vp': float(p[1]), 'Vs': float(p[2]),
                         'Rho': float(p[3]), 'Thickness': float(p[4])})
    return data

# ---- ERZWP Forward ----
def run_erzwp(mod_path, wpz_path, n_phase=450, cmin=0.10, cmax=2.00,
              n_freq=450, fmin=0.50, fmax=10.00, wave_type=1, mode='PH',
              n_slow=None, smin=None, smax=None):
    """
    Run ERZWP forward model (PH mode by default — matching ERZ-code reference).

    Uses short paths in /tmp/si/ to avoid Fortran character*40 limit.

    Parameters
    ----------
    mod_path : str — path to .mod file
    wpz_path : str — desired output .wpz path
    n_phase : number of phase-velocity points (<500), for PH mode
    cmin, cmax : phase velocity range (km/s), for PH mode
    n_freq, fmin, fmax : frequency grid (Hz)
    wave_type : source type — 0=P-source (vertical force), 1=S-source (SV force);
        both excite Rayleigh (P-SV) in RU/RV; Love (SH) is always in RW
    mode : 'PH' (phase-velocity) or 'SL' (slowness)
    n_slow, smin, smax : slowness grid (s/km), for SL mode (backward compat)

    Returns
    -------
    subprocess.CompletedProcess
    """
    import uuid, shutil
    model_name = os.path.splitext(os.path.basename(mod_path))[0]

    uid = uuid.uuid4().hex[:15]
    short_mod = os.path.join(SI_TMP, f"m{uid}.mod")
    short_wpz = os.path.join(SI_TMP, f"w{uid}.wpz")
    shutil.copy(mod_path, short_mod)

    # Backward compatibility: SL mode uses n_slow/smin/smax
    if mode == 'SL' and n_slow is not None:
        n_phase = n_slow
    if mode == 'SL' and smin is not None:
        cmin = smin
    if mode == 'SL' and smax is not None:
        cmax = smax

    inp_content = (
        f'"{model_name}"\n'
        f'"{short_wpz}"\n'
        f'"{short_mod}"\n'
        f'"{mode}"\n{n_phase}\n{cmin:0.4f}\n{cmax:0.4f}\n'
        f'{n_freq}\n{fmin:0.2f}\n{fmax:0.2f}\n{wave_type}\n'
    )

    result = subprocess.run(
        [_ensure_binary()],
        input=inp_content,
        capture_output=True,
        text=True,
        timeout=60
    )

    if result.returncode == 0 and os.path.exists(short_wpz):
        shutil.copy(short_wpz, wpz_path)

    for f in [short_mod, short_wpz]:
        if os.path.exists(f):
            os.remove(f)

    return result

# ---- WPZ Reading (matching ERZ-code reference) ----
def read_wpz_interleaved(filepath):
    """
    Read .wpz file keeping PG values and amplitudes interleaved.
    Matches the reference read_ascii_file() in ERZ-code/SISSLE/plot_output.py.

    Returns
    -------
    freqs : list[float]     — frequency values
    RU, RV, RW : (nf, 2*np) — interleaved PG + amplitude arrays
    """
    with open(filepath, 'r') as f:
        lines = f.readlines()

    data = {}
    i = 1  # skip header line
    while i < len(lines):
        freq = float(lines[i].strip())
        data[freq] = {
            'RU': list(map(float, lines[i+1].strip().split()[1:])),
            'RV': list(map(float, lines[i+2].strip().split()[1:])),
            'RW': list(map(float, lines[i+3].strip().split()[1:])),
        }
        i += 4

    freqs = sorted(data.keys())
    RU = np.array([data[f]['RU'] for f in freqs])
    RV = np.array([data[f]['RV'] for f in freqs])
    RW = np.array([data[f]['RW'] for f in freqs])

    return np.array(freqs), RU, RV, RW

def read_wpz(filepath):
    """
    Read .wpz file, extract amplitude-only matrices and phase velocity axis.

    Returns
    -------
    freqs : (nf,)           — Hz
    RU, RV, RW : (nf, np)   — amplitude matrices (amplitude columns only)
    cvels : (np,)           — phase velocity (km/s), increasing order
    """
    with open(filepath, 'r') as f:
        lines = f.readlines()

    nf, np_ = map(int, lines[0].strip().split())
    freqs = np.zeros(nf)
    RU = np.zeros((nf, np_))
    RV = np.zeros((nf, np_))
    RW = np.zeros((nf, np_))

    j = 1
    for i in range(nf):
        freqs[i] = float(lines[j].strip())

        ru_raw = np.array(lines[j+1].strip().split()[1:], dtype=float)
        rv_raw = np.array(lines[j+2].strip().split()[1:], dtype=float)
        rw_raw = np.array(lines[j+3].strip().split()[1:], dtype=float)

        RU[i, :] = ru_raw[1::2]
        RV[i, :] = rv_raw[1::2]
        RW[i, :] = rw_raw[1::2]
        j += 4

    # PG (slowness) grid — order depends on mode:
    #   PH mode: PG decreases (c increases) → 1/PG gives increasing cvels directly
    #   SL mode: PG increases (p increases) → need [::-1] for increasing cvels
    pg_vals = ru_raw[0::2]
    if pg_vals[0] > pg_vals[-1]:
        # PH mode
        cvels = 1.0 / pg_vals
    else:
        # SL mode
        cvels = 1.0 / pg_vals[::-1]
        RU = RU[:, ::-1]
        RV = RV[:, ::-1]
        RW = RW[:, ::-1]

    return freqs, RU, RV, RW, cvels

# ---- Weighted Dispersion ----
def weighted_dispersion(RU, RV, RW, wU=0.1, wV=1.0, wW=0.2):
    """Combine RU/RV/RW with weights. Default emphasises radial (RV)."""
    return wU * RU + wV * RV + wW * RW

# ---- Layer Discretization ----
def build_layer_discretization(n_layers=25, total_depth=0.6):
    """
    Build depth-to-thickness discretization: thin at surface, thick at depth.

    Parameters
    ----------
    n_layers : int
        Number of layers (including half-space).
    total_depth : float
        Total overburden depth in km.

    Returns
    -------
    thicknesses : (n_layers,) ndarray — thickness of each layer (km)
    depths_top : (n_layers,) ndarray — depth to top of each layer (km)
    """
    z = np.linspace(0, 1, n_layers) ** 1.8
    boundaries = z / z[-1] * total_depth
    thicknesses = np.diff(boundaries, prepend=0)

    thicknesses_m = np.round(thicknesses * 1000, 1)
    thicknesses_m = np.maximum(thicknesses_m, 3.0)
    thicknesses_km = thicknesses_m / 1000.0
    thicknesses_km = thicknesses_km / thicknesses_km.sum() * total_depth

    depths_top = np.zeros(n_layers)
    cum = 0.0
    for i in range(n_layers):
        depths_top[i] = cum
        cum += thicknesses_km[i]

    return thicknesses_km, depths_top


# ---- Plotting setup ----
def set_scientific_style():
    plt.rcParams['font.family'] = 'sans-serif'
    plt.rcParams['font.size'] = 11

def add_sci_ticks(ax, x_major=None, x_minor=None, y_major=None, y_minor=None):
    """Add inward ticks with MultipleLocator."""
    if x_major: ax.xaxis.set_major_locator(MultipleLocator(x_major))
    if x_minor: ax.xaxis.set_minor_locator(MultipleLocator(x_minor))
    if y_major: ax.yaxis.set_major_locator(MultipleLocator(y_major))
    if y_minor: ax.yaxis.set_minor_locator(MultipleLocator(y_minor))
    ax.tick_params(which='both', direction='in', top=True, right=True)
