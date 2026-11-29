"""
Extract dispersion energy (f, c, amplitude) from FV-spectrum PNG images.
Pixels -> (frequency, phase velocity) via box calibration in config.py;
RGB -> amplitude(0..1) via inverse colormap lookup (jet). One npz per station.
"""
import os, glob
import numpy as np
import matplotlib
matplotlib.use("Agg")
from matplotlib import colormaps
from PIL import Image
from skimage.transform import resize

import config as C


def build_lut(name, n=512):
    return colormaps[name](np.linspace(0, 1, n))[:, :3] * 255.0


def decode_amplitude(rgb, lut, chunk=40000):
    """Nearest-colormap-entry lookup: RGB (M,3) -> scalar t in [0,1]."""
    M = rgb.shape[0]
    out = np.empty(M)
    for s in range(0, M, chunk):
        e = min(s + chunk, M)
        d = ((rgb[s:e, None, :] - lut[None, :, :]) ** 2).sum(-1)
        out[s:e] = d.argmin(1) / (lut.shape[0] - 1)
    return out


def extract_one(png_path, lut):
    A = np.asarray(Image.open(png_path).convert("RGB")).astype(float)

    # Interior of the axes frame
    box = A[C.IMG_Y_TOP + 1:C.IMG_Y_BOTTOM, C.IMG_X_LEFT + 1:C.IMG_X_RIGHT]
    h, w, _ = box.shape

    sat = box.max(2) - box.min(2)
    data_mask = sat > C.GRAY_SAT_THRESH          # exclude grid/text/white/black

    t = decode_amplitude(box.reshape(-1, 3), lut).reshape(h, w)
    t[~data_mask] = 0.0
    # Map colorbar range onto [CBAR_MIN, CBAR_MAX] (here 0..1, identity)
    t = C.CBAR_MIN + t * (C.CBAR_MAX - C.CBAR_MIN)

    # Resample box (vel-rows x freq-cols) onto the target grid
    t_grid = resize(t, (C.EXTRACT_NC, C.EXTRACT_NF), anti_aliasing=True, mode="edge")

    amp = t_grid.T            # (freq, vel); vel index 0 = box top = high velocity
    amp = amp[:, ::-1]        # flip so vel index 0 = VEL_MIN (increasing c)
    amp = np.clip(amp, 0.0, None)

    f_axis = np.linspace(C.FREQ_MIN, C.FREQ_MAX, C.EXTRACT_NF)   # Hz
    c_axis = np.linspace(C.VEL_MIN, C.VEL_MAX, C.EXTRACT_NC)     # m/s
    return f_axis, c_axis, amp


def main():
    lut = build_lut(C.COLORMAP)
    pngs = sorted(glob.glob(os.path.join(C.DATA_DIR, C.IMAGE_GLOB)))
    print(f"Found {len(pngs)} images in {C.DATA_DIR}")
    for p in pngs:
        name = os.path.splitext(os.path.basename(p))[0]
        station = name.split("-")[0]
        f, c, amp = extract_one(p, lut)
        out = os.path.join(C.EXTRACT_DIR, f"{station}.npz")
        np.savez(out, f=f, c=c, amp=amp, station=station, source=os.path.basename(p))

        # Validation: peak-energy phase velocity per frequency (dispersion ridge)
        ridge = " ".join(
            f"{f0:.0f}Hz:{c[amp[np.argmin(np.abs(f - f0))].argmax()]:.0f}"
            for f0 in [3, 5, 8, 12, 18, 25, 35])
        print(f"  {station}: amp[max={amp.max():.2f} mean={amp.mean():.3f}]  ridge(m/s)  {ridge}")


if __name__ == "__main__":
    main()
