"""
05_kernels_to_ylm.py - boundary kernels -> smoothed gradient as a degree-20 .ylm file.

SPECFEM writes the 400/670 boundary kernels per process; xcombine_surf_data
(see specfem/README_specfem.md) collects them into one file per event:
    d400_kernel_point.surf  /  d670_kernel_point.surf
Format: int32 number of points, then for each point float32 x, y, z, value.

This script reads one .surf file per event, fits spherical harmonics up to
degree LMAX (the projection used as smoothing in Koroni & Trampert 2021),
sums over events, and writes the result in the SPECFEM full_sh .ylm format.

Run   : python 05_kernels_to_ylm.py 400 work/kernels/*/d400_kernel_point.surf
Output: work/kernels/gradient_d400.ylm and gradient_d400.png
"""
import os
import sys
import numpy as np
import config as C
import sh_tools as sh


def read_surf_points(filename):
    """x, y, z (non-dimensional, Earth radius = 1) and kernel value of every point."""
    n = int(np.fromfile(filename, dtype="<i4", count=1)[0])
    d = np.fromfile(filename, dtype="<f4", offset=4).reshape(-1, 4).astype(float)
    if d.shape[0] != n:
        raise ValueError(f"{filename}: header says {n} points, file has {d.shape[0]}")
    return d[:, 0], d[:, 1], d[:, 2], d[:, 3]


def plot_map(coeffs, title, filename, lmax=C.LMAX):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    lat = np.arange(-89.5, 90, 1.0)
    lon = np.arange(-180, 180.5, 1.0)
    LON, LAT = np.meshgrid(lon, lat)
    val = sh.evaluate(coeffs, LAT.ravel(), LON.ravel()).reshape(LAT.shape)
    vmax = np.max(np.abs(val))
    fig, ax = plt.subplots(figsize=(9, 4.5))
    im = ax.pcolormesh(LON, LAT, val, cmap="RdBu_r", vmin=-vmax, vmax=vmax, shading="auto")
    ax.set_xlabel("longitude"); ax.set_ylabel("latitude"); ax.set_title(title)
    plt.colorbar(im, ax=ax)
    fig.savefig(filename, dpi=150, bbox_inches="tight")


if __name__ == "__main__":
    depth = sys.argv[1]                       # "400" or "670"
    files = sys.argv[2:]
    out_dir = os.path.join(C.WORKDIR, "kernels")
    os.makedirs(out_dir, exist_ok=True)

    total = np.zeros((C.LMAX + 1) ** 2)
    for f in files:
        x, y, z, value = read_surf_points(f)
        r, lat, lon = sh.xyz_to_latlon(x, y, z, ellipticity=C.ELLIPTICITY)
        print(f"{f}: {len(value)} points at depth {6371*(1-np.median(r)):.0f} km, "
              f"max |kernel| {np.max(np.abs(value)):.3e}")
        coeffs = sh.fit(lat, lon, value, C.LMAX)
        total += coeffs

    out = os.path.join(out_dir, f"gradient_d{depth}.ylm")
    sh.write_ylm(out, total)
    plot_map(total, f"smoothed d{depth} gradient, {len(files)} event(s), degree {C.LMAX}",
             out.replace(".ylm", ".png"))
    print(f"written {out} (rms {sh.rms(total):.3e}) and the map")
