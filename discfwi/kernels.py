"""
kernels.py - boundary kernels -> smoothed gradient.

The smoothing is the projection onto spherical harmonics up to degree lmax
(least-squares fit), as in Koroni & Trampert (2021). Summing the fitted
coefficients over events gives the total gradient.
"""
import numpy as np
from . import sh
from .specfem_io import read_surf_points


def surf_to_ylm(filename, lmax=20, ellipticity=True):
    """Degree-lmax coefficients of one *_point.surf kernel file.
    ellipticity must match ELLIPTICITY of the SPECFEM run."""
    x, y, z, value = read_surf_points(filename)
    _, lat, lon = sh.xyz_to_latlon(x, y, z, ellipticity=ellipticity)
    return sh.fit(lat, lon, value, lmax)


def total_gradient(filenames, lmax=20, ellipticity=True, verbose=True):
    """Sum of the fitted kernels of several events."""
    total = np.zeros((lmax + 1) ** 2)
    for f in filenames:
        c = surf_to_ylm(f, lmax, ellipticity)
        if verbose:
            print(f"  {f}: rms {sh.rms(c):.3e}")
        total += c
    return total
