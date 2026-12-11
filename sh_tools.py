"""
sh_tools.py - spherical harmonics in the SPECFEM full_sh convention.

The full_sh model in SPECFEM3D_GLOBE (DATA/full_sphericalharmonic_model)
reads 410/660 topography as .ylm files:

    line 1 : lmax (20)
    then   : (lmax+1)**2 coefficients

Topography is in km, POSITIVE = DEEPER (a depression), and is evaluated at
GEOGRAPHIC latitude/longitude (see src/meshfem3D/model_full_sh.f90,
subroutines subtopo_sh and add_topography_sh_mantle).

Coefficient order (src/shared/ylm.f90), for l = 0 .. lmax:
    m = 0              : P_l0
    m = 1 .. l (pairs) : P_lm * cos(m*lon),  P_lm * sin(m*lon)
with P_lm = sqrt((2l+1)/(4 pi)) * sqrt((l-m)!/(l+m)!) * P_l^m(cos colat),
including the Condon-Shortley phase (-1)^m.
This is the same as the real and imaginary parts of the complex,
orthonormal Y_l^m used by scipy. test_sh_tools.py checks this against a
line-by-line copy of the Fortran routine.
"""

import numpy as np
from scipy import special

FLATTENING = 1.0 / 299.8            # SPECFEM: EARTH_FLATTENING_F
ONE_MINUS_F_SQUARED = (1.0 - FLATTENING) ** 2


# ---------------------------------------------------------------------------
# reading and writing .ylm files
# ---------------------------------------------------------------------------

def read_ylm(filename):
    """Return the coefficients of a .ylm file as a 1-D array."""
    values = open(filename).read().split()
    lmax = int(float(values[0]))
    coeffs = np.array(values[1:], dtype=float)
    if len(coeffs) != (lmax + 1) ** 2:
        raise ValueError(f"{filename}: expected {(lmax+1)**2} coefficients, found {len(coeffs)}")
    return coeffs


def write_ylm(filename, coeffs):
    """Write coefficients in the .ylm format that SPECFEM reads (5 per line)."""
    lmax = int(round(np.sqrt(len(coeffs)))) - 1
    with open(filename, "w") as f:
        f.write(f"{lmax:5d}\n")
        for i in range(0, len(coeffs), 5):
            f.write("".join(f"{c:16.7e}" for c in coeffs[i:i + 5]) + "\n")


def lmax_of(coeffs):
    return int(round(np.sqrt(len(coeffs)))) - 1


# ---------------------------------------------------------------------------
# the basis functions
# ---------------------------------------------------------------------------

def _complex_Y(l, m, colat, lon):
    """Orthonormal complex Y_l^m (with Condon-Shortley phase), scipy version-proof."""
    if hasattr(special, "sph_harm_y"):            # scipy >= 1.15
        return special.sph_harm_y(l, m, colat, lon)
    return special.sph_harm(m, l, lon, colat)     # older scipy


def ylm(lat, lon, lmax):
    """
    Basis functions at points (lat, lon in degrees).
    Returns an array of shape (npoints, (lmax+1)**2) in SPECFEM order.
    """
    lat = np.atleast_1d(np.asarray(lat, dtype=float))
    lon = np.atleast_1d(np.asarray(lon, dtype=float))
    colat = np.radians(90.0 - lat)
    lonr = np.radians(lon)
    Y = np.zeros((lat.size, (lmax + 1) ** 2))
    k = 0
    for l in range(lmax + 1):
        Y[:, k] = _complex_Y(l, 0, colat, lonr).real
        k += 1
        for m in range(1, l + 1):
            Ylm = _complex_Y(l, m, colat, lonr)
            Y[:, k] = Ylm.real
            Y[:, k + 1] = Ylm.imag
            k += 2
    return Y


def evaluate(coeffs, lat, lon):
    """Value of the expansion at (lat, lon in degrees)."""
    return ylm(lat, lon, lmax_of(coeffs)) @ coeffs


def fit(lat, lon, values, lmax=20, chunk=50000):
    """
    Least-squares fit of point values to a degree-lmax expansion.
    This is the 'projection onto spherical harmonics up to degree 20'
    used as smoothing in Koroni & Trampert (2021).
    Works in chunks so that millions of kernel points fit in memory.
    """
    n = (lmax + 1) ** 2
    AtA = np.zeros((n, n))
    Atb = np.zeros(n)
    for i in range(0, len(values), chunk):
        A = ylm(lat[i:i + chunk], lon[i:i + chunk], lmax)
        AtA += A.T @ A
        Atb += A.T @ values[i:i + chunk]
    return np.linalg.solve(AtA, Atb)


# ---------------------------------------------------------------------------
# coordinates
# ---------------------------------------------------------------------------

def xyz_to_latlon(x, y, z, ellipticity=True):
    """
    Cartesian mesh coordinates -> radius, geographic lat, lon (degrees),
    as in SPECFEM's xyz_2_rlatlon_dble. Set ellipticity to the value of
    ELLIPTICITY in the Par_file of the run that made the kernels.
    """
    r = np.sqrt(x**2 + y**2 + z**2)
    colat = np.arccos(np.clip(z / r, -1, 1))          # geocentric colatitude
    lon = np.degrees(np.arctan2(y, x))
    if ellipticity:
        colat = np.pi / 2 - np.arctan(np.cos(colat) / np.maximum(np.sin(colat), 1e-12)
                                      / ONE_MINUS_F_SQUARED)
    lat = 90.0 - np.degrees(colat)
    return r, lat, lon


def _weights(lmax):
    """Integral of each basis function squared over the sphere: 1 for m=0, 1/2 for m>0."""
    w = []
    for l in range(lmax + 1):
        w += [1.0] + [0.5] * (2 * l)
    return np.array(w)


def correlation(c1, c2):
    """Correlation of two expansions over the whole sphere (one number)."""
    w = _weights(lmax_of(c1))
    return float(np.sum(w * c1 * c2) / np.sqrt(np.sum(w * c1**2) * np.sum(w * c2**2)))


def rms(c):
    """Root-mean-square value of the expansion over the sphere."""
    return float(np.sqrt(np.sum(_weights(lmax_of(c)) * c**2) / (4 * np.pi)))


def correlation_per_degree(c1, c2):
    """Correlation per degree l, as in the figures of Koroni & Trampert (2021)."""
    lmax = lmax_of(c1)
    w = _weights(lmax)
    out, k = [], 0
    for l in range(lmax + 1):
        s = slice(k, k + 2 * l + 1)
        a, b, ww = c1[s], c2[s], w[s]
        out.append(np.sum(ww * a * b) / np.sqrt(np.sum(ww * a * a) * np.sum(ww * b * b) + 1e-300))
        k += 2 * l + 1
    return np.array(out)
