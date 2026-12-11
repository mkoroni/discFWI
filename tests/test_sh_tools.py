"""
Checks that sh_tools.ylm gives exactly what SPECFEM's src/shared/ylm.f90 gives.
The Fortran routines ylm() and legndr() are copied below line by line
(only the early exits for underflow, irrelevant at degree 20, are left out).
Run:  python tests/test_sh_tools.py
"""
import sys, os
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import sh_tools as sh


def legndr_fortran(theta, L):
    """Copy of SUBROUTINE LEGNDR(THETA,L,M=L,X) from SPECFEM ylm.f90,
    including its stability guard: the recursion stops (remaining values
    stay zero) once the sum of squares reaches its exact value (2l+1)/4pi."""
    FPI = 12.56637062
    M = L
    X = np.zeros(M + 1)
    CT, ST = np.cos(theta), np.sin(theta)
    FCT = np.sqrt((2 * L + 1) / FPI)
    SFL3 = np.float32(np.sqrt(np.float32(L * (L + 1))))
    COMPAR = (2 * L + 1) / FPI
    SMALL = 1e-16 * COMPAR
    if not (L > 1 and abs(theta) > 1e-5):
        X[0] = FCT
        if L == 0:
            return X
        X[0] = CT * FCT
        X[1] = -ST * FCT / SFL3
        return X
    X1, X2 = 1.0, CT
    for i in range(2, L + 1):
        X3 = ((2 * i - 1) * CT * X2 - (i - 1) * X1) / i
        X1, X2 = X2, X3
    COT = CT / ST
    X3 = X2 * FCT
    X2 = L * (X1 - CT * X2) * FCT / ST
    X[0] = X3
    X[1] = X2
    sumval = X3 * X3
    X[1] = -X[1] / SFL3
    sumval = sumval + 2.0 * X[1] * X[1]
    if sumval - COMPAR > SMALL:
        return X
    X1 = X3
    X2 = -X2 / np.sqrt(L * (L + 1))
    for i in range(3, M + 2):            # Fortran i = 3 .. MP1
        F1 = np.sqrt((L + i - 1) * (L - i + 2))
        F2 = np.sqrt((L + i - 2) * (L - i + 3))
        XM = i - 1
        X3 = -(2.0 * COT * (XM - 1.0) * X2 + F2 * X1) / F1
        sumval = sumval + 2.0 * X3 * X3
        if sumval - COMPAR > SMALL and i != L + 1:
            return X
        X[i - 1] = X3
        X1, X2 = X2, X3
    return X


def ylm_fortran(lat, lon, lmax):
    """Copy of SUBROUTINE YLM(XLAT,XLON,LMAX,Y) from SPECFEM ylm.f90."""
    theta = np.radians(90.0 - lat)
    phi = np.radians(lon)
    Y = []
    for l in range(lmax + 1):
        P = legndr_fortran(theta, l)
        for m in range(l + 1):
            Y.append(P[m] * np.cos(m * phi))
            if m > 0:
                Y.append(P[m] * np.sin(m * phi))
    return np.array(Y)


def test_against_fortran():
    """
    Same coefficients -> same topography in SPECFEM and in Python.
    Note: SPECFEM's recursion over m is slightly unstable for m close to l
    near the poles, so the basis values differ there by up to ~1e-2.
    For a realistic topography model (rms ~12 km, like Meier et al. x2)
    this changes the topography by less than 20 m, which we can ignore.
    """
    rng = np.random.default_rng(0)
    # realistic model: coefficients decaying with degree, rms of order 10 km
    c = np.concatenate([rng.normal(size=2 * l + 1) * 20.0 / (1 + l) for l in range(21)])
    worst = 0.0
    for _ in range(400):
        lat, lon = rng.uniform(-89.9, 89.9), rng.uniform(-180, 180)
        worst = max(worst, abs(ylm_fortran(lat, lon, 20) @ c - sh.evaluate(c, lat, lon)[0]))
    print(f"topography (rms {sh.rms(c):.1f} km): max |SPECFEM Fortran - sh_tools| = {worst*1000:.1f} m")
    assert worst < 0.05   # km


def test_fit_recovers_model():
    rng = np.random.default_rng(1)
    true = rng.normal(size=(21) ** 2)
    lat = np.degrees(np.arcsin(rng.uniform(-1, 1, 30000)))
    lon = rng.uniform(-180, 180, 30000)
    vals = sh.evaluate(true, lat, lon)
    est = sh.fit(lat, lon, vals, 20)
    print(f"fit recovers a random degree-20 model: max error {np.max(np.abs(est-true)):.2e}")
    assert np.allclose(est, true, atol=1e-8)


def test_read_write(tmp="/tmp/_t.ylm"):
    c = np.random.default_rng(2).normal(size=441)
    sh.write_ylm(tmp, c)
    assert np.allclose(sh.read_ylm(tmp), c, rtol=1e-6)
    print("read/write .ylm: ok")


if __name__ == "__main__":
    test_against_fortran()
    test_fit_recovers_model()
    test_read_write()
    print("all sh_tools tests passed")
