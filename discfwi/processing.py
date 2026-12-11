"""
processing.py - the filter and the window taper, identical for data,
synthetics and adjoint sources.
"""
import numpy as np


def bandpass(tr, period_min, period_max):
    """Demean, detrend, taper 5%, zero-phase 4-pole Butterworth band-pass (in place)."""
    tr.detrend("demean")
    tr.detrend("linear")
    tr.taper(0.05)
    tr.filter("bandpass", freqmin=1.0 / period_max, freqmax=1.0 / period_min,
              corners=4, zerophase=True)
    return tr


def window_taper(npts, i1, i2, taper):
    """Array of length npts: 0 outside [i1, i2), 1 inside, with a
    0.5*(1-cos) ramp over a fraction `taper` of the window at each end
    (as windoweb.m in the 2018 code)."""
    w = np.zeros(npts)
    seg = np.ones(i2 - i1)
    m = int(taper * len(seg))
    if m > 0:
        ramp = 0.5 * (1 - np.cos(np.pi * np.arange(m) / m))
        seg[:m], seg[-m:] = ramp, ramp[::-1]
    w[i1:i2] = seg
    return w
