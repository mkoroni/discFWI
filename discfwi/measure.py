"""
measure.py - predicted arrivals, windows, time shifts and quality control.

Time shift convention: dt > 0 means the OBSERVED phase arrives LATER than the synthetic.
"""
import numpy as np
from obspy.taup import TauPyModel
from .processing import window_taper

_models = {}


def taup(model="prem"):
    if model not in _models:
        _models[model] = TauPyModel(model)
    return _models[model]


def predicted_arrival(phase, depth_km, dist_deg, model="prem"):
    """First arrival time (s after the origin) of `phase` (TauP name, e.g. 'S^670S'), or None."""
    arr = taup(model).get_travel_times(source_depth_in_km=depth_km, distance_in_degree=dist_deg,
                                       phase_list=[phase])
    return arr[0].time if arr else None


def first_arrival(depth_km, dist_deg, model="prem"):
    """Earliest P-type arrival; the noise window ends before it."""
    arr = taup(model).get_travel_times(source_depth_in_km=depth_km, distance_in_degree=dist_deg,
                                       phase_list=["P", "Pdiff", "PKP", "PKIKP", "PKiKP"])
    return min(a.time for a in arr)


def cc_and_shift(obs, syn, dt):
    """Normalised cross-correlation maximum and time shift (s), obs relative to syn."""
    c = np.correlate(obs, syn, mode="full") / np.sqrt(np.sum(obs**2) * np.sum(syn**2))
    k = int(np.argmax(c))
    return float(c[k]), (k - (len(syn) - 1)) * dt


def measure(t, obs, syn, t_arrival, t_first, half_window, taper):
    """
    Measure one window. t, obs, syn on the same time axis (s after the centroid).
    Returns dict: i1, i2 (window indices), dt, cc, snr.
    Noise = observed rms between 250 and 20 s before the first arrival.
    """
    i1, i2 = np.searchsorted(t, [t_arrival - half_window, t_arrival + half_window])
    w = window_taper(len(t), i1, i2, taper)
    cc, shift = cc_and_shift((obs * w)[i1:i2], (syn * w)[i1:i2], t[1] - t[0])
    noise = obs[(t > t_first - 250) & (t < t_first - 20)]
    snr = np.sqrt(np.mean(obs[i1:i2] ** 2)) / max(np.sqrt(np.mean(noise ** 2)) if noise.size else 0, 1e-30)
    return dict(i1=int(i1), i2=int(i2), dt=float(shift), cc=float(cc), snr=float(snr))


def quality(m, cc_min, dt_max, snr_min):
    """'' if the measurement is good, otherwise the reason for rejecting it."""
    if m["cc"] < cc_min:
        return "low cc"
    if abs(m["dt"]) > dt_max:
        return "large shift"
    if m["snr"] < snr_min:
        return "low snr"
    return ""
