"""
adjoint.py - cross-correlation traveltime adjoint sources with pyadjoint.

Misfit = 0.5 * dt^2 per window (Koroni & Trampert 2021, eq. 1).
pyadjoint keeps adjoint sources time-reversed internally; the functions here
return them in FORWARD time, which is what SPECFEM reads.
"""
import numpy as np
import obspy
import pyadjoint
from obspy.signal.rotate import rotate_rt_ne


def _trace(values, t, t0, net, sta):
    tr = obspy.Trace(np.asarray(values, dtype=float))
    tr.stats.delta = t[1] - t[0]
    tr.stats.starttime = t0 + t[0]
    tr.stats.network, tr.stats.station, tr.stats.channel = net, sta, "MXT"
    return tr


def cc_traveltime(t, obs, syn, i1, i2, period_min, period_max, taper, t0=obspy.UTCDateTime(0),
                  net="XX", sta="XX"):
    """
    Adjoint source for the window [t[i1], t[i2-1]].
    t: time axis (s after the centroid), obs/syn: transverse displacement on t.
    taper: Hann taper fraction at EACH end of the window.
    Returns (misfit, adjoint source on t in forward time, time shift in s).
    The time shift is pyadjoint's own measurement (dt > 0: observed later);
    misfit = 0.5 * shift^2.
    """
    config = pyadjoint.get_config("cc_traveltime", min_period=period_min, max_period=period_max,
                                  taper_type="hann", taper_percentage=2 * taper,   # pyadjoint: both ends
                                  use_cc_error=False)
    window = [[t[i1] - t[0], t[i2 - 1] - t[0]]]                  # s from the first sample
    adj = pyadjoint.calculate_adjoint_source(observed=_trace(obs, t, t0, net, sta),
                                             synthetic=_trace(syn, t, t0, net, sta),
                                             config=config, windows=window)
    return adj.misfit, adj.adjoint_source[::-1], adj.window_stats[0]["tshift"]


def transverse_to_ne(adj_t, baz):
    """Adjoint source on T -> N and E (R = 0). Same rotation as used for the data."""
    return rotate_rt_ne(np.zeros_like(adj_t), adj_t, baz)
