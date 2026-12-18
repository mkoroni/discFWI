"""
synthetics.py - SPECFEM synthetics processed exactly like the data (step 03),
so that they can go through the same stacking code (stacks.py).

Data (data.process_station):   response removed, band-passed (PERIOD_MIN-PERIOD_MAX),
                               sampled at origin + k*DATA_DT, rotated N, E -> R, T.
Synthetics (here):             already displacement in m, no response; then the same
                               band-pass, sampling and rotation.
Time 0 of SPECFEM output is the centroid time, as for events.read_cmtsolution.
The result is written like the data: proc.mseed (Z, R, T) and stations.csv.
"""
import os
import numpy as np
import obspy
from . import data, specfem_io
from .processing import bandpass


def process_synthetics(output_dir, event, rows, period_min, period_max, dt):
    """Synthetics of one event, for the stations in `rows` (rows of the data's
    stations.csv). Returns a Stream (Z, R, T per station) and the rows found."""
    out, found = obspy.Stream(), []
    for r in rows:
        s = specfem_io.read_synthetics(output_dir, r["net"], r["sta"])
        if s is None:
            continue
        t, comps, band = s
        st = obspy.Stream()
        for c in "ZNE":
            tr = obspy.Trace(np.asarray(comps[c], dtype=float))
            tr.stats.network, tr.stats.station, tr.stats.channel = r["net"], r["sta"], band + c
            tr.stats.delta = (t[-1] - t[0]) / (len(t) - 1)     # the time column is rounded
            tr.stats.starttime = event.time + t[0]
            st += bandpass(tr, period_min, period_max)
        # same time axis as the data: origin + k*dt
        start = max(tr.stats.starttime for tr in st)
        end = min(tr.stats.endtime for tr in st)
        k0 = np.ceil((start - event.time) / dt)
        npts = int(np.floor((end - (event.time + k0 * dt)) / dt))
        for tr in st:
            tr.interpolate(sampling_rate=1.0 / dt, starttime=event.time + k0 * dt, npts=npts)
        st.rotate("NE->RT", back_azimuth=r["baz_deg"])
        out += st
        found.append(r)
    return out, found


def write_like_data(st, rows, data_dir):
    """proc.mseed and stations.csv in data_dir, as step 03 writes them for data."""
    os.makedirs(data_dir, exist_ok=True)
    if len(st):
        st.write(os.path.join(data_dir, "proc.mseed"), format="MSEED")
    data.write_station_table(os.path.join(data_dir, "stations.csv"), rows)
