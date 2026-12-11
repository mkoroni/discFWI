"""
03_process_data.py - clean the observed data and write the SPECFEM STATIONS file.

For every station: remove instrument response (displacement, m), rotate to
Z/N/E and then to Z/R/T, band-pass PERIOD_MIN-PERIOD_MAX s, resample to DATA_DT.

Input : work/data/<EVENT>/raw, stations   (step 02)
Output: work/data/<EVENT>/proc.mseed      Z, R, T traces of all stations
        work/data/<EVENT>/stations.csv    coordinates, distance, back-azimuth, bounce point
        work/events/<EVENT>/STATIONS      ready to copy to SPECFEM DATA/

Run   : python 03_process_data.py
"""
import os
import glob
import csv
import numpy as np
import obspy
import config as C
from common import read_event, geometry, bandpass, event_folder

PRE_FILT = (1 / 500.0, 1 / 350.0, 1 / 15.0, 1 / 10.0)   # Hz, tapers the response removal


def process_station(st, inv, t0, baz):
    """One station (all its channels) -> Stream with Z, R, T on a common time grid."""
    st.merge(fill_value=None)
    st.detrend("linear")
    st.taper(0.05)
    st.remove_response(inventory=inv, output="DISP", pre_filt=PRE_FILT)
    st.rotate("->ZNE", inventory=inv)                       # handles 1/2 components
    for tr in st:
        bandpass(tr)
    # common time grid: samples at t0 + k * DATA_DT
    start = max(tr.stats.starttime for tr in st)
    end = min(tr.stats.endtime for tr in st)
    k0 = np.ceil((start - t0) / C.DATA_DT)
    npts = int(np.floor((end - (t0 + k0 * C.DATA_DT)) / C.DATA_DT))
    for tr in st:
        tr.interpolate(sampling_rate=1.0 / C.DATA_DT, starttime=t0 + k0 * C.DATA_DT, npts=npts)
    st.rotate("NE->RT", back_azimuth=baz)
    return st


for evdir in sorted(glob.glob(os.path.join(C.WORKDIR, "data", "*"))):
    name = os.path.basename(evdir)
    t0, ev_lat, ev_lon, ev_depth = read_event(name)
    raw = obspy.read(os.path.join(evdir, "raw", "*.mseed"))
    inv = obspy.Inventory()
    for f in glob.glob(os.path.join(evdir, "stations", "*.xml")):
        inv += obspy.read_inventory(f)

    out = obspy.Stream()
    rows = []
    skipped = {}
    seen = set()
    for net_sta in sorted({(tr.stats.network, tr.stats.station) for tr in raw}):
        if net_sta in seen:
            continue
        net, sta = net_sta
        st = raw.select(network=net, station=sta)
        # keep one location code and one band only (the first in priority order)
        loc = sorted({tr.stats.location for tr in st})[0]
        st = st.select(location=loc)
        band = sorted({tr.stats.channel[:2] for tr in st})[0]
        st = st.select(channel=band + "?").copy()
        try:
            coords = inv.get_coordinates(st[0].id, st[0].stats.starttime)
            dist, baz, mid_lat, mid_lon = geometry(ev_lat, ev_lon, coords["latitude"], coords["longitude"])
            st = process_station(st, inv, t0, baz)
            if len(st.select(component="T")) != 1:
                raise ValueError("no transverse component")
        except Exception as e:
            reason = type(e).__name__
            skipped[reason] = skipped.get(reason, 0) + 1
            continue
        seen.add(net_sta)
        out += st
        rows.append([net, sta, coords["latitude"], coords["longitude"], coords["elevation"],
                     round(dist, 3), round(baz, 3), round(mid_lat, 3), round(mid_lon, 3)])

    out.write(os.path.join(evdir, "proc.mseed"), format="MSEED")
    with open(os.path.join(evdir, "stations.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["net", "sta", "lat", "lon", "elev_m", "dist_deg", "baz_deg", "mid_lat", "mid_lon"])
        w.writerows(rows)
    # SPECFEM STATIONS file:  STA NET LAT LON ELEVATION BURIAL
    with open(os.path.join(event_folder(name), "STATIONS"), "w") as f:
        for net, sta, lat, lon, elev, *_ in rows:
            f.write(f"{sta:<8s} {net:<4s} {lat:10.4f} {lon:10.4f} {elev:8.1f} 0.0\n")

    print(f"{name}: {len(rows)} stations processed, skipped {skipped}")
