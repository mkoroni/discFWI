"""
common.py - small helpers used by several steps.
"""
import os
import numpy as np
import obspy
from obspy.geodetics import gps2dist_azimuth, locations2degrees
import config as C


def event_folder(name):
    return os.path.join(C.WORKDIR, "events", name)


def read_event(name):
    """Centroid time, lat, lon, depth (km) from the CMTSOLUTION of step 01.
    SPECFEM puts time zero of its seismograms at the centroid time
    (PDE time + 'time shift'), so we use the centroid everywhere."""
    ev = obspy.read_events(os.path.join(event_folder(name), "CMTSOLUTION"))[0]
    o = ev.preferred_origin()                    # the centroid
    return o.time, o.latitude, o.longitude, o.depth / 1000.0


def geometry(ev_lat, ev_lon, st_lat, st_lon):
    """Epicentral distance (deg), back-azimuth (deg), midpoint lat/lon (deg)."""
    dist = locations2degrees(ev_lat, ev_lon, st_lat, st_lon)
    _, az, baz = gps2dist_azimuth(ev_lat, ev_lon, st_lat, st_lon)
    mid_lat, mid_lon = midpoint(ev_lat, ev_lon, st_lat, st_lon)
    return dist, baz, mid_lat, mid_lon


def midpoint(lat1, lon1, lat2, lon2):
    """Great-circle midpoint = SS bounce point (on a sphere)."""
    p1, l1, p2, l2 = np.radians([lat1, lon1, lat2, lon2])
    v1 = np.array([np.cos(p1) * np.cos(l1), np.cos(p1) * np.sin(l1), np.sin(p1)])
    v2 = np.array([np.cos(p2) * np.cos(l2), np.cos(p2) * np.sin(l2), np.sin(p2)])
    m = v1 + v2
    m /= np.linalg.norm(m)
    return float(np.degrees(np.arcsin(m[2]))), float(np.degrees(np.arctan2(m[1], m[0])))


def bandpass(tr):
    """The same filter for data, synthetics and adjoint sources."""
    tr.detrend("demean")
    tr.detrend("linear")
    tr.taper(0.05)
    tr.filter("bandpass", freqmin=1.0 / C.PERIOD_MAX, freqmax=1.0 / C.PERIOD_MIN,
              corners=4, zerophase=True)
    return tr
