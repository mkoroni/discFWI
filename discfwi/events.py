"""
events.py - from the GCMT catalogue to CMTSOLUTION files.

SPECFEM puts time zero of its seismograms at the CENTROID time
(PDE time + 'time shift' in the CMTSOLUTION), so the centroid is the
reference time for everything in this toolkit.
"""
import glob
import os
from collections import namedtuple
import obspy
from obspy.geodetics import locations2degrees

Event = namedtuple("Event", "name time lat lon depth_km mw")


def load_catalog(ndk_files):
    """Read one or more NDK files (a path, a glob pattern or a list)."""
    if isinstance(ndk_files, str):
        ndk_files = sorted(glob.glob(ndk_files)) or [ndk_files]
    cat = obspy.Catalog()
    for f in ndk_files:
        cat += obspy.read_events(f)
    return cat


def event_name(ev):
    """GCMT identifier, e.g. C201704282023A."""
    return str(ev.resource_id).split("/")[-2]


def summary(ev):
    """Event tuple with the centroid location and Mw."""
    o = ev.preferred_origin()
    return Event(event_name(ev), o.time, o.latitude, o.longitude, o.depth / 1000.0,
                 ev.preferred_magnitude().mag)


def select_events(catalog, start, end, mw_min, mw_max, depth_max_km,
                  max_events, min_separation_deg=0.0, always_include=()):
    """
    Choose events for the inversion.

    1. events named in always_include are taken first (if in the catalogue);
    2. the others must satisfy time, Mw and depth limits;
    3. going from the largest Mw down, an event is taken only if it is at least
       min_separation_deg from every event already taken (spreads the sources,
       and with them the bounce points, over the globe);
    4. stop at max_events.
    Returns a list of (Event, obspy event) pairs.
    """
    start, end = obspy.UTCDateTime(start), obspy.UTCDateTime(end)
    by_name = {event_name(ev): ev for ev in catalog}
    chosen = [(summary(by_name[n]), by_name[n]) for n in always_include if n in by_name]

    candidates = []
    for ev in catalog:
        e = summary(ev)
        if e.name in always_include:
            continue
        if start <= e.time <= end and mw_min <= e.mw <= mw_max and e.depth_km <= depth_max_km:
            candidates.append((e, ev))
    candidates.sort(key=lambda x: -x[0].mw)

    for e, ev in candidates:
        if len(chosen) >= max_events:
            break
        if all(locations2degrees(e.lat, e.lon, c.lat, c.lon) >= min_separation_deg for c, _ in chosen):
            chosen.append((e, ev))
    return chosen


def write_cmtsolution(ev, folder):
    """Write folder/CMTSOLUTION (the format SPECFEM reads)."""
    os.makedirs(folder, exist_ok=True)
    path = os.path.join(folder, "CMTSOLUTION")
    ev.write(path, format="CMTSOLUTION")
    return path


def read_cmtsolution(path):
    """Event tuple (centroid time, lat, lon, depth, Mw) from a CMTSOLUTION file."""
    ev = obspy.read_events(path)[0]
    return summary(ev)._replace(name=os.path.basename(os.path.dirname(os.path.abspath(path))))
