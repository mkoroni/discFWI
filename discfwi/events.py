"""
events.py - from the GCMT catalogue to CMTSOLUTION files.

SPECFEM puts time zero of its seismograms at the CENTROID time
(PDE time + 'time shift' in the CMTSOLUTION), so the centroid is the
reference time for everything in this toolkit.
"""
import glob
import os
import re
from collections import namedtuple
import numpy as np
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


def can_reach_region(e, region, dist_min, dist_max):
    """True if some station at dist_min-dist_max from event e can have its SS
    bounce point (half-way) inside region = (lat, lon, radius)."""
    if region is None:
        return True
    d = locations2degrees(e.lat, e.lon, region[0], region[1])
    return dist_min / 2 - region[2] <= d <= dist_max / 2 + region[2]


def select_events(catalog, start, end, mw_min, mw_max, depth_max_km,
                  max_events, min_separation_deg=0.0, always_include=(),
                  region=None, dist_min=110.0, dist_max=160.0):
    """
    Choose events for the inversion.

    1. events named in always_include are taken first (if in the catalogue);
    2. the others must satisfy time, Mw and depth limits, and, if a region is
       given, lie at the right distance for SS to bounce inside it;
    3. going from the largest Mw down, an event is taken only if it is at least
       min_separation_deg from every event already taken (spreads the sources);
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
        if (start <= e.time <= end and mw_min <= e.mw <= mw_max and e.depth_km <= depth_max_km
                and can_reach_region(e, region, dist_min, dist_max)):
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
    """
    Event tuple from a CMTSOLUTION file, read the way SPECFEM reads it
    (src/specfem3D/get_cmt.f90):
      line 1    : the first six numbers are year, month, day, hour, minute, second
                  (the data-source label before them can be 'PDE', ' PDE', 'PDEQ', ...)
      other lines: 'label: value'
    time = PDE time + time shift = centroid time = time 0 of the synthetics.
    Mw from the moment tensor (dyne-cm), Mw = 2/3 (log10(M0) - 16.1), as GCMT.
    The event name is the name of the folder the file is in.
    """
    lines = open(path).read().splitlines()
    yr, mo, da, ho, mi, sec = re.findall(r"\d+\.?\d*", lines[0])[:6]
    pde = obspy.UTCDateTime(int(yr), int(mo), int(da), int(ho), int(mi)) + float(sec)
    v = {l.split(":")[0].strip(): float(l.split(":")[1]) for l in lines[1:] if ":" in l
         and l.split(":")[0].strip() != "event name"}
    m = [v["Mrr"], v["Mtt"], v["Mpp"], v["Mrt"], v["Mrp"], v["Mtp"]]
    m0 = np.sqrt(0.5 * (m[0]**2 + m[1]**2 + m[2]**2) + m[3]**2 + m[4]**2 + m[5]**2)
    return Event(os.path.basename(os.path.dirname(os.path.abspath(path))), pde + v["time shift"],
                 v["latitude"], v["longitude"], v["depth"], float(2.0 / 3.0 * (np.log10(m0) - 16.1)))
