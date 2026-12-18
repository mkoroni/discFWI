"""
data.py - download and process observed seismograms.
"""
import csv
import glob
import os
import numpy as np
import obspy
from .geometry import station_geometry, midpoint, in_region
from .processing import bandpass

PRE_FILT = (1 / 500.0, 1 / 350.0, 1 / 15.0, 1 / 10.0)   # Hz, taper for the response removal


def bounce_point_domain(event, dist_min, dist_max, region):
    """ObsPy download domain: stations dist_min-dist_max deg from the event
    whose SS bounce point (half-way) lies in region; region None = all."""
    from obspy.clients.fdsn.mass_downloader import CircularDomain

    class BouncePointDomain(CircularDomain):
        def is_in_domain(self, latitude, longitude):
            return in_region(*midpoint(event.lat, event.lon, latitude, longitude), region)

    cls = CircularDomain if region is None else BouncePointDomain
    return cls(latitude=event.lat, longitude=event.lon, minradius=dist_min, maxradius=dist_max)


def download(event, out_dir, dist_min, dist_max, record_minutes, channels, providers=None, region=None):
    """Stations dist_min-dist_max deg from the event (and, if region is given,
    with the SS bounce point inside it); mseed to out_dir/raw, StationXML to
    out_dir/stations. Uses ObsPy's MassDownloader."""
    from obspy.clients.fdsn.mass_downloader import Restrictions, MassDownloader
    domain = bounce_point_domain(event, dist_min, dist_max, region)
    restrictions = Restrictions(
        starttime=event.time - 300,                  # 5 min of noise before the event
        endtime=event.time + record_minutes * 60,
        reject_channels_with_gaps=True,
        minimum_length=0.95,
        channel_priorities=channels,
        location_priorities=["", "00", "10", "01", "20"],
        minimum_interstation_distance_in_m=0,
    )
    MassDownloader(providers=providers, configure_logging=False).download(   # no INFO spam
        domain, restrictions,
        mseed_storage=os.path.join(out_dir, "raw"),
        stationxml_storage=os.path.join(out_dir, "stations"))


def process_station(st, inv, t0, baz, period_min, period_max, dt):
    """One station -> Stream with Z, R, T: displacement (m), band-passed,
    sampled at t0 + k*dt."""
    st.merge(fill_value=None)
    st.detrend("linear")
    st.taper(0.05)
    st.remove_response(inventory=inv, output="DISP", pre_filt=PRE_FILT)
    st.rotate("->ZNE", inventory=inv)              # handles 1/2 components
    for tr in st:
        bandpass(tr, period_min, period_max)
    start = max(tr.stats.starttime for tr in st)
    end = min(tr.stats.endtime for tr in st)
    k0 = np.ceil((start - t0) / dt)
    npts = int(np.floor((end - (t0 + k0 * dt)) / dt))
    for tr in st:
        tr.interpolate(sampling_rate=1.0 / dt, starttime=t0 + k0 * dt, npts=npts)
    st.rotate("NE->RT", back_azimuth=baz)
    return st


def process_event(event, data_dir, period_min, period_max, dt, region=None):
    """
    Process every station in data_dir/raw (one location code and band each);
    with a region, only stations whose SS bounce point lies inside it.
    Writes data_dir/proc.mseed and data_dir/stations.csv.
    Returns the station rows and a dict {reason: count} of skipped stations.
    """
    raw = obspy.read(os.path.join(data_dir, "raw", "*.mseed"))
    inv = obspy.Inventory()
    for f in glob.glob(os.path.join(data_dir, "stations", "*.xml")):
        inv += obspy.read_inventory(f)

    out, rows, skipped = obspy.Stream(), [], {}
    for net, sta in sorted({(tr.stats.network, tr.stats.station) for tr in raw}):
        st = raw.select(network=net, station=sta)
        loc = sorted({tr.stats.location for tr in st})[0]
        st = st.select(location=loc)
        band = sorted({tr.stats.channel[:2] for tr in st})[0]
        st = st.select(channel=band + "?").copy()
        try:
            c = inv.get_coordinates(st[0].id, st[0].stats.starttime)
            dist, baz, mid_lat, mid_lon = station_geometry(event.lat, event.lon, c["latitude"], c["longitude"])
            if not in_region(mid_lat, mid_lon, region):
                raise LookupError("bounce point outside region")
            st = process_station(st, inv, event.time, baz, period_min, period_max, dt)
            if len(st.select(component="T")) != 1:
                raise ValueError("no transverse component")
            if not all(np.all(np.isfinite(tr.data)) for tr in st):
                raise ValueError("bad samples (NaN)")
        except Exception as e:
            skipped[type(e).__name__] = skipped.get(type(e).__name__, 0) + 1
            continue
        out += st
        rows.append(dict(net=net, sta=sta, lat=c["latitude"], lon=c["longitude"], elev_m=c["elevation"],
                         dist_deg=round(dist, 3), baz_deg=round(baz, 3),
                         mid_lat=round(mid_lat, 3), mid_lon=round(mid_lon, 3)))

    if len(out):
        out.write(os.path.join(data_dir, "proc.mseed"), format="MSEED")
    write_station_table(os.path.join(data_dir, "stations.csv"), rows)
    return rows, skipped


def write_station_table(path, rows):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["net", "sta", "lat", "lon", "elev_m",
                                          "dist_deg", "baz_deg", "mid_lat", "mid_lon"])
        w.writeheader()
        w.writerows(rows)


def read_station_table(path):
    """Rows of stations.csv with numbers converted to float."""
    rows = list(csv.DictReader(open(path)))
    for r in rows:
        for k in ("lat", "lon", "elev_m", "dist_deg", "baz_deg", "mid_lat", "mid_lon"):
            r[k] = float(r[k])
    return rows
