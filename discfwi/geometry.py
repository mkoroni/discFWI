"""
geometry.py - source-receiver geometry on a sphere.
"""
import numpy as np
from obspy.geodetics import gps2dist_azimuth, locations2degrees


def distance_and_backazimuth(ev_lat, ev_lon, st_lat, st_lon):
    """Epicentral distance (deg) and back-azimuth (deg, station -> event)."""
    dist = locations2degrees(ev_lat, ev_lon, st_lat, st_lon)
    _, _, baz = gps2dist_azimuth(ev_lat, ev_lon, st_lat, st_lon)
    return dist, baz


def midpoint(lat1, lon1, lat2, lon2):
    """Great-circle midpoint: the SS bounce point."""
    p1, l1, p2, l2 = np.radians([lat1, lon1, lat2, lon2])
    v1 = np.array([np.cos(p1) * np.cos(l1), np.cos(p1) * np.sin(l1), np.sin(p1)])
    v2 = np.array([np.cos(p2) * np.cos(l2), np.cos(p2) * np.sin(l2), np.sin(p2)])
    m = (v1 + v2) / np.linalg.norm(v1 + v2)
    return float(np.degrees(np.arcsin(m[2]))), float(np.degrees(np.arctan2(m[1], m[0])))


def destination(lat, lon, azimuth, dist):
    """Point at distance dist (deg) along azimuth (deg) from (lat, lon)."""
    p1, l1, a, d = np.radians([lat, lon, azimuth, dist])
    p2 = np.arcsin(np.sin(p1) * np.cos(d) + np.cos(p1) * np.sin(d) * np.cos(a))
    l2 = l1 + np.arctan2(np.sin(a) * np.sin(d) * np.cos(p1), np.cos(d) - np.sin(p1) * np.sin(p2))
    return float(np.degrees(p2)), float((np.degrees(l2) + 180) % 360 - 180)


def distance(lat1, lon1, lat2, lon2):
    """Great-circle distance in degrees."""
    return locations2degrees(lat1, lon1, lat2, lon2)


def in_region(lat, lon, region):
    """True if (lat, lon) lies in region = (centre_lat, centre_lon, radius_deg).
    region None means everywhere."""
    if region is None:
        return True
    return locations2degrees(lat, lon, region[0], region[1]) <= region[2]


def station_geometry(ev_lat, ev_lon, st_lat, st_lon):
    """Distance, back-azimuth and bounce point in one call."""
    dist, baz = distance_and_backazimuth(ev_lat, ev_lon, st_lat, st_lon)
    mid_lat, mid_lon = midpoint(ev_lat, ev_lon, st_lat, st_lon)
    return dist, baz, mid_lat, mid_lon
