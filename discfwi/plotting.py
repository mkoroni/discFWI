"""
plotting.py - simple maps (matplotlib only; coastlines are drawn if cartopy is installed).
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from . import sh


def wrap(lon, central_lon=0.0):
    """Longitudes moved into [central_lon - 180, central_lon + 180)."""
    return (np.asarray(lon, dtype=float) - central_lon + 180.0) % 360.0 - 180.0 + central_lon


def _axes(central_lon=0.0):
    """Map axes centred on central_lon. With cartopy: Robinson with coastlines
    (pass **kw to plot calls). Without: plain lon/lat axes; wrap() the longitudes."""
    try:
        import cartopy.crs as ccrs
        fig = plt.figure(figsize=(9, 4.5))
        ax = plt.axes(projection=ccrs.Robinson(central_longitude=central_lon))
        ax.set_global()
        ax.coastlines(linewidth=0.5)
        return fig, ax, dict(transform=ccrs.PlateCarree())
    except ImportError:
        fig, ax = plt.subplots(figsize=(9, 4.5))
        ax.set_xlim(central_lon - 180, central_lon + 180); ax.set_ylim(-90, 90)
        ax.set_xlabel("longitude"); ax.set_ylabel("latitude")
        return fig, ax, {}


def map_points(lon, lat, values, title, filename, vmax=None, label="", central_lon=0.0):
    """Coloured dots, e.g. time shifts at bounce points."""
    fig, ax, kw = _axes(central_lon)
    vmax = vmax or np.max(np.abs(values))
    sc = ax.scatter(wrap(lon, central_lon), lat, c=values, cmap="RdBu_r", vmin=-vmax, vmax=vmax, s=25, **kw)
    plt.colorbar(sc, ax=ax, label=label, shrink=0.8)
    ax.set_title(title)
    fig.savefig(filename, dpi=150, bbox_inches="tight")
    plt.close(fig)


def map_ylm(coeffs, title, filename, label=""):
    """Map of a spherical-harmonic expansion (e.g. a gradient or a topography model)."""
    lat = np.arange(-89.5, 90, 1.0)
    lon = np.arange(-180, 180.5, 1.0)
    LON, LAT = np.meshgrid(lon, lat)
    val = sh.evaluate(coeffs, LAT.ravel(), LON.ravel()).reshape(LAT.shape)
    vmax = np.max(np.abs(val))
    fig, ax, kw = _axes()
    im = ax.pcolormesh(LON, LAT, val, cmap="RdBu_r", vmin=-vmax, vmax=vmax, shading="auto", **kw)
    plt.colorbar(im, ax=ax, label=label, shrink=0.8)
    ax.set_title(title)
    fig.savefig(filename, dpi=150, bbox_inches="tight")
    plt.close(fig)
