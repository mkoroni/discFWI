"""
specfem_io.py - files that SPECFEM3D_GLOBE reads or writes.

Checked in the SPECFEM3D_GLOBE source (devel, Dec 2026):
  STATIONS            STA NET LAT LON ELEVATION BURIAL       (DATA/)
  seismograms         NET.STA.<band><N|E|Z>.sem.ascii, columns: time, displacement;
                      time 0 = centroid time                  (OUTPUT_FILES/)
  adjoint sources     NET.STA.<band><N|E|Z>.adj, two columns, as many lines as
                      the forward seismograms; the time column is ignored  (SEM/)
  STATIONS_ADJOINT    same format as STATIONS, only stations with adjoint sources
  *_point.surf        from xcombine_surf_data: int32 npoints, then float32 x, y, z, value
"""
import glob
import os
import numpy as np


def write_stations(path, rows):
    """rows: dicts with net, sta, lat, lon, elev_m."""
    with open(path, "w") as f:
        for r in rows:
            f.write(f"{r['sta']:<8s} {r['net']:<4s} {r['lat']:10.4f} {r['lon']:10.4f} {r['elev_m']:8.1f} 0.0\n")


def read_synthetics(output_dir, net, sta):
    """(t, {'N','E','Z': displacement}, band) for one station, or None if missing.
    The band code (e.g. 'MX') comes from the file names (SPECFEM sets it from DT)."""
    files = glob.glob(os.path.join(output_dir, f"{net}.{sta}.??N.sem.ascii"))
    if not files:
        return None
    band = os.path.basename(files[0]).split(".")[2][:2]
    comps = {}
    for c in "NEZ":
        d = np.loadtxt(os.path.join(output_dir, f"{net}.{sta}.{band}{c}.sem.ascii"))
        t, comps[c] = d[:, 0], d[:, 1]
    return t, comps, band


def write_adjoint_sources(sem_dir, net, sta, band, t, adj_n, adj_e, adj_z=None):
    """Write the three files SPECFEM needs for one station (Z may be zero)."""
    os.makedirs(sem_dir, exist_ok=True)
    if adj_z is None:
        adj_z = np.zeros_like(adj_n)
    for c, v in (("N", adj_n), ("E", adj_e), ("Z", adj_z)):
        np.savetxt(os.path.join(sem_dir, f"{net}.{sta}.{band}{c}.adj"),
                   np.column_stack([t, v]), fmt="%.6f %.8e")


def read_surf_points(filename):
    """x, y, z (Earth radius = 1) and kernel value of every point of a *_point.surf file."""
    n = int(np.fromfile(filename, dtype="<i4", count=1)[0])
    d = np.fromfile(filename, dtype="<f4", offset=4).reshape(-1, 4).astype(float)
    if d.shape[0] != n:
        raise ValueError(f"{filename}: header says {n} points, file has {d.shape[0]}")
    return d[:, 0], d[:, 1], d[:, 2], d[:, 3]
