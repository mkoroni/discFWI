"""
test_specfem_output.py - step 04 on REAL SPECFEM3D_GLOBE output (runs/prem_test).

runs/prem_test holds two stations of the PREM test on Daint (Bolivia 1994,
NEX 64, 31 min). The "observed" data are the synthetics delayed by 4 s.
Checks that step 04
  - reads SPECFEM's CMTSOLUTION and .sem.ascii files (band code, time axis),
  - skips AAK (136 deg): its precursor windows lie after the end of the record,
  - measures ANMO and writes N/E/Z adjoint files with SPECFEM's time axis,
  - puts the adjoint source only inside the window.
The measured shift is printed, not tested: with +-20 s windows and this
long-period test run it is well below 4 s (see README, "window length").
Run:  python tests/test_specfem_output.py
"""
import csv
import os
import shutil
import subprocess
import sys
import numpy as np
import obspy
from obspy.signal.rotate import rotate_ne_rt

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
RUN = os.path.join(REPO, "runs", "prem_test")
TMP = "/tmp/discfwi_test_specfem"
SHIFT = 4.0

shutil.rmtree(TMP, ignore_errors=True)
shutil.copytree(REPO, TMP, ignore=shutil.ignore_patterns(".git", "work", "runs"))
os.chdir(TMP)
sys.path.insert(0, TMP)
import config as C
from discfwi import events, specfem_io, data
from discfwi.geometry import station_geometry
from discfwi.processing import bandpass

name = "PREMTEST"
os.makedirs(f"work/events/{name}")
os.makedirs(f"work/data/{name}")
shutil.copy(os.path.join(RUN, "CMTSOLUTION"), f"work/events/{name}/CMTSOLUTION")
ev = events.read_cmtsolution(f"work/events/{name}/CMTSOLUTION")
assert ev.time == obspy.UTCDateTime(1994, 6, 9, 0, 33, 45.4), ev       # PDE 00:33:16.4 + 29 s
assert abs(ev.mw - 8.2) < 0.1, ev

rows, proc = [], obspy.Stream()
for net, sta, lat, lon, elev in [("II", "AAK", 42.6390, 74.4940, 1645.0),
                                 ("IU", "ANMO", 34.9459, -106.4572, 1720.0)]:
    t, comps, band = specfem_io.read_synthetics(RUN, net, sta)
    assert band == "MX" and abs(t[0] + 30.0) < 1e-6
    dist, baz, mid_lat, mid_lon = station_geometry(ev.lat, ev.lon, lat, lon)
    syn_T = rotate_ne_rt(comps["N"], comps["E"], baz)[1]
    t_obs = np.arange(t[0] + SHIFT, t[-1], 1.0)                   # 1 s sampling, like real data
    tr = obspy.Trace(np.interp(t_obs - SHIFT, t, syn_T))
    tr.stats.update(dict(network=net, station=sta, channel="LHT", delta=1.0, starttime=ev.time + t_obs[0]))
    proc += bandpass(tr, C.PERIOD_MIN, C.PERIOD_MAX)
    rows.append(dict(net=net, sta=sta, lat=lat, lon=lon, elev_m=elev, dist_deg=round(dist, 3),
                     baz_deg=round(baz, 3), mid_lat=round(mid_lat, 3), mid_lon=round(mid_lon, 3)))
proc.write(f"work/data/{name}/proc.mseed", format="MSEED")
data.write_station_table(f"work/data/{name}/stations.csv", rows)
specfem_io.write_stations(f"work/events/{name}/STATIONS", rows)

for phase in ("S670S", "S400S"):
    subprocess.run([sys.executable, "04_measure_and_adjoint.py", name, phase, RUN], check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    out = f"work/adjoint/{name}/{phase}"
    meas = {m["sta"]: m for m in csv.DictReader(open(f"{out}/measurements.csv"))}
    assert meas["AAK"]["reason"] == "window outside record", meas["AAK"]
    assert meas["ANMO"]["kept"] == "True", meas["ANMO"]
    assert abs(float(meas["ANMO"]["misfit"]) - 0.5 * float(meas["ANMO"]["dt"]) ** 2) < 0.05
    print(f"{phase} at ANMO: dt {meas['ANMO']['dt']} s (true {SHIFT} s), cc {meas['ANMO']['cc']}")

    t = np.loadtxt(os.path.join(RUN, "IU.ANMO.MXN.sem.ascii"))[:, 0]
    adj = {c: np.loadtxt(f"{out}/SEM/IU.ANMO.MX{c}.adj") for c in "NEZ"}
    for c in "NEZ":
        assert adj[c].shape == (len(t), 2) and np.allclose(adj[c][:, 0], t), "adjoint file length/time"
    assert not os.path.exists(f"{out}/SEM/II.AAK.MXN.adj")
    assert open(f"{out}/STATIONS_ADJOINT").read().split()[:2] == ["ANMO", "IU"]
    from discfwi.measure import predicted_arrival
    t_arr = predicted_arrival(C.PHASES[phase], ev.depth_km, float(rows[1]["dist_deg"]))
    a = np.abs(adj["N"][:, 1]) + np.abs(adj["E"][:, 1])
    inside = t[a > 1e-3 * a.max()]
    assert inside.min() >= t_arr - C.HALF_WINDOW - 0.5 and inside.max() <= t_arr + C.HALF_WINDOW + 0.5
print("SPECFEM output test passed")
