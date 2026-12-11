"""
test_pipeline.py - toy test of steps 01 and 04 without internet and without SPECFEM.

Builds a fake event (from ObsPy's GCMT test file), three fake stations, fake
SPECFEM synthetics (a pulse at the PREM S670S time) and fake observed data
(the same pulse arriving 3 s later). Step 04 must then find dt = +3 s at every
station, misfit = 3 * 0.5 * 3^2 = 13.5 s^2, and write adjoint files that SPECFEM
can read (N/E/Z, same number of lines as the synthetics).

Run:  python tests/test_pipeline.py      (takes ~10 s)
"""
import os
import sys
import shutil
import subprocess
import numpy as np
import obspy
from obspy.taup import TauPyModel
from obspy.signal.rotate import rotate_rt_ne, rotate_ne_rt

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
TMP = "/tmp/discfwi_test"
SHIFT = 3.0


def destination(lat, lon, azimuth, dist):
    """Point at distance dist (deg) and azimuth (deg) from (lat, lon), on a sphere."""
    p1, l1, a, d = np.radians([lat, lon, azimuth, dist])
    p2 = np.arcsin(np.sin(p1) * np.cos(d) + np.cos(p1) * np.sin(d) * np.cos(a))
    l2 = l1 + np.arctan2(np.sin(a) * np.sin(d) * np.cos(p1), np.cos(d) - np.sin(p1) * np.sin(p2))
    return np.degrees(p2), (np.degrees(l2) + 180) % 360 - 180


def pulse(t, tc, period=25.0):
    x = (t - tc) / (period / 4)
    return -x * np.exp(-x**2)


# ---------------------------------------------------------------- set up a copy of the repo
shutil.rmtree(TMP, ignore_errors=True)
shutil.copytree(REPO, TMP, ignore=shutil.ignore_patterns(".git", "work"))
os.chdir(TMP)
ndk = os.path.join(os.path.dirname(obspy.__file__), "io", "ndk", "tests", "data", "multiple_events.ndk")
cfg = open("config.py").read()
cfg = cfg.replace('GCMT_NDK = "gcmt/catalog.ndk"', f'GCMT_NDK = "{ndk}"')
cfg = cfg.replace('START_TIME = "2010-01-01"', 'START_TIME = "2000-01-01"')
cfg = cfg.replace("MW_MIN = 6.5", "MW_MIN = 4.0").replace("DEPTH_MAX_KM = 75.0", "DEPTH_MAX_KM = 700.0")
cfg = cfg.replace("MAX_EVENTS = 20", "MAX_EVENTS = 1")
open("config.py", "w").write(cfg)
sys.path.insert(0, TMP)
import config as C
from common import read_event, geometry, bandpass

# ---------------------------------------------------------------- step 01
subprocess.run([sys.executable, "01_select_events.py"], check=True)
event = sorted(os.listdir("work/events"))[0] if os.path.isdir("work/events") else None
event = [d for d in os.listdir("work/events") if os.path.isdir(f"work/events/{d}")][0]
t0, ev_lat, ev_lon, ev_depth = read_event(event)
print(f"event {event}: centroid {t0}, depth {ev_depth:.0f} km")

# ---------------------------------------------------------------- fake stations, data, synthetics
prem = TauPyModel("prem")
data_dir = f"work/data/{event}"
specfem_out = "work/fake_OUTPUT_FILES"
os.makedirs(data_dir, exist_ok=True)
os.makedirs(specfem_out, exist_ok=True)
t = np.arange(-10.0, 2700.0, 0.2)                        # SPECFEM time axis (s after centroid)
proc = obspy.Stream()
rows, stations_lines = [], []
rng = np.random.default_rng(0)
for i, (az, dist) in enumerate([(30, 120.0), (60, 135.0), (90, 150.0)]):
    net, sta = "XX", f"S{i:02d}"
    lat, lon = destination(ev_lat, ev_lon, az, dist)
    d, baz, mlat, mlon = geometry(ev_lat, ev_lon, lat, lon)
    t670 = prem.get_travel_times(ev_depth, d, ["S^670S"])[0].time
    tss = prem.get_travel_times(ev_depth, d, ["SS"])[0].time
    # synthetics: transverse only -> N, E
    syn_T = pulse(t, t670) * 1e-6 + pulse(t, tss) * 2e-5
    n, e = rotate_rt_ne(np.zeros_like(syn_T), syn_T, baz)
    for c, v in (("N", n), ("E", e), ("Z", np.zeros_like(t))):
        np.savetxt(f"{specfem_out}/{net}.{sta}.MX{c}.sem.ascii", np.column_stack([t, v]))
    # observed: same, 3 s later, small noise, 1 s sampling, starting 300 s before the centroid
    to = np.arange(-300.0, 3500.0, 1.0)
    obs = pulse(to, t670 + SHIFT) * 1e-6 + pulse(to, tss + SHIFT) * 2e-5 + rng.normal(0, 2e-9, to.size)
    tr = obspy.Trace(obs)
    tr.stats.update(dict(network=net, station=sta, channel="LHT", delta=1.0, starttime=t0 - 300))
    proc += bandpass(tr)
    rows.append([net, sta, lat, lon, 0.0, round(d, 3), round(baz, 3), round(mlat, 3), round(mlon, 3)])
    stations_lines.append(f"{sta:<8s} {net:<4s} {lat:10.4f} {lon:10.4f} {0.0:8.1f} 0.0")

proc.write(f"{data_dir}/proc.mseed", format="MSEED")
with open(f"{data_dir}/stations.csv", "w") as f:
    f.write("net,sta,lat,lon,elev_m,dist_deg,baz_deg,mid_lat,mid_lon\n")
    for r in rows:
        f.write(",".join(str(x) for x in r) + "\n")
open(f"work/events/{event}/STATIONS", "w").write("\n".join(stations_lines) + "\n")

# ---------------------------------------------------------------- step 04
subprocess.run([sys.executable, "04_measure_and_adjoint.py", event, "S670S", specfem_out], check=True)

# ---------------------------------------------------------------- checks
import csv
out = f"work/adjoint/{event}/S670S"
meas = list(csv.DictReader(open(f"{out}/measurements.csv")))
for m in meas:
    print(f"  {m['sta']}: dt {m['dt']} s, cc {m['cc']}, snr {m['snr']}, misfit {m['misfit']}, kept {m['kept']}")
    assert m["kept"] == "True", m
    assert abs(float(m["dt"]) - SHIFT) < 0.5, m
    assert abs(float(m["misfit"]) - 0.5 * float(m["dt"])**2) < 0.3, m   # pyadjoint misfit = 0.5 dt^2

for r in rows:
    net, sta, baz = r[0], r[1], r[6]
    n = np.loadtxt(f"{out}/SEM/{net}.{sta}.MXN.adj")
    e = np.loadtxt(f"{out}/SEM/{net}.{sta}.MXE.adj")
    z = np.loadtxt(f"{out}/SEM/{net}.{sta}.MXZ.adj")
    assert n.shape == (len(t), 2) and e.shape == n.shape and z.shape == n.shape, "wrong length"
    assert np.allclose(n[:, 0], t), "time column differs from the synthetics"
    r_back, t_back = rotate_ne_rt(n[:, 1], e[:, 1], baz)
    assert np.max(np.abs(r_back)) < 1e-6 * np.max(np.abs(t_back)), "adjoint source leaks into R"
    t670 = prem.get_travel_times(ev_depth, r[5], ["S^670S"])[0].time
    nz = t[np.abs(t_back) > 1e-3 * np.max(np.abs(t_back))]
    assert nz.min() >= t670 - C.HALF_WINDOW - 0.5 and nz.max() <= t670 + C.HALF_WINDOW + 0.5, \
        "adjoint source outside the window"
assert len(open(f"{out}/STATIONS_ADJOINT").read().splitlines()) == 3
print("pipeline test passed: dt, misfit, file names, lengths, rotation and window are correct")
