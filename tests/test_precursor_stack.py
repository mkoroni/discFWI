"""
test_precursor_stack.py - step 03b on fake data with known precursors.

80 fake stations at 110-160 deg. Each transverse trace has SS (amplitude 1),
S670S (0.06) and S400S (0.04) at PREM times, random polarity, a random
common delay of up to +-3 s, and noise as strong as the precursors.
Precursors are invisible on single traces; the stacks must find both,
within 3 s of the PREM times.
Run:  python tests/test_precursor_stack.py
"""
import os
import re
import shutil
import subprocess
import sys
import numpy as np
import obspy
from obspy.taup import TauPyModel

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
TMP = "/tmp/discfwi_test_stack"
shutil.rmtree(TMP, ignore_errors=True)
shutil.copytree(REPO, TMP, ignore=shutil.ignore_patterns(".git", "work", "runs"))
os.chdir(TMP)
sys.path.insert(0, TMP)
import config as C
from discfwi import events, data
from discfwi.geometry import destination, station_geometry
from discfwi.processing import bandpass

ndk = os.path.join(os.path.dirname(obspy.__file__), "io", "ndk", "tests", "data", "multiple_events.ndk")
ev_obj = [e for e in events.load_catalog(ndk) if events.event_name(e) == "C201303011320A"][0]
name = "C201303011320A"
events.write_cmtsolution(ev_obj, f"work/events/{name}")
ev = events.read_cmtsolution(f"work/events/{name}/CMTSOLUTION")
os.makedirs(f"work/data/{name}")

prem = TauPyModel("prem")
rng = np.random.default_rng(3)
t = np.arange(-300.0, 3300.0, 1.0)


def pulse(tc, period=30.0):
    x = (t - tc) / (period / 4)
    return -x * np.exp(-x ** 2)


rows, proc = [], obspy.Stream()
for i in range(80):
    dist, az = rng.uniform(110, 160), rng.uniform(0, 360)
    lat, lon = destination(ev.lat, ev.lon, az, dist)
    d, baz, mlat, mlon = station_geometry(ev.lat, ev.lon, lat, lon)
    tt = {a.name: a.time for a in prem.get_travel_times(ev.depth_km, d, ["SS", "S^670S", "S^400S"])[::-1]}
    shift, sign = rng.uniform(-3, 3), rng.choice([-1, 1])
    y = sign * (pulse(tt["SS"] + shift) + 0.06 * pulse(tt["S^670S"] + shift) + 0.04 * pulse(tt["S^400S"] + shift))
    tr = obspy.Trace(y + rng.normal(0, 0.05, t.size))
    tr.stats.update(dict(network="XX", station=f"S{i:03d}", channel="LHT", delta=1.0, starttime=ev.time + t[0]))
    proc += bandpass(tr, C.PERIOD_MIN, C.PERIOD_MAX)
    rows.append(dict(net="XX", sta=f"S{i:03d}", lat=lat, lon=lon, elev_m=0.0, dist_deg=round(d, 3),
                     baz_deg=round(baz, 3), mid_lat=round(mlat, 3), mid_lon=round(mlon, 3)))
proc.write(f"work/data/{name}/proc.mseed", format="MSEED")
data.write_station_table(f"work/data/{name}/stations.csv", rows)

out = subprocess.run([sys.executable, "03b_check_precursors.py", name], capture_output=True, text=True, check=True).stdout
print(out)
assert re.search(r"(\d+) traces used", out).group(1) == "80"
for p in ("S670S", "S400S"):
    peak, lag, err = re.search(p + r": stack peak ([+-][\d.]+) x SS at ([+-]\d+) s from PREM, 2 standard errors ([\d.]+)", out).groups()
    assert abs(int(lag)) <= 3, (p, lag)
    assert abs(float(peak)) > 2 * float(err), (p, peak, err)
assert os.path.exists(f"work/data/{name}/precursor_stack.png")
print("precursor stack test passed")
