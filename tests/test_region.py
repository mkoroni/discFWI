"""
test_region.py - region selection, multi-event stacks and the simulation list.

  1. geometry and event selection: an event qualifies only if SS can bounce in
     the region; the download domain keeps a station only if its bounce point is in it
  2. step 03 skips stations whose bounce point lies outside the region
  3. steps 03b ("all") and 03c on three fake NW Pacific events: per-event and
     combined stacks find S670S and S400S; the simulation list, the coverage map
     and the SPECFEM inputs are written
Run:  python tests/test_region.py
"""
import csv
import os
import re
import shutil
import subprocess
import sys
import numpy as np
import obspy
from obspy.taup import TauPyModel

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
TMP = "/tmp/discfwi_test_region"
shutil.rmtree(TMP, ignore_errors=True)
shutil.copytree(REPO, TMP, ignore=shutil.ignore_patterns(".git", "work", "runs"))
os.chdir(TMP)
sys.path.insert(0, TMP)
import config as C
from discfwi import events, data, geometry, specfem_io
from discfwi.processing import bandpass

R = C.REGION
assert R is not None, "test_region needs REGION set in config.py"

# ---------------------------------------------------------------- 1. geometry, events, download domain
E = events.Event
sumatra = E("SUM", obspy.UTCDateTime(2012, 1, 1), 2.0, 96.0, 20.0, 7.0)
inside = E("KAM", obspy.UTCDateTime(2012, 1, 1), 50.0, 158.0, 20.0, 7.0)
assert events.can_reach_region(sumatra, R, C.DIST_MIN, C.DIST_MAX)
assert not events.can_reach_region(inside, R, C.DIST_MIN, C.DIST_MAX)       # too close to its own bounce region
dom = data.bounce_point_domain(sumatra, C.DIST_MIN, C.DIST_MAX, R)
assert dom.get_query_parameters()["minradius"] == C.DIST_MIN
assert dom.is_in_domain(40.0, -115.0)          # western USA: bounce point 52N 145E
assert not dom.is_in_domain(50.0, 10.0)        # central Europe: bounce point over Asia
assert geometry.in_region(52.4, 145.0, R) and not geometry.in_region(20.0, 100.0, R)
print("region geometry, event selection and download domain: ok")

# ---------------------------------------------------------------- 2. step 03 region filter
os.makedirs("t03/raw"); os.makedirs("t03/stations")
obspy.read().write("t03/raw/x.mseed", format="MSEED")
obspy.read_inventory().write("t03/stations/x.xml", format="STATIONXML")
st0 = obspy.read()
ev3 = E("T03", st0[0].stats.starttime - 0.3, -20.0, -70.0, 30.0, 7.0)   # bounce point far from the NW Pacific
rows, skipped = data.process_event(ev3, "t03", 22.0, 250.0, 1.0, region=R)
assert rows == [] and skipped == {"LookupError": 1}, (rows, skipped)
rows, skipped = data.process_event(ev3, "t03", 22.0, 250.0, 1.0, region=None)
assert len(rows) == 1, (rows, skipped)
print("step 03 region filter: ok")

# ---------------------------------------------------------------- 3. three fake events, steps 03b and 03c
prem = TauPyModel("prem")
rng = np.random.default_rng(7)
t = np.arange(-300.0, 3300.0, 1.0)


def pulse(tc, period=30.0):
    x = (t - tc) / (period / 4)
    return -x * np.exp(-x ** 2)


ndk = os.path.join(os.path.dirname(obspy.__file__), "io", "ndk", "tests", "data", "multiple_events.ndk")
template = events.load_catalog(ndk)[0]
sources = {"EVSUM": (2.0, 96.0), "EVBAN": (-6.0, 128.0), "EVTON": (-20.0, -177.0)}
for k, (name, (elat, elon)) in enumerate(sources.items()):
    ev_obj = template.copy()
    o = ev_obj.preferred_origin()
    o.latitude, o.longitude, o.depth = elat, elon, 30000.0
    events.write_cmtsolution(ev_obj, f"work/events/{name}")
    ev = events.read_cmtsolution(f"work/events/{name}/CMTSOLUTION")
    os.makedirs(f"work/data/{name}")
    proc, rows = obspy.Stream(), []
    n = 0
    while n < 40 + 20 * k:                     # events get 40, 60, 80 stations
        # pick a bounce point in the region, put the station twice as far away
        bp = geometry.destination(R[0], R[1], rng.uniform(0, 360), R[2] * np.sqrt(rng.uniform()))
        d_bp, baz_bp = geometry.distance(ev.lat, ev.lon, *bp), None
        if not 0.5 * C.DIST_MIN <= d_bp <= 0.5 * C.DIST_MAX:
            continue
        from obspy.geodetics import gps2dist_azimuth
        az = gps2dist_azimuth(ev.lat, ev.lon, *bp)[1]
        lat, lon = geometry.destination(ev.lat, ev.lon, az, 2 * d_bp)
        d, baz, mlat, mlon = geometry.station_geometry(ev.lat, ev.lon, lat, lon)
        tt = {a.name: a.time for a in prem.get_travel_times(ev.depth_km, d, ["SS", "S^670S", "S^400S"])[::-1]}
        shift, sign = rng.uniform(-3, 3), rng.choice([-1, 1])
        y = sign * (pulse(tt["SS"] + shift) + 0.06 * pulse(tt["S^670S"] + shift) + 0.04 * pulse(tt["S^400S"] + shift))
        tr = obspy.Trace(y + rng.normal(0, 0.05, t.size))
        tr.stats.update(dict(network="XX", station=f"S{n:03d}", channel="LHT", delta=1.0, starttime=ev.time + t[0]))
        proc += bandpass(tr, C.PERIOD_MIN, C.PERIOD_MAX)
        rows.append(dict(net="XX", sta=f"S{n:03d}", lat=lat, lon=lon, elev_m=0.0, dist_deg=round(d, 3),
                         baz_deg=round(baz, 3), mid_lat=round(mlat, 3), mid_lon=round(mlon, 3)))
        n += 1
    assert all(geometry.in_region(r["mid_lat"], r["mid_lon"], (R[0], R[1], R[2] + 0.5)) for r in rows)
    proc.write(f"work/data/{name}/proc.mseed", format="MSEED")
    data.write_station_table(f"work/data/{name}/stations.csv", rows)
    specfem_io.write_stations(f"work/events/{name}/STATIONS", rows)

out = subprocess.run([sys.executable, "03b_check_precursors.py", "all"], capture_output=True, text=True, check=True).stdout
print(out)
assert re.search(r"all 3 events: 180 traces", out)
summary = list(csv.DictReader(open("work/stacks/summary.csv")))
for r in summary:
    if r["event"] == "all":
        assert r["seen"] == "True", r
assert os.path.exists("work/stacks/all_events.png")

out = subprocess.run([sys.executable, "03c_simulation_list.py"], capture_output=True, text=True, check=True).stdout
print(out)
sim = list(csv.DictReader(open("work/simulation_list.csv")))
assert [r["event"] for r in sim] == ["EVTON", "EVBAN", "EVSUM"]           # most stations first
assert [int(r["n_stations"]) for r in sim] == [80, 60, 40]
for name in sources:
    for f in ("CMTSOLUTION", "STATIONS"):
        assert os.path.exists(f"work/specfem_inputs/{name}/{f}")
assert os.path.exists("work/coverage.png")
print("region test passed")
