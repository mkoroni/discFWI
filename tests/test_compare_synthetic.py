"""
test_compare_synthetic.py - step 06 (synthetics.py + stacks) with known answers.

1. Real SPECFEM output (runs/prem_test, two stations): read, processed like data,
   rotated to Z, R, T on the data's time axis (origin + k*dt).
2. Fake data and fake SPECFEM output for two NW Pacific events, 60 stations each:
     data:       SS, S400S at the PREM time, S670S 3 s LATE (660 shallower), noise
     synthetics: SS, S400S and S670S at the PREM times, no noise, written as SPECFEM
                 .sem.ascii files (N, E, Z at 0.25 s, time 0 = centroid)
   Step 06 must find data minus synthetics of about +3 s for S670S and about 0 s for
   S400S, in the all-events stack and in the caps, using the same stations in both.
Run:  python tests/test_compare_synthetic.py      (about a minute)
"""
import csv
import os
import shutil
import subprocess
import sys
import numpy as np
import obspy
from obspy.taup import TauPyModel
from obspy.geodetics import gps2dist_azimuth
from obspy.signal.rotate import rotate_rt_ne

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, REPO)
from discfwi import events, data, geometry, synthetics
from discfwi.processing import bandpass

# ---------------------------------------------------------------- 1. real SPECFEM output
ev = events.read_cmtsolution(os.path.join(REPO, "runs", "prem_test", "CMTSOLUTION"))
rows = []
for net, sta, lat, lon in [("II", "AAK", 42.6390, 74.4940), ("IU", "ANMO", 34.9459, -106.4572)]:
    d, baz, mlat, mlon = geometry.station_geometry(ev.lat, ev.lon, lat, lon)
    rows.append(dict(net=net, sta=sta, lat=lat, lon=lon, elev_m=0.0, dist_deg=d, baz_deg=baz,
                     mid_lat=mlat, mid_lon=mlon))
rows.append(dict(rows[0], sta="NONE"))                        # a station without synthetics
st, found = synthetics.process_synthetics(os.path.join(REPO, "runs", "prem_test"), ev, rows, 22.0, 250.0, 1.0)
assert [r["sta"] for r in found] == ["AAK", "ANMO"], found
assert sorted(tr.stats.channel[-1] for tr in st.select(station="ANMO")) == ["R", "T", "Z"]
for tr in st:
    k = (tr.stats.starttime - ev.time) / tr.stats.delta
    assert abs(k - round(k)) < 1e-6 and tr.stats.delta == 1.0, (tr.id, k)       # origin + k*dt
    assert np.all(np.isfinite(tr.data)) and np.max(np.abs(tr.data)) > 0
print(f"real SPECFEM output: {len(found)} stations read, Z/R/T on the data's time axis: ok")

# ---------------------------------------------------------------- 2. fake data and fake synthetics
prem = TauPyModel("prem")
REGION = (48.0, 160.0, 15.0)
ROOT = "/tmp/discfwi_test_compare"
shutil.rmtree(ROOT, ignore_errors=True)
shutil.copytree(REPO, ROOT, ignore=shutil.ignore_patterns(".git", "work", "runs", "synthetics"))
cfg = open(os.path.join(ROOT, "config.py")).read()
cfg = cfg.replace("N_BOOTSTRAP = 200", "N_BOOTSTRAP = 50")
open(os.path.join(ROOT, "config.py"), "w").write(cfg)
template = events.load_catalog(os.path.join(os.path.dirname(obspy.__file__), "io", "ndk", "tests", "data",
                                            "multiple_events.ndk"))[0]
rng = np.random.default_rng(5)
t_data = np.arange(-300.0, 3300.0, 1.0)
t_syn = np.arange(-15.0, 3000.0, 0.25)


def wavelet(t, tc, period=30.0):
    x = (t - tc) / (period / 4)
    return -x * np.exp(-x ** 2)


for name, (elat, elon, edep) in {"EVSUM": (2.0, 96.0, 20.0), "EVTON": (-20.0, -177.0, 40.0)}.items():
    e = template.copy()
    o = e.preferred_origin()
    o.latitude, o.longitude, o.depth = elat, elon, edep * 1000.0
    ev_dir = os.path.join(ROOT, "work", "events", name)
    events.write_cmtsolution(e, ev_dir)
    ev = events.read_cmtsolution(os.path.join(ev_dir, "CMTSOLUTION"))
    data_dir = os.path.join(ROOT, "work", "data", name)
    out_dir = os.path.join(ROOT, "synthetics", name, "OUTPUT_FILES")
    os.makedirs(data_dir)
    os.makedirs(out_dir)
    proc, rows, n = obspy.Stream(), [], 0
    while n < 60:
        bp = geometry.destination(REGION[0], REGION[1], rng.uniform(0, 360), REGION[2] * np.sqrt(rng.uniform()))
        d_bp = geometry.distance(ev.lat, ev.lon, *bp)
        if not 56.0 <= d_bp <= 79.0:
            continue
        az = gps2dist_azimuth(ev.lat, ev.lon, *bp)[1]
        lat, lon = geometry.destination(ev.lat, ev.lon, az, 2 * d_bp)
        d, baz, mlat, mlon = geometry.station_geometry(ev.lat, ev.lon, lat, lon)
        tt = {a.name: a.time for a in prem.get_travel_times(ev.depth_km, d, ["SS", "S^670S", "S^400S"])[::-1]}
        sign, gain = rng.choice([-1.0, 1.0]), rng.uniform(0.5, 2.0)
        net, sta = "XX", f"S{n:03d}"
        # data: S670S 3 s late, noise
        y = wavelet(t_data, tt["SS"]) + 0.06 * wavelet(t_data, tt["S^670S"] + 3.0) + 0.04 * wavelet(t_data, tt["S^400S"])
        y = sign * gain * (y + rng.normal(0, 0.02, t_data.size))
        tr = obspy.Trace(y)
        tr.stats.update(dict(network=net, station=sta, channel="LHT", delta=1.0, starttime=ev.time + t_data[0]))
        proc += bandpass(tr, 22.0, 250.0)
        # synthetics: PREM times, no noise, as SPECFEM N/E/Z files
        ys = sign * gain * (wavelet(t_syn, tt["SS"]) + 0.06 * wavelet(t_syn, tt["S^670S"])
                            + 0.04 * wavelet(t_syn, tt["S^400S"]))
        nn, ee = rotate_rt_ne(np.zeros_like(ys), ys, baz)
        for c, v in (("N", nn), ("E", ee), ("Z", np.zeros_like(ys))):
            np.savetxt(os.path.join(out_dir, f"{net}.{sta}.MX{c}.sem.ascii"), np.column_stack([t_syn, v]),
                       fmt="%.4f %.6e")
        rows.append(dict(net=net, sta=sta, lat=lat, lon=lon, elev_m=0.0, dist_deg=round(d, 3),
                         baz_deg=round(baz, 3), mid_lat=round(mlat, 3), mid_lon=round(mlon, 3)))
        n += 1
    proc.write(os.path.join(data_dir, "proc.mseed"), format="MSEED")
    data.write_station_table(os.path.join(data_dir, "stations.csv"), rows)

out = subprocess.run([sys.executable, "06_compare_synthetic_stacks.py"], cwd=ROOT,
                     capture_output=True, text=True)
print(out.stdout[-1500:])
assert out.returncode == 0, out.stderr[-3000:]
assert "all: 2 events, 120 traces in both stacks" in out.stdout, out.stdout
summary = {r["phase"]: r for r in csv.DictReader(open(os.path.join(ROOT, "work", "compare", "summary.csv")))}
d670 = float(summary["S670S"]["data_minus_syn_s"])
d400 = float(summary["S400S"]["data_minus_syn_s"])
assert abs(d670 - 3.0) < 1.0, summary["S670S"]
assert abs(d400) < 1.0, summary["S400S"]
caps = list(csv.DictReader(open(os.path.join(ROOT, "work", "compare", "caps.csv"))))
good = [c for c in caps if c["S670S_seen"] == "True"]
assert good and all(abs(float(c["S670S_residual"]) - 3.0) < 1.5 for c in good), [c["S670S_residual"] for c in good]
assert os.path.getsize(os.path.join(ROOT, "work", "compare", "stacks.png")) > 10000
print(f"data minus synthetics: S670S {d670:+.2f} s (true +3), S400S {d400:+.2f} s (true 0), "
      f"{len(good)} caps with S670S, all near +3 s")
print("compare-synthetic test passed")
