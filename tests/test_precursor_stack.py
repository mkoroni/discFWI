"""
test_precursor_stack.py - step 03b (stacks.py) on fake data with known answers.

Fake data, as step 03 would write them, for three NW Pacific events
(different depths, source pulses and station counts). Each transverse trace has
  SS (with its depth phase sSS), S400S (4% of SS) and S670S (6% of SS),
  a random SS delay of up to +-3 s (not a whole sample), random polarity and gain,
  white noise as strong as the precursors and a long-period (120 s) wobble.
The 660 is made 4 s "deeper" (earlier) west of 160E and 4 s "shallower" east of it;
the 410 has no residual.

Checks
  1. SS alignment: a shifted, flipped, scaled copy of a pulse is recovered
  2. all events: both precursors seen; 410 residual ~0 s; bootstrap errors small
  3. caps: 660 residual ~ -4 s in western caps, ~ +4 s in eastern caps, 410 ~ 0
  4. the same data without precursors: nothing seen in the full stack, few caps flagged
Run:  python tests/test_precursor_stack.py      (one to two minutes)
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
from obspy.geodetics import gps2dist_azimuth

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, REPO)
from discfwi import stacks, events, data, geometry, specfem_io
from discfwi.processing import bandpass

# ---------------------------------------------------------------- 1. SS alignment
g = stacks.GRID
pulse = lambda tc, P=30.0: -((g - tc) / (P / 4)) * np.exp(-((g - tc) / (P / 4)) ** 2)
ref = pulse(0.0)[np.isin(g, stacks.SS_WIN)]
ref /= np.max(np.abs(ref))
x = -3.7 * pulse(2.3) / np.max(np.abs(pulse(0.0)))
lag, cc, amp = stacks._best_lag(x, g, ref, 0.0, stacks.MAX_LAG)
assert abs(lag - 2.3) < 0.2 and cc < -0.99 and abs(amp + 3.7) < 0.2, (lag, cc, amp)
print(f"SS alignment: lag {lag:.2f} s (true 2.30), correlation {cc:.3f}, amplitude {amp:.2f} (true -3.70): ok")

prem = TauPyModel("prem")
# ---------------------------------------------------------------- 1b. a nearly antisymmetric SS pulse
# At 22-75 s, SS looks like a Hilbert-transformed pulse: two lobes of almost equal size.
# Every trace must be aligned on the SAME lobe (polarity free), or the stack mixes the two.
def one_lobe_check(root):
    rng = np.random.default_rng(3)
    shutil.rmtree(root, ignore_errors=True)
    e = events.load_catalog(os.path.join(os.path.dirname(obspy.__file__), "io", "ndk", "tests", "data",
                                         "multiple_events.ndk"))[0]
    o = e.preferred_origin()
    o.latitude, o.longitude, o.depth = 2.0, 96.0, 20000.0
    events.write_cmtsolution(e, os.path.join(root, "events", "EV"))
    ev = events.read_cmtsolution(os.path.join(root, "events", "EV", "CMTSOLUTION"))
    tt_ = np.arange(-300.0, 3300.0, 1.0)
    proc, rows = obspy.Stream(), []
    for n, dist in enumerate(np.linspace(115.0, 155.0, 60)):
        lat, lon = geometry.destination(ev.lat, ev.lon, 45.0, dist)
        d, baz, mlat, mlon = geometry.station_geometry(ev.lat, ev.lon, lat, lon)
        t_ss = prem.get_travel_times(ev.depth_km, d, ["SS"])[0].time
        x = (tt_ - t_ss) / 7.5
        y = rng.choice([-1, 1]) * rng.uniform(0.5, 2.0) * (-x * np.exp(-x ** 2) + rng.normal(0, 0.01, tt_.size))
        tr = obspy.Trace(y)
        tr.stats.update(dict(network="XX", station=f"S{n:03d}", channel="LHT", delta=1.0, starttime=ev.time + tt_[0]))
        proc += bandpass(tr, 22.0, 250.0)
        rows.append(dict(net="XX", sta=f"S{n:03d}", lat=lat, lon=lon, elev_m=0.0, dist_deg=round(d, 3),
                         baz_deg=round(baz, 3), mid_lat=round(mlat, 3), mid_lon=round(mlon, 3)))
    os.makedirs(os.path.join(root, "data", "EV"))
    proc.write(os.path.join(root, "data", "EV", "proc.mseed"), format="MSEED")
    data.write_station_table(os.path.join(root, "data", "EV", "stations.csv"), rows)
    c, _ = stacks.collect_event(os.path.join(root, "events", "EV"), os.path.join(root, "data", "EV"),
                                {"S400S": "S^400S"}, 100.0, 160.0, 22.0, 75.0)
    win = np.isin(stacks.TAU, stacks.SS_WIN)
    mean = np.nanmean(c["y"][:, win], axis=0)
    corr = [np.corrcoef(y[win], mean)[0, 1] for y in c["y"]]
    return len(c["y"]), min(corr), float(np.max(np.abs(mean))), float(mean[stacks.SS_WIN == 0][0])


n_one, worst, peak, at0 = one_lobe_check("/tmp/discfwi_test_lobe")
assert n_one == 60 and worst > 0.95 and peak > 0.95, (n_one, worst, peak)
assert abs(at0) < 0.15, at0             # time 0 at the centre of the pulse (its zero crossing here), not on a lobe
print(f"antisymmetric SS: all {n_one} traces on the same lobe (worst correlation with the mean {worst:.3f}), "
      f"time 0 at the pulse centre (stack there {at0:+.2f}): ok")

# ---------------------------------------------------------------- fake data
prem = TauPyModel("prem")
REGION = (48.0, 160.0, 15.0)
t = np.arange(-300.0, 3300.0, 1.0)
ndk = os.path.join(os.path.dirname(obspy.__file__), "io", "ndk", "tests", "data", "multiple_events.ndk")
template = events.load_catalog(ndk)[0]


def wavelet(tc, period, ds):
    """SS-type pulse followed by its depth phase (free-surface reflection, reversed)."""
    p = lambda c: -((t - c) / (period / 4)) * np.exp(-((t - c) / (period / 4)) ** 2)
    return p(tc) - 0.6 * p(tc + ds)


def make_dataset(root, with_precursors, seed):
    rng = np.random.default_rng(seed)
    if os.path.isdir(root):
        shutil.rmtree(root)
    shutil.copytree(REPO, root, ignore=shutil.ignore_patterns(".git", "work", "runs"))
    cfg = open(os.path.join(root, "config.py")).read()
    cfg = re.sub(r"^REGION = .*$", f"REGION = {REGION}", cfg, flags=re.M)
    cfg = re.sub(r"^N_BOOTSTRAP = .*$", "N_BOOTSTRAP = 100", cfg, flags=re.M)
    open(os.path.join(root, "config.py"), "w").write(cfg)
    sources = {"EVSUM": (2.0, 96.0, 20.0, 25.0, 60), "EVBAN": (-6.0, 128.0, 45.0, 30.0, 70),
               "EVTON": (-20.0, -177.0, 70.0, 35.0, 80)}
    for name, (elat, elon, edep, period, nsta) in sources.items():
        ev_obj = template.copy()
        o = ev_obj.preferred_origin()
        o.latitude, o.longitude, o.depth = elat, elon, edep * 1000.0
        events.write_cmtsolution(ev_obj, os.path.join(root, "work", "events", name))
        ev = events.read_cmtsolution(os.path.join(root, "work", "events", name, "CMTSOLUTION"))
        os.makedirs(os.path.join(root, "work", "data", name))
        proc, rows, n = obspy.Stream(), [], 0
        while n < nsta:
            bp = geometry.destination(REGION[0], REGION[1], rng.uniform(0, 360), REGION[2] * np.sqrt(rng.uniform()))
            d_bp = geometry.distance(ev.lat, ev.lon, *bp)
            if not 55.0 <= d_bp <= 80.0:
                continue
            az = gps2dist_azimuth(ev.lat, ev.lon, *bp)[1]
            lat, lon = geometry.destination(ev.lat, ev.lon, az, 2 * d_bp)
            d, baz, mlat, mlon = geometry.station_geometry(ev.lat, ev.lon, lat, lon)
            tt = {a.name: a.time for a in prem.get_travel_times(ev.depth_km, d, ["SS", "sSS", "S^670S", "S^400S"])[::-1]}
            ds = tt["sSS"] - tt["SS"]
            r670 = -4.0 if (mlon % 360) < 160 else 4.0
            shift, sign, gain = rng.uniform(-3, 3), rng.choice([-1, 1]), rng.uniform(0.5, 2.0)
            y = wavelet(tt["SS"] + shift, period, ds)
            if with_precursors:
                y += 0.06 * wavelet(tt["S^670S"] + r670 + shift, period, ds)
                y += 0.04 * wavelet(tt["S^400S"] + shift, period, ds)
            y = sign * gain * (y + rng.normal(0, 0.05, t.size) + 0.05 * np.sin(2 * np.pi * t / 120.0 + rng.uniform(0, 6)))
            tr = obspy.Trace(y)
            tr.stats.update(dict(network="XX", station=f"S{n:03d}", channel="LHT", delta=1.0, starttime=ev.time + t[0]))
            proc += bandpass(tr, 22.0, 250.0)
            rows.append(dict(net="XX", sta=f"S{n:03d}", lat=lat, lon=lon, elev_m=0.0, dist_deg=round(d, 3),
                             baz_deg=round(baz, 3), mid_lat=round(mlat, 3), mid_lon=round(mlon, 3)))
            n += 1
        proc.write(os.path.join(root, "work", "data", name, "proc.mseed"), format="MSEED")
        data.write_station_table(os.path.join(root, "work", "data", name, "stations.csv"), rows)
        specfem_io.write_stations(os.path.join(root, "work", "events", name, "STATIONS"), rows)
    out = subprocess.run([sys.executable, "03b_check_precursors.py", "all"], cwd=root,
                         capture_output=True, text=True, check=True).stdout
    summary = {(r["event"], r["phase"]): r for r in csv.DictReader(open(os.path.join(root, "work", "stacks", "summary.csv")))}
    caps_file = os.path.join(root, "work", "stacks", "caps.csv")
    caps = list(csv.DictReader(open(caps_file))) if os.path.exists(caps_file) else []
    return out, summary, caps


# ---------------------------------------------------------------- 2 and 3. with precursors
out, summary, caps = make_dataset("/tmp/discfwi_test_stack", True, seed=11)
print(out)
assert "all 3 events: 210 traces" in out, out
for p in ("S400S", "S670S"):
    assert summary[("all", p)]["seen"] == "True", summary[("all", p)]
r400 = summary[("all", "S400S")]
assert abs(float(r400["residual_s"])) < 1.0 and float(r400["residual_std_s"]) < 1.5, r400
# a cap is "pure" only if no point of it reaches the 160E boundary (caps that straddle it average -4 and +4)
RADIUS = 10.0
def side(c):
    lat, lon = float(c["lat"]), float(c["lon"])
    gap = min(geometry.distance(lat, lon, b, 160.0) for b in np.arange(20.0, 76.0, 0.5))
    if gap <= RADIUS + 0.5:
        return "mixed"
    return "west" if lon % 360 < 160 else "east"
west = [c for c in caps if side(c) == "west" and c["S670S_seen"] == "True"]
east = [c for c in caps if side(c) == "east" and c["S670S_seen"] == "True"]
assert west and east, (len(west), len(east))
def close(c, p, truth):
    """Within 2.5 bootstrap standard deviations (at least 1.5 s) of the true residual."""
    return abs(float(c[f"{p}_residual"]) - truth) < max(1.5, 2.5 * float(c[f"{p}_std"]))
for c in west:
    assert close(c, "S670S", -4.0), c
for c in east:
    assert close(c, "S670S", +4.0), c
for c in caps:
    if c["S400S_seen"] == "True":
        assert close(c, "S400S", 0.0), c
mean_w = np.mean([float(c["S670S_residual"]) for c in west])
mean_e = np.mean([float(c["S670S_residual"]) for c in east])
assert abs(mean_w + 4.0) < 1.0 and abs(mean_e - 4.0) < 1.0, (mean_w, mean_e)
print(f"caps: {len(caps)}; western 660 residuals {[c['S670S_residual'] for c in west]}, "
      f"eastern {[c['S670S_residual'] for c in east]}: ok")

# ---------------------------------------------------------------- 4. without precursors
out, summary, caps = make_dataset("/tmp/discfwi_test_stack_null", False, seed=12)
for p in ("S400S", "S670S"):
    assert summary[("all", p)]["seen"] == "False", summary[("all", p)]
false = sum(c[f"{p}_seen"] == "True" for c in caps for p in ("S400S", "S670S"))
print(f"no precursors in the data: none seen in the full stack; {false} of {2 * len(caps)} cap stacks flagged")
assert false <= 0.1 * 2 * len(caps), false
print("precursor stack test passed")
