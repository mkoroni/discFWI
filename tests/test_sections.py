"""
test_sections.py - record sections and vespagrams (step 03d) on fake data.

1. vespagram: a "precursor" with a known time and slowness (relative to SS)
   must come out at that time and slowness
2. load_traces: fake T traces with random polarity and gain (SS + S670S at the
   PREM times) must all come back with SS positive and the same size; the
   figure must be written

Run:  python tests/test_sections.py      (about 20 s)
"""
import os
import shutil
import sys
import numpy as np
import obspy

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, REPO)
from discfwi import sections, events, data
from discfwi.measure import predicted_arrival

TAU = sections.TAU
rng = np.random.default_rng(1)


def pulse(t, tc, period=30.0):
    x = (t - tc) / (period / 4)
    return -x * np.exp(-x**2)


# ---------------------------------------------------------------- 1. vespagram peak
dist = rng.uniform(110, 160, 200)
t0, s0, ref = -238.0, -0.46, 140.0
y = np.array([pulse(TAU, 0.0) + 0.1 * pulse(TAU, t0 + s0 * (d - ref)) for d in dist])
v = sections.vespagram(y, dist, ref)
part = TAU < -40
k, j = np.unravel_index(np.argmax(v[:, part]), v[:, part].shape)
t_peak, s_peak = TAU[part][j], sections.SLOWNESS[k]
print(f"vespagram peak: {t_peak:.0f} s, {s_peak:+.2f} s/deg (true {t0:.0f} s, {s0:+.2f} s/deg)")
peak_offset = -(30.0 / 4) / np.sqrt(2)          # the pulse's maximum is 5.3 s before its centre
assert abs(t_peak - (t0 + peak_offset)) < 2, t_peak
assert abs(s_peak - s0) < 0.05, s_peak
v4 = sections.vespagram(y, dist, ref, nth=4)
assert np.isfinite(v4).all()

# ---------------------------------------------------------------- 2. load_traces with random polarity
root = "/tmp/discfwi_test_sections"
shutil.rmtree(root, ignore_errors=True)
ev_dir, data_dir = os.path.join(root, "events", "EV"), os.path.join(root, "data", "EV")
os.makedirs(data_dir)
ndk = os.path.join(os.path.dirname(obspy.__file__), "io", "ndk", "tests", "data", "multiple_events.ndk")
events.write_cmtsolution(events.load_catalog(ndk)[0], ev_dir)
ev = events.read_cmtsolution(os.path.join(ev_dir, "CMTSOLUTION"))

st, rows = obspy.Stream(), []
t = np.arange(-300.0, 3700.0, 1.0)
for i, d in enumerate(np.linspace(115, 155, 41)):
    t_ss = predicted_arrival("SS", ev.depth_km, d)
    t_670 = predicted_arrival("S^670S", ev.depth_km, d)
    gain = rng.choice([-1.0, 1.0]) * rng.uniform(0.5, 2.0)
    x = gain * (pulse(t, t_ss) + 0.08 * pulse(t, t_670)) + 0.01 * rng.standard_normal(len(t))
    for comp in "ZRT":
        tr = obspy.Trace(x.copy() if comp == "T" else 0.01 * rng.standard_normal(len(t)))
        tr.stats.network, tr.stats.station, tr.stats.channel = "XX", f"S{i:02d}", "LH" + comp
        tr.stats.starttime, tr.stats.delta = ev.time - 300.0, 1.0
        st += tr
    rows.append(dict(net="XX", sta=f"S{i:02d}", lat=0.0, lon=0.0, elev_m=0.0, dist_deg=round(d, 3),
                     baz_deg=0.0, mid_lat=0.0, mid_lon=0.0))
st.write(os.path.join(data_dir, "proc.mseed"), format="MSEED")
data.write_station_table(os.path.join(data_dir, "stations.csv"), rows)

c, skipped = sections.load_traces(ev_dir, data_dir, "SS", (22.0, 75.0), 110.0, 160.0)
assert len(c["y"]) == 41, (len(c["y"]), skipped)
i_peak = np.argmin(np.abs(TAU - peak_offset))             # the pulse's first lobe
ss = c["y"][:, i_peak]
same_sign = np.all(np.sign(ss) == np.sign(ss[0]))
assert same_sign and np.std(np.abs(ss)) < 0.05 * np.mean(np.abs(ss)), ss   # polarity and gain removed
print(f"load_traces: {len(c['y'])} traces, SS lobe = {ss.min():.2f} to {ss.max():.2f}, all the same sign")

sections.plot(c, "SS", (22.0, 75.0), os.path.join(root, "EV_SS.png"))
assert os.path.getsize(os.path.join(root, "EV_SS.png")) > 10000
print("sections test passed")
