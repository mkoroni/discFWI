"""
test_toolkit.py - small checks of the discfwi modules (no internet, no SPECFEM).

  geometry : midpoint and destination agree with ObsPy distances
  events   : Mw/depth filter, minimum separation, always_include
  data     : response removal, rotation and resampling run on ObsPy's example station
  kernels  : a fake *_point.surf with a known degree-20 field is read and fitted
             back to the same coefficients; step 05 writes a .ylm SPECFEM can read
Run:  python tests/test_toolkit.py
"""
import os
import shutil
import subprocess
import sys
import tempfile
import numpy as np
import obspy
from obspy.geodetics import locations2degrees

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, REPO)
from discfwi import geometry, events, data, kernels, sh

# ---------------------------------------------------------------- geometry
lat, lon = geometry.destination(10.0, 20.0, 45.0, 130.0)
assert abs(locations2degrees(10, 20, lat, lon) - 130.0) < 1e-6
mlat, mlon = geometry.midpoint(10.0, 20.0, lat, lon)
assert abs(locations2degrees(10, 20, mlat, mlon) - 65.0) < 1e-6
assert abs(locations2degrees(lat, lon, mlat, mlon) - 65.0) < 1e-6
print("geometry: ok")

# ---------------------------------------------------------------- events
ndk = os.path.join(os.path.dirname(obspy.__file__), "io", "ndk", "tests", "data", "multiple_events.ndk")
cat = events.load_catalog(ndk)
all_ev = [events.summary(e) for e in cat]
chosen = events.select_events(cat, "2000-01-01", "2030-01-01", 0, 10, 700, 100)
assert len(chosen) == len(cat)
assert [e.mw for e, _ in chosen] == sorted([e.mw for e in all_ev], reverse=True)

sep = 30.0
spread = events.select_events(cat, "2000-01-01", "2030-01-01", 0, 10, 700, 100, min_separation_deg=sep)
for i, (a, _) in enumerate(spread):
    for b, _ in spread[i + 1:]:
        assert locations2degrees(a.lat, a.lon, b.lat, b.lon) >= sep

smallest = min(all_ev, key=lambda e: e.mw).name
forced = events.select_events(cat, "2000-01-01", "2030-01-01", 9, 10, 700, 100, always_include=[smallest])
assert [e.name for e, _ in forced] == [smallest]

with tempfile.TemporaryDirectory() as d:
    events.write_cmtsolution(chosen[0][1], os.path.join(d, chosen[0][0].name))
    back = events.read_cmtsolution(os.path.join(d, chosen[0][0].name, "CMTSOLUTION"))
    assert back.name == chosen[0][0].name and abs(back.time - chosen[0][0].time) < 0.01
print(f"events: ok ({len(cat)} in file, {len(spread)} kept with {sep:.0f} deg separation)")

# ---------------------------------------------------------------- data processing (code path only)
# ObsPy's example station: 30 s of 100 Hz data with a response. Too short for 22-250 s,
# but it checks response removal, rotation to Z/R/T and the t0 + k*dt sampling.
st, inv = obspy.read(), obspy.read_inventory()
t0 = st[0].stats.starttime + 2.3
out = data.process_station(st.copy(), inv, t0, 45.0, 22.0, 250.0, 1.0)
assert sorted(tr.stats.channel[-1] for tr in out) == ["R", "T", "Z"]
assert all(abs(((tr.stats.starttime - t0) + 0.5) % 1.0 - 0.5) < 1e-6 for tr in out)
print("data processing: ok")

# ---------------------------------------------------------------- kernels and step 05
rng = np.random.default_rng(1)
true = rng.normal(size=(20 + 1) ** 2)
n = 40000
glat = np.degrees(np.arcsin(rng.uniform(-1, 1, n)))     # uniform on the sphere
glon = rng.uniform(-180, 180, n)
r = 1 - 400 / 6371.0
# points written with geocentric coordinates, as SPECFEM does without ellipticity
x = r * np.cos(np.radians(glat)) * np.cos(np.radians(glon))
y = r * np.cos(np.radians(glat)) * np.sin(np.radians(glon))
z = r * np.sin(np.radians(glat))
value = sh.evaluate(true, glat, glon)

with tempfile.TemporaryDirectory() as d:
    surf = os.path.join(d, "d400_kernel_point.surf")
    with open(surf, "wb") as f:
        np.array([n], dtype="<i4").tofile(f)
        np.column_stack([x, y, z, value]).astype("<f4").tofile(f)
    fitted = kernels.surf_to_ylm(surf, lmax=20, ellipticity=False)
    assert sh.correlation(fitted, true) > 0.9999, sh.correlation(fitted, true)

    # step 05 on two copies of the same "event": gradient = 2 x the field
    work = os.path.join(d, "repo")
    shutil.copytree(REPO, work, ignore=shutil.ignore_patterns(".git", "work"))
    cfg = open(os.path.join(work, "config.py")).read().replace("ELLIPTICITY = True", "ELLIPTICITY = False")
    open(os.path.join(work, "config.py"), "w").write(cfg)
    subprocess.run([sys.executable, "05_kernels_to_ylm.py", "400", surf, surf],
                   cwd=work, check=True, capture_output=True)
    out = os.path.join(work, "work", "kernels", "gradient_d400.ylm")
    grad = sh.read_ylm(out)
    assert np.max(np.abs(grad - 2 * fitted)) < 1e-5 * np.max(np.abs(grad))
    assert open(out).readline().split() == ["20"]
print("kernels and step 05: ok")
print("all toolkit tests passed")
