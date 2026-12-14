"""
STEP 01 - pick earthquakes and write their CMTSOLUTION files.

Input : the GCMT catalogue (NDK) named in config.GCMT_NDK
        With config.REGION set, only events whose SS waves can bounce inside the region.
Output: work/events/<EVENT>/CMTSOLUTION   -> SPECFEM DATA/
        work/events/events.csv
Run   : python 01_select_events.py
"""
import csv
import os
import config as C
from discfwi import events

catalog = events.load_catalog(C.GCMT_NDK)
print(f"{len(catalog)} events in the catalogue")

chosen = events.select_events(catalog, C.START_TIME, C.END_TIME, C.MW_MIN, C.MW_MAX,
                              C.DEPTH_MAX_KM, C.MAX_EVENTS,
                              min_separation_deg=C.MIN_EVENT_SEPARATION_DEG,
                              always_include=C.ALWAYS_INCLUDE,
                              region=C.REGION, dist_min=C.DIST_MIN, dist_max=C.DIST_MAX)

out_dir = os.path.join(C.WORKDIR, "events")
os.makedirs(out_dir, exist_ok=True)
with open(os.path.join(out_dir, "events.csv"), "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["event", "centroid_time", "lat", "lon", "depth_km", "mw"])
    for e, ev in chosen:
        events.write_cmtsolution(ev, os.path.join(out_dir, e.name))
        w.writerow([e.name, str(e.time), e.lat, e.lon, e.depth_km, e.mw])
        print(f"  {e.name}  Mw {e.mw:.1f}  depth {e.depth_km:3.0f} km  ({e.lat:6.1f}, {e.lon:7.1f})")
print(f"{len(chosen)} events -> {out_dir}/")
