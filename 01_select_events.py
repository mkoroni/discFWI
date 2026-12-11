"""
01_select_events.py - pick earthquakes and write their CMTSOLUTION files.

Input : the GCMT catalogue (NDK format) named in config.GCMT_NDK
Output: work/events/<EVENT>/CMTSOLUTION   (ready to copy to SPECFEM DATA/)
        work/events/events.csv            (one line per selected event)

Run   : python 01_select_events.py
"""
import os
import csv
import obspy
import config as C

out_dir = os.path.join(C.WORKDIR, "events")
os.makedirs(out_dir, exist_ok=True)

catalog = obspy.read_events(C.GCMT_NDK)
print(f"{len(catalog)} events in {C.GCMT_NDK}")

start = obspy.UTCDateTime(C.START_TIME)
end = obspy.UTCDateTime(C.END_TIME)

selected = []
for ev in catalog:
    centroid = ev.preferred_origin()          # GCMT centroid
    mw = ev.preferred_magnitude().mag         # Mw from the moment tensor
    depth_km = centroid.depth / 1000.0
    if start <= centroid.time <= end and C.MW_MIN <= mw <= C.MW_MAX and depth_km <= C.DEPTH_MAX_KM:
        selected.append((mw, ev))

# largest events first, keep at most MAX_EVENTS
selected.sort(key=lambda x: -x[0])
selected = selected[:C.MAX_EVENTS]

rows = []
for mw, ev in selected:
    name = str(ev.resource_id).split("/")[-2]          # e.g. C201704282023A
    folder = os.path.join(out_dir, name)
    os.makedirs(folder, exist_ok=True)
    ev.write(os.path.join(folder, "CMTSOLUTION"), format="CMTSOLUTION")
    o = ev.preferred_origin()
    rows.append([name, str(o.time), o.latitude, o.longitude, o.depth / 1000.0, mw])

with open(os.path.join(out_dir, "events.csv"), "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["event", "centroid_time", "lat", "lon", "depth_km", "mw"])
    w.writerows(rows)

print(f"selected {len(rows)} events -> {out_dir}/")
for r in rows:
    print(f"  {r[0]}  Mw {r[5]:.1f}  depth {r[4]:.0f} km")
