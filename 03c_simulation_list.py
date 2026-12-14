"""
STEP 03c - the simulation list: which events to run on Daint, and in which order.

For every processed event: number of stations with a bounce point in the region,
whether the precursors are seen in its own stack (if step 03b was run), and the
SPECFEM input files ready to copy to Daint. Events are listed with the most
stations first; that is the suggested order of the forward runs.

Input : work/events/<EVENT>/CMTSOLUTION, STATIONS; work/data/<EVENT>/stations.csv
        work/stacks/summary.csv (optional, from step 03b)
Output: work/simulation_list.csv
        work/coverage.png                          bounce points of all events
        work/specfem_inputs/<EVENT>/CMTSOLUTION, STATIONS   -> Daint DATA/
Run   : python 03c_simulation_list.py
"""
import csv
import glob
import os
import shutil
import numpy as np
import config as C
from discfwi import events, data, geometry, plotting

NODE_HOURS_PER_EVENT = (1.0, 2.0)       # forward run, estimate from the PREM test (PLAN.md)

summary = {}
f = os.path.join(C.WORKDIR, "stacks", "summary.csv")
if os.path.exists(f):
    for r in csv.DictReader(open(f)):
        summary[(r["event"], r["phase"])] = r["seen"]

rows, points = [], []
for table in sorted(glob.glob(os.path.join(C.WORKDIR, "data", "*", "stations.csv"))):
    name = os.path.basename(os.path.dirname(table))
    ev = events.read_cmtsolution(os.path.join(C.WORKDIR, "events", name, "CMTSOLUTION"))
    st = data.read_station_table(table)
    if not st:
        continue
    out = os.path.join(C.WORKDIR, "specfem_inputs", name)
    os.makedirs(out, exist_ok=True)
    for fname in ("CMTSOLUTION", "STATIONS"):
        shutil.copy(os.path.join(C.WORKDIR, "events", name, fname), out)
    rows.append(dict(event=name, centroid_time=str(ev.time)[:19], lat=round(ev.lat, 2), lon=round(ev.lon, 2),
                     depth_km=round(ev.depth_km, 1), mw=round(ev.mw, 2), n_stations=len(st),
                     dist_range=f"{min(s['dist_deg'] for s in st):.0f}-{max(s['dist_deg'] for s in st):.0f}",
                     S670S_seen=summary.get((name, "S670S"), ""), S400S_seen=summary.get((name, "S400S"), "")))
    points += [(s["mid_lon"], s["mid_lat"], len(rows) - 1) for s in st]

rows.sort(key=lambda r: -r["n_stations"])
with open(os.path.join(C.WORKDIR, "simulation_list.csv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)

print(f"{len(rows)} events, {len(points)} source-station pairs")
print(f"{'event':16s} {'Mw':>4s} {'stations':>8s}  dist     S670S  S400S")
for r in rows:
    print(f"{r['event']:16s} {r['mw']:4.1f} {r['n_stations']:8d}  {r['dist_range']:7s}  {r['S670S_seen']:5s}  {r['S400S_seen']:5s}")
lo, hi = NODE_HOURS_PER_EVENT
print(f"forward runs: about {lo * len(rows):.0f}-{hi * len(rows):.0f} node hours for all {len(rows)} events (estimate)")

# coverage map: bounce points coloured by event, the region circle, the sources
import matplotlib.pyplot as plt
clon = C.REGION[1] if C.REGION is not None else 0.0
fig, ax, kw = plotting._axes(clon)
x, y, k = np.array(points).T
ax.scatter(plotting.wrap(x, clon), y, c=k, cmap="tab20", s=6, **kw)
for r in rows:
    ax.plot(plotting.wrap(r["lon"], clon), r["lat"], "k*", ms=9, **kw)
if C.REGION is not None:
    ring = [geometry.destination(C.REGION[0], C.REGION[1], az, C.REGION[2]) for az in range(0, 361, 5)]
    ax.plot(plotting.wrap([p[1] for p in ring], clon), [p[0] for p in ring], "r-", lw=1, **kw)
ax.set_title(f"SS bounce points of {len(rows)} events ({len(points)} pairs); stars = sources")
fig.savefig(os.path.join(C.WORKDIR, "coverage.png"), dpi=150, bbox_inches="tight")
print(f"written {C.WORKDIR}/simulation_list.csv, {C.WORKDIR}/coverage.png, {C.WORKDIR}/specfem_inputs/")
