"""
STEP 03e - show the single waveforms: Z, R and T per station, for a few events.

For each event, one figure. Each row is one station; stations are picked at
distances spread over the range. Columns:
  Z, R, T : processed displacement (PERIOD_MIN - PERIOD_MAX s, as in proc.mseed),
            all three divided by the station's largest value, so the components
            keep their relative size. Lines: PREM times of the main phases.
  T zoom  : the SS window on T, band-passed like the stacks (PERIOD_MIN -
            STACK_PERIOD_MAX s), divided by SS, y-limits +-20% of SS, so you can
            see what a precursor of 2-3% of SS has to compete with.

Events: by default four processed events that span magnitude and depth
(largest Mw, smallest Mw, deepest, shallowest), each with at least 50 stations.

Input : work/data/<EVENT>/proc.mseed, stations.csv     (step 03)
Output: work/waveforms/<EVENT>.png
Run   : python 03e_plot_waveforms.py                   (four events picked for you)
        python 03e_plot_waveforms.py C201006121926A    (chosen events)
"""
import glob
import os
import sys
import numpy as np
import obspy
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import config as C
from discfwi import data, events
from discfwi.measure import taup
from discfwi.processing import bandpass

N_STATIONS = 5                      # rows per figure
MIN_STATIONS = 50                   # events offered by default need this many stations
PHASES = {                          # PREM phases marked on each component
    "Z": ["P", "Pdiff", "PKIKP", "PP", "P^400P", "P^670P"],
    "R": ["P", "Pdiff", "PP", "SKS", "SKKS", "S", "Sdiff", "SS"],
    "T": ["S", "Sdiff", "ScS", "SS", "S^400S", "S^670S", "SSS"],
}
PRECURSORS = ("P^400P", "P^670P", "S^400S", "S^670S")
ZOOM = (-300.0, 80.0)               # s around SS for the zoom column
ZOOM_YLIM = 0.2                     # zoom y-limits: +-20% of SS


def arrivals(depth_km, dist, names):
    """{phase: time after origin} for the first arrival of each phase that exists."""
    out = {}
    for a in taup().get_travel_times(source_depth_in_km=depth_km, distance_in_degree=dist,
                                     phase_list=names):
        out.setdefault(a.name, a.time)
    return out


def pick_events():
    """Largest Mw, smallest Mw, deepest and shallowest processed event (at least MIN_STATIONS)."""
    found = []
    for f in glob.glob(os.path.join(C.WORKDIR, "data", "*", "proc.mseed")):
        d = os.path.dirname(f)
        name = os.path.basename(d)
        n = len(data.read_station_table(os.path.join(d, "stations.csv")))
        cmt = os.path.join(C.WORKDIR, "events", name, "CMTSOLUTION")
        if n >= MIN_STATIONS and os.path.exists(cmt):
            found.append(events.read_cmtsolution(cmt))
    picks = []
    for key, largest in (("mw", True), ("mw", False), ("depth_km", True), ("depth_km", False)):
        for ev in sorted(found, key=lambda e: getattr(e, key), reverse=largest):
            if ev.name not in picks:
                picks.append(ev.name)
                break
    return picks


def pick_stations(rows, st):
    """N_STATIONS stations with Z, R and T, as evenly spread in distance as possible."""
    full = [r for r in rows if C.DIST_MIN <= r["dist_deg"] <= C.DIST_MAX
            and len(st.select(network=r["net"], station=r["sta"])) >= 3]
    if not full:
        return []
    targets = np.linspace(min(r["dist_deg"] for r in full), max(r["dist_deg"] for r in full), N_STATIONS)
    chosen = []
    for t in targets:
        r = min((r for r in full if r not in chosen), key=lambda r: abs(r["dist_deg"] - t), default=None)
        if r is not None:
            chosen.append(r)
    return sorted(chosen, key=lambda r: r["dist_deg"])


def plot_event(name):
    ev = events.read_cmtsolution(os.path.join(C.WORKDIR, "events", name, "CMTSOLUTION"))
    data_dir = os.path.join(C.WORKDIR, "data", name)
    st = obspy.read(os.path.join(data_dir, "proc.mseed"))
    stations = pick_stations(data.read_station_table(os.path.join(data_dir, "stations.csv")), st)
    if not stations:
        print(f"{name}: no station with all three components")
        return

    fig, axes = plt.subplots(len(stations), 4, figsize=(18, 2.3 * len(stations) + 1.2), squeeze=False,
                             gridspec_kw=dict(width_ratios=[1, 1, 1, 0.8]))
    fig.suptitle(f"{name}   Mw {ev.mw:.1f}   depth {ev.depth_km:.0f} km   "
                 f"({ev.lat:.1f}, {ev.lon:.1f})", fontsize=12)
    all_names = sorted({p for v in PHASES.values() for p in v})

    for row, r in enumerate(stations):
        arr = arrivals(ev.depth_km, r["dist_deg"], all_names)
        first = min(arr.get("P", np.inf), arr.get("Pdiff", np.inf), arr.get("PKIKP", np.inf))
        t_ss = arr.get("SS")
        if t_ss is None or not np.isfinite(first):
            continue
        win = (first - 120.0, t_ss + 300.0)
        traces = {}
        for comp in "ZRT":
            tr = st.select(network=r["net"], station=r["sta"], component=comp)[0]
            t = (tr.stats.starttime - ev.time) + tr.times()
            traces[comp] = (t, tr)
        inside = {c: (t >= win[0]) & (t <= win[1]) for c, (t, tr) in traces.items()}
        scale = max(np.max(np.abs(tr.data[inside[c]])) for c, (t, tr) in traces.items())

        for col, comp in enumerate("ZRT"):
            a = axes[row, col]
            t, tr = traces[comp]
            a.plot(t[inside[comp]], tr.data[inside[comp]] / scale, "k", lw=0.6)
            for p in PHASES[comp]:
                if p in arr and win[0] <= arr[p] <= win[1]:
                    pre = p in PRECURSORS
                    a.axvline(arr[p], color="tab:blue" if p[0] == "P" else "tab:red",
                              lw=0.8, ls="--" if pre else "-", alpha=0.7)
                    a.text(arr[p], 1.02, p, rotation=90, fontsize=6, va="bottom", ha="center",
                           transform=a.get_xaxis_transform())
            a.set(xlim=win, ylim=(-1.1, 1.1))
            if row == 0:
                a.set_title(comp, pad=28)
            if col == 0:
                a.set_ylabel(f"{r['net']}.{r['sta']}\n{r['dist_deg']:.0f} deg, baz {r['baz_deg']:.0f}", fontsize=8)
            if row == len(stations) - 1:
                a.set_xlabel("time after origin (s)")

        # zoom: SS window on T, stacking band, divided by SS
        a = axes[row, 3]
        t, tr = traces["T"]
        trz = bandpass(tr.copy(), C.PERIOD_MIN, C.STACK_PERIOD_MAX)
        near = np.abs(t - t_ss) <= 20.0
        ss_amp = trz.data[near][np.argmax(np.abs(trz.data[near]))]
        rel = t - t_ss
        z = (rel >= ZOOM[0]) & (rel <= ZOOM[1])
        a.plot(rel[z], trz.data[z] / ss_amp, "k", lw=0.7)
        for p in ("S^400S", "S^670S"):
            if p in arr:
                a.axvline(arr[p] - t_ss, color="tab:red", ls="--", lw=0.8)
                a.text(arr[p] - t_ss, 1.02, p, rotation=90, fontsize=6, va="bottom", ha="center",
                       transform=a.get_xaxis_transform())
        a.axhspan(-0.03, 0.03, color="tab:orange", alpha=0.15, lw=0)   # size of a typical precursor
        a.set(xlim=ZOOM, ylim=(-ZOOM_YLIM, ZOOM_YLIM))
        if row == 0:
            a.set_title(f"T zoom, {C.PERIOD_MIN:.0f}-{C.STACK_PERIOD_MAX:.0f} s, / SS\n"
                        f"(orange: +-3% of SS)", pad=28, fontsize=9)
        if row == len(stations) - 1:
            a.set_xlabel("time relative to PREM SS (s)")

    fig.tight_layout()
    out = os.path.join(C.WORKDIR, "waveforms", f"{name}.png")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    fig.savefig(out, dpi=110)
    plt.close(fig)
    print(f"{name}: Mw {ev.mw:.1f}, depth {ev.depth_km:.0f} km, {len(stations)} stations -> {out}")


names = sys.argv[1:] or pick_events()
for name in names:
    plot_event(name)
