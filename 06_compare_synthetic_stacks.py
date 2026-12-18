"""
STEP 06 - stack the SPECFEM synthetics exactly like the data, and compare the two.

For each event with synthetics (synthetics/<EVENT>/OUTPUT_FILES, copied from Daint):
  1. process the synthetics like the data (band-pass, sampling, rotation to T),
  2. keep only stations that pass the data's quality cuts AND have synthetics,
  3. stack data and synthetics with the same code (stacks.py), each on its own SS.
Then compare:
  - all-events stacks: peaks in both are SS's own ringing or interfering phases
    (the model has them too); peaks only in the data are structure the model lacks,
  - caps: data residual minus synthetic residual, which is what the inversion
    has to explain (the model already holds crust, 3-D mantle and flat 410/660).

Input : synthetics/<EVENT>/OUTPUT_FILES/*.sem.ascii      (forward runs, Daint)
        work/data/<EVENT>/, work/events/<EVENT>/           (steps 01-03)
Output: work/synthetic/data|events/<EVENT>/                synthetics processed like data
        work/compare/stacks.png                            data and synthetic stacks
        work/compare/summary.csv                           residuals: data, synthetic, difference
        work/compare/caps.csv, caps_difference.png         per cap: data minus synthetic
Run   : python 06_compare_synthetic_stacks.py                     (every event in synthetics/)
        python 06_compare_synthetic_stacks.py C201006121926A ...  (chosen events)
"""
import csv
import glob
import os
import shutil
import sys
import numpy as np
import config as C
from discfwi import data, events, stacks, synthetics

SYN_ROOT = "synthetics"
SYN_WORK = os.path.join(C.WORKDIR, "synthetic")
OUT = os.path.join(C.WORKDIR, "compare")
WINDOW_SNR_MIN = getattr(C, "WINDOW_SNR_MIN", 5.0)


def collect(work, name):
    """Stack-ready traces of one event, with the same cuts as step 03b."""
    return stacks.collect_event(os.path.join(work, "events", name), os.path.join(work, "data", name),
                                C.PHASES, C.DIST_MIN, C.DIST_MAX, C.PERIOD_MIN, C.STACK_PERIOD_MAX,
                                snr_min=C.SS_SNR_MIN, cc_min=C.SS_CC_MIN,
                                window_snr_min=WINDOW_SNR_MIN)[0]


# ---------------------------------------------------------------- 1-2. synthetics like data, same stations
names = sys.argv[1:] or sorted(os.path.basename(os.path.dirname(d))
                               for d in glob.glob(os.path.join(SYN_ROOT, "*", "OUTPUT_FILES")))
obs, syn = [], []
for name in names:
    ev = events.read_cmtsolution(os.path.join(C.WORKDIR, "events", name, "CMTSOLUTION"))
    rows = data.read_station_table(os.path.join(C.WORKDIR, "data", name, "stations.csv"))
    st, found = synthetics.process_synthetics(os.path.join(SYN_ROOT, name, "OUTPUT_FILES"), ev, rows,
                                              C.PERIOD_MIN, C.PERIOD_MAX, C.DATA_DT)
    synthetics.write_like_data(st, found, os.path.join(SYN_WORK, "data", name))
    os.makedirs(os.path.join(SYN_WORK, "events", name), exist_ok=True)
    shutil.copy(os.path.join(C.WORKDIR, "events", name, "CMTSOLUTION"), os.path.join(SYN_WORK, "events", name))
    if not found:
        print(f"{name}: no synthetics found in {SYN_ROOT}/{name}/OUTPUT_FILES")
        continue
    cd, cs = collect(C.WORKDIR, name), collect(SYN_WORK, name)
    both = sorted(set(cd["station"]) & set(cs["station"]))
    print(f"{name}: {len(found)} stations with synthetics, {len(both)} pass the cuts in data and synthetics")
    if both:
        obs.append(stacks.subset(cd, np.isin(cd["station"], both)))
        syn.append(stacks.subset(cs, np.isin(cs["station"], both)))
if not obs:
    sys.exit("nothing to compare")

d, s = stacks.merge(obs), stacks.merge(syn)
print(f"all: {len(obs)} events, {len(d['y'])} traces in both stacks")
rd = stacks.analyse(d, C.PHASES, n_boot=C.N_BOOTSTRAP)
rs = stacks.analyse(s, C.PHASES, n_boot=C.N_BOOTSTRAP)

# ---------------------------------------------------------------- 3a. all-events stacks
os.makedirs(OUT, exist_ok=True)
with open(os.path.join(OUT, "summary.csv"), "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["phase", "n_traces", "n_events", "data_residual_s", "data_std_s", "data_amp", "data_seen",
                "syn_residual_s", "syn_std_s", "syn_amp", "syn_seen", "data_minus_syn_s"])
    for p in C.PHASES:
        a, b = rd[p], rs[p]
        w.writerow([p, a["n"], len(obs), round(a["residual"], 2), round(a["residual_std"], 2), round(a["amp"], 4),
                    a["seen"], round(b["residual"], 2), round(b["residual_std"], 2), round(b["amp"], 4), b["seen"],
                    round(a["residual"] - b["residual"], 2)])
        print(f"  {p}: data {a['residual']:+5.1f} +- {a['residual_std']:.1f} s (amp {a['amp']:.3f}), "
              f"synthetics {b['residual']:+5.1f} +- {b['residual_std']:.1f} s (amp {b['amp']:.3f}), "
              f"data - synthetics {a['residual'] - b['residual']:+5.1f} s")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
fig, axes = plt.subplots(len(C.PHASES), 1, figsize=(12, 3.6 * len(C.PHASES)), squeeze=False)
for ax, p in zip(axes[:, 0], C.PHASES):
    a, b = rd[p], rs[p]
    ax.fill_between(stacks.TAU, a["lo"], a["hi"], color="0.8", label="data, bootstrap 95%")
    ax.plot(stacks.TAU, a["stack"], "k", lw=1.2, label="data")
    ax.plot(stacks.TAU, b["stack"], "tab:red", lw=1.2, label="synthetics (S20RTS + CRUST2.0, flat 410/660)")
    ax.axvline(a["t_pred"], color="tab:blue", ls="--", lw=1, label=f"PREM {p}")
    ax.set(xlim=(stacks.TAU[0], stacks.TAU[-1]), ylim=(-0.15, 0.15), ylabel="/ SS",
           title=f"{p} moveout: data {a['residual']:+.1f} s, synthetics {b['residual']:+.1f} s, "
                 f"{len(d['y'])} traces from {len(obs)} events")
    ax.legend(fontsize=8, loc="lower left", ncol=2)
axes[-1, 0].set_xlabel("time relative to SS (s)")
fig.tight_layout()
fig.savefig(os.path.join(OUT, "stacks.png"), dpi=130)
plt.close(fig)

# ---------------------------------------------------------------- 3b. caps: data minus synthetics
if C.REGION is not None:
    nb = min(C.N_BOOTSTRAP, 100)
    cd = {(r["lat"], r["lon"]): r for r in stacks.caps(d, C.REGION, C.PHASES, C.CAP_RADIUS, C.CAP_SPACING,
                                                       C.CAP_MIN_TRACES, n_boot=nb)}
    cs = {(r["lat"], r["lon"]): r for r in stacks.caps(s, C.REGION, C.PHASES, C.CAP_RADIUS, C.CAP_SPACING,
                                                       C.CAP_MIN_TRACES, n_boot=nb)}
    rows = []
    for key in sorted(set(cd) & set(cs)):
        a, b = cd[key], cs[key]
        row = dict(lat=key[0], lon=key[1], n=a["n"])
        for p in C.PHASES:
            row[f"{p}_data"] = a[f"{p}_residual"]
            row[f"{p}_syn"] = b[f"{p}_residual"]
            row[f"{p}_residual"] = round(a[f"{p}_residual"] - b[f"{p}_residual"], 2)    # data minus synthetics
            row[f"{p}_std"] = round(float(np.hypot(a[f"{p}_std"], b[f"{p}_std"])), 2)
            row[f"{p}_seen"] = bool(a[f"{p}_seen"] and b[f"{p}_seen"])
        rows.append(row)
    if rows:
        with open(os.path.join(OUT, "caps.csv"), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
        stacks.plot_caps(rows, C.PHASES, C.REGION, os.path.join(OUT, "caps_difference.png"),
                         what="data minus synthetics")
    print(f"caps in both: {len(rows)}")
print(f"written to {OUT}/")
