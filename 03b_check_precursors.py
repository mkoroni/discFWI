"""
STEP 03b - SS-precursor stacks from the data alone (no SPECFEM needed).

Established method (Shearer 1993; Flanagan & Shearer 1998), see discfwi/stacks.py:
transverse traces at DIST_MIN-DIST_MAX, filtered to PERIOD_MIN-STACK_PERIOD_MAX,
aligned on SS by cross-correlation and normalised to SS, stacked along PREM
moveout for S400S and S670S, times measured against the stacked SS pulse,
uncertainties by bootstrap, detection tested against random-polarity null stacks.

  per event       : does this event show precursors?
  all events      : the whole region, most traces
  caps            : common-midpoint caps of CAP_RADIUS deg: the classic precursor map

Input : work/data/<EVENT>/proc.mseed, stations.csv   (step 03)
Output: work/data/<EVENT>/precursor_stack.png
        work/stacks/all_events.png, caps.png, caps.csv, summary.csv
Run   : python 03b_check_precursors.py all            (every processed event)
        python 03b_check_precursors.py EVENT1 EVENT2  (some events)

Residual = observed minus PREM SdS-SS time; negative = earlier = deeper reflector.
No crust or 3-D velocity corrections: residuals are not yet topography.
"""
import csv
import glob
import os
import sys
import config as C
from discfwi import stacks

names = sys.argv[1:]
if not names or names == ["all"]:
    names = sorted(os.path.basename(os.path.dirname(f))
                   for f in glob.glob(os.path.join(C.WORKDIR, "data", "*", "proc.mseed")))
out_dir = os.path.join(C.WORKDIR, "stacks")
os.makedirs(out_dir, exist_ok=True)
summary = []


def report(label, c, filename):
    res = stacks.analyse(c, C.PHASES, n_boot=C.N_BOOTSTRAP)
    stacks.plot_stacks(c, res, C.PHASES, C.DIST_MIN, C.DIST_MAX, label, filename)
    for p, r in res.items():
        print(f"  {p}: residual {r['residual']:+5.1f} +- {r['residual_std']:.1f} s, "
              f"amplitude {r['amp']:.3f} x SS, p = {r['p_value']:.3f}, {'seen' if r['seen'] else 'NOT seen'}")
        summary.append(dict(event=label, phase=p, n_traces=r["n"], residual_s=round(r["residual"], 2),
                            residual_std_s=round(r["residual_std"], 2), amplitude=round(r["amp"], 4),
                            p_value=round(r["p_value"], 3), seen=r["seen"]))


collections = []
for name in names:
    c, skipped = stacks.collect_event(os.path.join(C.WORKDIR, "events", name), os.path.join(C.WORKDIR, "data", name),
                                      C.PHASES, C.DIST_MIN, C.DIST_MAX, C.PERIOD_MIN, C.STACK_PERIOD_MAX,
                                      snr_min=C.SS_SNR_MIN, cc_min=C.SS_CC_MIN,
                                      window_snr_min=getattr(C, "WINDOW_SNR_MIN", 5.0))
    print(f"{name}: {len(c['y'])} traces used, skipped {skipped}")
    if len(c["y"]) >= 10:
        report(name, c, os.path.join(C.WORKDIR, "data", name, "precursor_stack.png"))
    if len(c["y"]):
        collections.append(c)

if collections:
    allc = stacks.merge(collections)
    print(f"all {len(collections)} events: {len(allc['y'])} traces")
    report("all", allc, os.path.join(out_dir, "all_events.png"))

    if C.REGION is not None:
        rows = stacks.caps(allc, C.REGION, C.PHASES, C.CAP_RADIUS, C.CAP_SPACING, C.CAP_MIN_TRACES)
        print(f"caps of {C.CAP_RADIUS:.0f} deg with at least {C.CAP_MIN_TRACES} traces: {len(rows)}")
        if rows:
            with open(os.path.join(out_dir, "caps.csv"), "w", newline="") as f:
                w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
                w.writeheader()
                w.writerows(rows)
            stacks.plot_caps(rows, C.PHASES, C.REGION, os.path.join(out_dir, "caps.png"))

if summary:
    with open(os.path.join(out_dir, "summary.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(summary[0].keys()))
        w.writeheader()
        w.writerows(summary)
