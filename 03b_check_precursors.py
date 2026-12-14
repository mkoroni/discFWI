"""
STEP 03b - are the SS precursors visible in the data? (no SPECFEM needed)

For one event, data only:
  1. transverse traces, 110-160 deg, aligned on the observed SS
     (largest peak within +-20 s of the PREM SS time; this also fixes polarity)
  2. each trace normalised by its SS amplitude; traces with a weak SS are dropped
  3. two stacks, each with a moveout correction to 135 deg:
     one that lines up S670S, one that lines up S400S (PREM times relative to SS)
  4. figure: record section + both stacks, with the PREM precursor times

Input : work/data/<EVENT>/proc.mseed, stations.csv   (step 03)
Output: work/data/<EVENT>/precursor_stack.png
Run   : python 03b_check_precursors.py C201704282023A

A precursor is "seen" if the stack has a peak near the PREM time that is clearly
above the stack's standard error band. This says nothing about topography yet;
it says whether the measurement in step 04 has a chance.
"""
import os
import sys
import numpy as np
import obspy
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import config as C
from discfwi import events, data, measure

SS_SNR_MIN = 3.0            # SS amplitude / noise rms; weaker traces are dropped
REF_DIST = 135.0            # moveout correction to this distance (deg)
TAU = np.arange(-320.0, 41.0, 1.0)   # time relative to the observed SS (s)

event = sys.argv[1]
ev = events.read_cmtsolution(os.path.join(C.WORKDIR, "events", event, "CMTSOLUTION"))
obs = obspy.read(os.path.join(C.WORKDIR, "data", event, "proc.mseed"))
stations = data.read_station_table(os.path.join(C.WORKDIR, "data", event, "stations.csv"))


def relative_to_ss(phase, dist):
    """PREM time of `phase` minus PREM time of SS (s)."""
    return measure.predicted_arrival(phase, ev.depth_km, dist) - measure.predicted_arrival("SS", ev.depth_km, dist)


ref = {p: relative_to_ss(C.PHASES[p], REF_DIST) for p in C.PHASES}
traces, dists, corr = [], [], {p: [] for p in C.PHASES}
skipped = {}
for s in stations:
    d = s["dist_deg"]
    st = obs.select(network=s["net"], station=s["sta"], component="T")
    if not (C.DIST_MIN <= d <= C.DIST_MAX) or len(st) == 0:
        skipped["distance / no T"] = skipped.get("distance / no T", 0) + 1
        continue
    tr = st[0]
    t = (tr.stats.starttime - ev.time) + tr.times()
    t_ss = measure.predicted_arrival("SS", ev.depth_km, d)
    win = (t > t_ss - 20) & (t < t_ss + 20)
    if win.sum() < 10:
        skipped["SS outside record"] = skipped.get("SS outside record", 0) + 1
        continue
    k = np.argmax(np.abs(tr.data[win]))
    t_ss_obs, amp = t[win][k], tr.data[win][k]
    t_first = measure.first_arrival(ev.depth_km, d)
    noise = tr.data[(t > t_first - 250) & (t < t_first - 20)]
    if noise.size == 0 or abs(amp) < SS_SNR_MIN * np.sqrt(np.mean(noise ** 2)):
        skipped["weak SS"] = skipped.get("weak SS", 0) + 1
        continue
    traces.append(np.interp(TAU, t - t_ss_obs, tr.data / amp, left=np.nan, right=np.nan))
    dists.append(d)
    for p in C.PHASES:
        corr[p].append(ref[p] - relative_to_ss(C.PHASES[p], d))   # shift that moves the precursor to REF_DIST

n = len(traces)
print(f"{event}: {n} traces used, skipped {skipped}")
if n == 0:
    sys.exit("nothing to stack")
traces, dists = np.array(traces), np.array(dists)

fig, axes = plt.subplots(1, 3, figsize=(14, 6), gridspec_kw={"width_ratios": [1.3, 1, 1]})
ax = axes[0]
order = np.argsort(dists)
gain = 0.5 * (dists.max() - dists.min() + 1) / max(n, 1) / 0.1     # precursors ~10% of SS
for i in order:
    ax.plot(TAU, dists[i] + gain * np.clip(traces[i], -0.3, 0.3), "k", lw=0.4)
dd = np.linspace(C.DIST_MIN, C.DIST_MAX, 30)
for p, col in zip(C.PHASES, ["tab:red", "tab:blue"]):
    ax.plot([relative_to_ss(C.PHASES[p], x) for x in dd], dd, color=col, lw=1, label=f"PREM {p}")
ax.set_xlabel("time relative to observed SS (s)"); ax.set_ylabel("distance (deg)")
ax.set_title(f"{event}: {n} transverse traces (clipped at 0.3 x SS)", fontsize=10)
ax.legend(fontsize=8, loc="lower left")

for ax, p, col in zip(axes[1:], C.PHASES, ["tab:red", "tab:blue"]):
    shifted = np.array([np.interp(TAU, TAU + c, tr_, left=np.nan, right=np.nan) for tr_, c in zip(traces, corr[p])])
    mean = np.nanmean(shifted, axis=0)
    err = np.nanstd(shifted, axis=0) / np.sqrt(np.sum(~np.isnan(shifted), axis=0))
    ax.fill_between(TAU, mean - 2 * err, mean + 2 * err, color="0.8", label="2 standard errors")
    ax.plot(TAU, mean, "k", lw=1)
    ax.axvline(ref[p], color=col, ls="--", label=f"PREM {p} at {REF_DIST:.0f} deg")
    ax.set_xlim(-300, -100); ax.set_ylim(-0.15, 0.15)
    ax.set_xlabel("time relative to SS (s)"); ax.set_title(f"stack, moveout for {p}", fontsize=10)
    ax.legend(fontsize=8, loc="lower left")
    i = np.argmin(np.abs(TAU - ref[p]))
    seg = slice(max(i - 15, 0), i + 16)
    k = seg.start + int(np.nanargmax(np.abs(mean[seg])))
    print(f"  {p}: stack peak {mean[k]:+.3f} x SS at {TAU[k] - ref[p]:+.0f} s from PREM, "
          f"2 standard errors {2 * err[k]:.3f}")
fig.tight_layout()
out = os.path.join(C.WORKDIR, "data", event, "precursor_stack.png")
fig.savefig(out, dpi=130)
print(f"  figure: {out}")
