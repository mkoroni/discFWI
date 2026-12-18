"""
sections.py - record sections and vespagrams of one event, to check by eye
whether the SS (or PP) precursors are in the data.

Time is always relative to the predicted (PREM) main phase at each station:
SS (or PP) sits at 0, and a precursor sits at a nearly constant negative time.

Record section: traces averaged in 1-degree distance bins, plotted against
distance, with the PREM times of the precursors and of phases that can get in
the way (SKKS, ScSScS for SS; PKP, Pdiff for PP).

Vespagram (slant stack): the traces summed along lines of slowness relative to
the main phase, ds (s/deg), around a reference distance (cf. Rost & Thomas 2002,
Rev. Geophys.). Energy that is really a precursor sits at its PREM time AND
its PREM slowness. Linear stack and 4th-root stack (sharper, not amplitude-true).
At 22-75 s the slowness resolution is coarse (about period / aperture, roughly
0.5-1 s/deg for 50 degrees of distance), so the vespagram mainly separates
precursors from phases with very different slowness (SKKS, ScSScS, PKP).
"""
import os
import numpy as np
import obspy
from . import events, data
from .measure import taup
from .processing import bandpass

FAMILIES = {
    "SS": dict(main="SS", component="T",
               phases=["S^220S", "S^400S", "S^670S", "sSS", "SKKS", "ScSScS", "Sdiff"]),
    "PP": dict(main="PP", component="Z",     # PP precursors are P waves: vertical (R also works)
               phases=["P^400P", "P^670P", "pPP", "PKIKP", "PKiKP", "PKP", "Pdiff", "PcPPcP"]),
}
TAU = np.arange(-450.0, 151.0, 1.0)            # s, time relative to the predicted main phase
SLOWNESS = np.arange(-1.5, 1.0001, 0.02)       # s/deg, relative to the main phase
MAIN_WIN = 20.0                                # s, main-phase window for its amplitude
NOISE_WIN = (250.0, 750.0)                     # s after the origin: before any arrival at >= 110 deg
SNR_MIN = 3.0                                  # main-phase amplitude / noise rms
GAIN = 6.0                                     # record section: degrees of offset per 1 x main phase
CLIP = 0.15                                    # record section: clip at 15% of the main phase


def phase_times(family, depth_km, dists):
    """PREM times relative to the main phase, {phase: array over dists} (NaN where absent),
    and the relative slowness of each phase at the middle distance."""
    fam = FAMILIES[family]
    names = [fam["main"]] + fam["phases"]
    times = {p: np.full(len(dists), np.nan) for p in names}
    slow = {}
    mid = len(dists) // 2
    for k, d in enumerate(dists):
        first = {}
        for a in taup().get_travel_times(source_depth_in_km=depth_km, distance_in_degree=float(d),
                                         phase_list=names):
            first.setdefault(a.name, a)                # first arrival of each phase
        if fam["main"] not in first:
            continue
        main = first[fam["main"]]
        for p, a in first.items():
            times[p][k] = a.time - main.time
            if k == mid:
                slow[p] = a.ray_param_sec_degree - main.ray_param_sec_degree
    return times, slow


def load_traces(event_dir, data_dir, family, band, dist_min, dist_max):
    """Traces of one event on TAU, each divided by its signed main-phase amplitude
    (so the main phase is positive everywhere). Returns a dict and skip reasons."""
    fam = FAMILIES[family]
    ev = events.read_cmtsolution(os.path.join(event_dir, "CMTSOLUTION"))
    st = obspy.read(os.path.join(data_dir, "proc.mseed"))
    rows = [r for r in data.read_station_table(os.path.join(data_dir, "stations.csv"))
            if dist_min <= r["dist_deg"] <= dist_max]
    if not rows:
        return dict(event=ev, y=np.zeros((0, len(TAU))), dist=np.zeros(0)), {}

    grid = np.arange(np.floor(min(r["dist_deg"] for r in rows)),
                     np.ceil(max(r["dist_deg"] for r in rows)) + 1.0, 1.0)
    t_main = np.array([taup().get_travel_times(source_depth_in_km=ev.depth_km, distance_in_degree=float(d),
                                               phase_list=[fam["main"]])[0].time for d in grid])
    x_all, noise_all, dist_all, skipped = [], [], [], {}

    def skip(reason):
        skipped[reason] = skipped.get(reason, 0) + 1

    for r in rows:
        sel = st.select(network=r["net"], station=r["sta"], component=fam["component"])
        if len(sel) == 0 or not np.all(np.isfinite(sel[0].data)):
            skip(f"no good {fam['component']}")
            continue
        tr = bandpass(sel[0].copy(), *band)
        t = (tr.stats.starttime - ev.time) + tr.times()
        x = np.interp(TAU + np.interp(r["dist_deg"], grid, t_main), t, tr.data, left=np.nan, right=np.nan)
        quiet = (t >= NOISE_WIN[0]) & (t <= NOISE_WIN[1])
        if np.any(np.isnan(x)) or not quiet.any():
            skip("record too short")
            continue
        x_all.append(x)
        noise_all.append(np.sqrt(np.mean(tr.data[quiet] ** 2)))
        dist_all.append(r["dist_deg"])
    if not x_all:
        return dict(event=ev, y=np.zeros((0, len(TAU))), dist=np.zeros(0)), skipped

    # signed amplitude of each trace: least-squares fit to the event's main-phase pulse.
    # Start from the cleanest trace (largest peak / noise), then use the stack of all traces.
    x_all, noise_all, dist_all = np.array(x_all), np.array(noise_all), np.array(dist_all)
    near = np.abs(TAU) <= MAIN_WIN
    peak = np.max(np.abs(x_all[:, near]), axis=1)
    ref = x_all[np.argmax(peak / np.maximum(noise_all, 1e-30)), near]
    for _ in range(3):
        ref = ref / np.max(np.abs(ref))                # unit peak: amp is then the peak amplitude in m
        amp = x_all[:, near] @ ref / (ref @ ref)
        ref = np.mean(x_all[:, near] / amp[:, None], axis=0)
    if ref[np.argmax(np.abs(ref))] < 0:               # convention: the largest peak of the main phase is positive
        amp = -amp
    good = (noise_all > 0) & (np.abs(amp) >= SNR_MIN * noise_all)
    if (~good).any():
        skipped[f"weak {fam['main']}"] = int((~good).sum())
    return dict(event=ev, y=x_all[good] / amp[good, None], dist=dist_all[good]), skipped


def distance_bins(y, dist, width=1.0):
    """Mean trace in each distance bin: (bin centres, mean traces, counts)."""
    edges = np.arange(np.floor(dist.min()), np.ceil(dist.max()) + width, width)
    centres, means, counts = [], [], []
    for a, b in zip(edges[:-1], edges[1:]):
        inside = (dist >= a) & (dist < b)
        if inside.any():
            centres.append(0.5 * (a + b))
            means.append(y[inside].mean(axis=0))
            counts.append(int(inside.sum()))
    return np.array(centres), np.array(means), np.array(counts)


def vespagram(y, dist, ref_dist, slowness=SLOWNESS, nth=1):
    """Slant stack V[k, j] = mean over traces of y_i(TAU_j + slowness_k * (dist_i - ref_dist)),
    with an n-th root stack if nth > 1. Linear interpolation; zero outside the window."""
    dt = TAU[1] - TAU[0]
    yr = np.sign(y) * np.abs(y) ** (1.0 / nth)
    yr = np.concatenate([yr, np.zeros((len(y), 1))], axis=1)     # last column: zero padding
    zero = yr.shape[1] - 1
    rows = np.arange(len(y))[:, None]
    out = np.zeros((len(slowness), len(TAU)))
    for k, s in enumerate(slowness):
        pos = (TAU[None, :] + s * (dist[:, None] - ref_dist) - TAU[0]) / dt
        i0 = np.floor(pos).astype(int)
        w = pos - i0
        ok = (i0 >= 0) & (i0 + 1 < len(TAU))
        i0 = np.where(ok, i0, zero)
        i1 = np.where(ok, i0 + 1, zero)
        out[k] = np.mean((1 - w) * yr[rows, i0] + w * yr[rows, i1], axis=0)
    return np.sign(out) * np.abs(out) ** nth


def plot(c, family, band, filename):
    """Record section + linear vespagram + 4th-root vespagram in one figure."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fam = FAMILIES[family]
    ev, y, dist = c["event"], c["y"], c["dist"]
    ref = float(np.median(dist))
    curve_d = np.arange(np.floor(dist.min()), np.ceil(dist.max()) + 1.0, 1.0)
    times, _ = phase_times(family, ev.depth_km, curve_d)
    t_ref, s_ref = phase_times(family, ev.depth_km, np.array([ref - 1.0, ref, ref + 1.0]))
    colours = plt.cm.tab10(np.linspace(0, 1, 10))

    fig, ax = plt.subplots(1, 3, figsize=(17, 7), gridspec_kw=dict(width_ratios=[1.2, 1, 1]))
    fig.suptitle(f"{ev.name}  Mw {ev.mw:.1f}  depth {ev.depth_km:.0f} km  -  {family} on {fam['component']}, "
                 f"{band[0]:.0f}-{band[1]:.0f} s, {len(y)} traces", fontsize=12)

    # record section
    centres, means, counts = distance_bins(y, dist)
    a = ax[0]
    for d, m, n in zip(centres, means, counts):
        w = d + GAIN * np.clip(m, -CLIP, CLIP)
        a.plot(TAU, w, "k", lw=0.5)
        a.fill_between(TAU, d, w, where=w > d, color="k", lw=0)
        a.text(TAU[-1] + 4, d, str(n), fontsize=6, va="center", color="grey")      # traces in the bin
    for i, (p, tt) in enumerate(times.items()):
        if p == fam["main"] or np.all(np.isnan(tt)):
            continue
        a.plot(tt, curve_d, color=colours[i % 10], lw=1.2, label=p)
    a.axvline(0, color="grey", lw=0.8, ls=":")
    a.set(xlim=(TAU[0], TAU[-1]), ylim=(curve_d[0] - 1.5, curve_d[-1] + 1.5),
          xlabel=f"time relative to PREM {fam['main']} (s)", ylabel="distance (deg)",
          title=f"1-deg bins, clipped at {CLIP:.0%} of {fam['main']}")
    a.legend(loc="lower left", fontsize=8, framealpha=0.9)

    # vespagrams
    precursor_part = TAU < -40.0                       # colour scale from the precursor part, not the main phase
    for a, nth, label in ((ax[1], 1, "linear"), (ax[2], 4, "4th root")):
        v = vespagram(y, dist, ref, nth=nth)
        vmax = np.percentile(np.abs(v[:, precursor_part]), 99.5) or 1.0
        a.imshow(v, aspect="auto", origin="lower", cmap="RdBu_r", vmin=-vmax, vmax=vmax,
                 extent=[TAU[0], TAU[-1], SLOWNESS[0], SLOWNESS[-1]])
        for i, p in enumerate(times):
            if p in s_ref and np.isfinite(t_ref[p][1]) and SLOWNESS[0] <= s_ref[p] <= SLOWNESS[-1]:
                a.plot(t_ref[p][1], s_ref[p], "o", mfc="none", mec="k", ms=9, mew=1.2)
                a.annotate(p, (t_ref[p][1], s_ref[p]), xytext=(4, 6), textcoords="offset points", fontsize=8)
        a.set(xlabel=f"time relative to PREM {fam['main']} (s)",
              ylabel=f"slowness relative to {fam['main']} (s/deg)",
              title=f"vespagram, {label}, reference {ref:.0f} deg (circles: PREM)")
    fig.tight_layout()
    os.makedirs(os.path.dirname(filename) or ".", exist_ok=True)
    fig.savefig(filename, dpi=120)
    plt.close(fig)
