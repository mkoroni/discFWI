"""
stacks.py - SS-precursor stacks from data alone (step 03b).

Follows the established SS-precursor stacking of Shearer (1993, GJI 115) and
Flanagan & Shearer (1998, JGR 103):
  1. transverse component, shallow events, 110-160 deg, long periods
     (here PERIOD_MIN to STACK_PERIOD_MAX, default 22-75 s: removes the long-period
     SS sidelobes that would leak into the precursor window)
  2. SS picked (largest peak within +-20 s of PREM), then aligned by cross-correlation
     with the event's own stacked SS pulse; polarity and amplitude normalised to SS
  3. traces dropped if SS signal-to-noise < SS_SNR_MIN or SS correlation < SS_CC_MIN
  4. stacked along PREM moveout for S400S and S670S, referenced to 140 deg,
     for the whole region and in common-midpoint caps of 10 deg radius
  5. SdS-SS differential times measured by cross-correlating the stacked SS pulse
     with the stacked precursor; uncertainties from bootstrap resampling of traces
  6. detection tested against null stacks with random trace polarities (p < 0.05)

Time residual = observed minus PREM SdS-SS time. Negative = precursor earlier =
deeper reflector. No corrections for crust or 3-D velocity are applied here.
"""
import os
import numpy as np
import obspy
from . import events, data, measure, geometry
from scipy.signal import hilbert
from .processing import bandpass

TAU = np.arange(-350.0, 61.0, 1.0)     # time relative to the observed SS (s)
GRID = np.arange(-450.0, 101.0, 1.0)   # time relative to the PREM SS (s), raw windows
REF_DIST = 140.0                       # moveout reference distance (Shearer 1993)
REF_DEPTH = 30.0                       # km; reference source depth for the moveout
SS_WIN = np.arange(-30.0, 31.0, 1.0)   # SS pulse window for aligning SS
MEAS_WIN = np.arange(-15.0, 16.0, 1.0) # shorter window for measuring precursors: less cross-talk
                                       # between S400S and S670S (tested: 410 bias from a +-4 s 660
                                       # signal drops from ~0.7 to ~0.4 s)
MAX_LAG = 20                           # s, SS alignment search around the PREM SS. Wider than
                                       # the ~15 s between the two SS lobes, so a trace can always
                                       # reach the right lobe (see collect_event, step 2)
SEARCH = 15                            # s, precursor search around the PREM time
MIN_EVENTS = 10                        # from this many events on, test by event (see analyse)
CENTRE_SEARCH = 12                     # s, from the aligned lobe to the centre of the SS pulse
NOISE_WIN = (-300.0, -50.0)            # s before SS: window for the window_snr_min test
KEYS = ("y", "dist", "mid_lat", "mid_lon", "cc", "event", "station")   # one value per trace


def relative_to_ss(phase, depth_km, dist):
    """PREM time of `phase` minus PREM time of SS (s)."""
    return (measure.predicted_arrival(phase, depth_km, dist)
            - measure.predicted_arrival("SS", depth_km, dist))


def _at(x, grid, times):
    """x (sampled on grid) at arbitrary times; NaN outside."""
    return np.interp(times, grid, x, left=np.nan, right=np.nan)


def _best_lag(x, grid, ref, centre, max_lag):
    """Lag (s, sub-sample) around `centre` where x best matches ref (SS_WIN),
    the signed correlation there, and the least-squares amplitude (signed)."""
    lags = np.arange(-max_lag, max_lag + 1.0) + centre
    c = np.full(lags.size, np.nan)
    for i, L in enumerate(lags):
        s = _at(x, grid, SS_WIN + L)
        if not np.any(np.isnan(s)):
            c[i] = s @ ref / (np.linalg.norm(s) * np.linalg.norm(ref) + 1e-30)
    if np.all(np.isnan(c)):
        return None
    k = int(np.nanargmax(np.abs(c)))
    sign = np.sign(c[k])
    lag = lags[k]
    if 0 < k < lags.size - 1 and not np.isnan(c[k - 1]) and not np.isnan(c[k + 1]):
        y0, y1, y2 = sign * c[k - 1], sign * c[k], sign * c[k + 1]       # parabola through the peak
        den = y0 - 2 * y1 + y2
        if den < 0:
            lag += 0.5 * (y0 - y2) / den
    s = _at(x, grid, SS_WIN + lag)
    return lag, float(sign * np.max(np.abs(c[k]))), float(s @ ref / (ref @ ref))


def collect_event(event_dir, data_dir, phases, dist_min, dist_max, period_min, period_max,
                  snr_min=3.0, cc_min=0.8, iterations=3, window_snr_min=0.0):
    """
    SS-aligned, SS-normalised transverse traces of one event, on TAU.
    Returns a dict of arrays (y, dist, mid_lat, mid_lon, cc, shift per phase)
    and a dict of skip reasons.

    Two noise tests, both in the stacking band:
      snr_min        : SS amplitude / rms of the noise before the first arrival
      window_snr_min : SS amplitude / rms in NOISE_WIN before SS, where the precursors
                       are (0 = off). A station can be quiet before P and noisy later
                       (horizontal tilt noise, S coda); this catches it. Precursors are
                       2-3% of SS, so they barely change this rms: the cut does not
                       select for them.

    SS alignment: at 22-75 s, SS is nearly antisymmetric (a Hilbert-transformed S pulse),
    so its positive and negative lobes are almost equally large. Picking the largest lobe
    of each trace is then a coin flip: some traces would be aligned on one lobe, others
    on the other (flipped, ~15 s apart), and the stack would mix the two. So all traces
    are first aligned to ONE trace (the one with the best SS signal-to-noise), then to
    the event's stacked pulse. The search (+-MAX_LAG around the PREM SS) is wider than
    the lobe spacing, so each trace takes the lobe that matches best. Finally time 0 is moved
    to the centre of the stacked pulse (step 2b).
    """
    ev = events.read_cmtsolution(os.path.join(event_dir, "CMTSOLUTION"))
    obs = obspy.read(os.path.join(data_dir, "proc.mseed"))
    skipped, raw = {}, []

    def skip(reason):
        skipped[reason] = skipped.get(reason, 0) + 1

    # 1. windows around the PREM SS, filtered to the stacking band; SS pick and signal-to-noise
    for s in data.read_station_table(os.path.join(data_dir, "stations.csv")):
        d = s["dist_deg"]
        st = obs.select(network=s["net"], station=s["sta"], component="T")
        if not (dist_min <= d <= dist_max) or len(st) == 0:
            skip("distance / no T")
            continue
        if not np.all(np.isfinite(st[0].data)):
            skip("bad samples (NaN)")
            continue
        tr = bandpass(st[0].copy(), period_min, period_max)
        t = (tr.stats.starttime - ev.time) + tr.times()
        t_ss = measure.predicted_arrival("SS", ev.depth_km, d)
        x = _at(tr.data, t - t_ss, GRID)
        near = np.abs(GRID) <= MAX_LAG
        edge = MAX_LAG + CENTRE_SEARCH                                            # TAU after any shift
        if np.any(np.isnan(_at(x, GRID, [TAU[0] - edge, TAU[-1] + edge]))):
            skip("record too short")
            continue
        k = int(np.argmax(np.abs(np.where(near, x, 0.0))))
        t_first = measure.first_arrival(ev.depth_km, d)
        noise = tr.data[(t > t_first - 250) & (t < t_first - 20)]
        if noise.size < 50 or abs(x[k]) < snr_min * np.sqrt(np.mean(noise ** 2)):
            skip("weak SS")
            continue
        before = (GRID >= NOISE_WIN[0]) & (GRID <= NOISE_WIN[1])
        if window_snr_min > 0 and abs(x[k]) < window_snr_min * np.sqrt(np.nanmean(x[before] ** 2)):
            skip("noisy before SS")
            continue
        raw.append(dict(x=x, lag=GRID[k], amp=x[k], s=s, snr=abs(x[k]) / np.sqrt(np.mean(noise ** 2))))

    # 2. align: first on the cleanest trace's SS pulse, then on the event's stacked pulse
    #    (repeat: the pulse sharpens as alignment improves). Polarity is free (radiation pattern).
    if raw:
        best_trace = max(raw, key=lambda r: r["snr"])
        ref = _at(best_trace["x"], GRID, SS_WIN + best_trace["lag"]) / best_trace["amp"]
    for it in range(iterations + 1):
        if not raw:
            break
        if it > 0:
            ref = np.nanmean([_at(r["x"], GRID, SS_WIN + r["lag"]) / r["amp"] for r in raw], axis=0)
        ref /= np.max(np.abs(ref))
        for r in raw:
            best = _best_lag(r["x"], GRID, ref, 0.0, MAX_LAG)
            if best is not None:
                r["lag"], r["cc"], r["amp"] = best
    # 2b. time 0 = centre of the event's stacked SS pulse (its envelope peak), not a lobe:
    #     the same point for data and synthetics, whichever lobe the alignment used.
    #     (The precursor measurement uses a +-15 s window around this time, so data and
    #     synthetics must agree on it for SS ringing to cancel in data minus synthetics.)
    if raw:
        win = np.arange(-60.0, 61.0, 1.0)
        pulse = np.nanmean([_at(r["x"], GRID, win + r["lag"]) / r["amp"] for r in raw], axis=0)
        env = np.where(np.abs(win) <= CENTRE_SEARCH, np.abs(hilbert(np.nan_to_num(pulse))), 0.0)
        k = int(np.argmax(env))
        centre = win[k]
        if 0 < k < win.size - 1 and env[k - 1] > 0 and env[k + 1] > 0:          # sub-sample
            den = env[k - 1] - 2 * env[k] + env[k + 1]
            if den < 0:
                centre += 0.5 * (env[k - 1] - env[k + 1]) / den
        for r in raw:
            r["lag"] += centre
    kept = [r for r in raw if abs(r.get("cc", 0.0)) >= cc_min]
    if len(kept) < len(raw):
        skipped["SS shape (cc)"] = len(raw) - len(kept)

    # 3. normalised traces on TAU, and the moveout shift of each phase to REF_DIST
    out = dict(y=[], dist=[], mid_lat=[], mid_lon=[], cc=[], event=[], station=[], shift={p: [] for p in phases})
    for r in kept:
        out["y"].append(_at(r["x"], GRID, TAU + r["lag"]) / r["amp"])
        out["dist"].append(r["s"]["dist_deg"])
        out["mid_lat"].append(r["s"]["mid_lat"])
        out["mid_lon"].append(r["s"]["mid_lon"])
        out["cc"].append(abs(r["cc"]))
        out["event"].append(ev.name)
        out["station"].append(f"{r['s']['net']}.{r['s']['sta']}")
        for p, taup_name in phases.items():     # moves the precursor to its time at REF_DIST, REF_DEPTH
            out["shift"][p].append(relative_to_ss(taup_name, REF_DEPTH, REF_DIST)
                                   - relative_to_ss(taup_name, ev.depth_km, r["s"]["dist_deg"]))
    return _arrays(out), skipped


def _arrays(c):
    c = dict(c)
    for k in KEYS:
        c[k] = np.array(c[k])
    c["shift"] = {p: np.array(v) for p, v in c["shift"].items()}
    return c


def event_signs(collections):
    """+1 or -1 per event, so that all events' stacked SS pulses have the same polarity.
    SS is nearly antisymmetric at these periods, so after alignment (time 0 at the pulse
    centre) the sign of an event is arbitrary: one event can come out as (+, -) and the
    next as (-, +), and the two would cancel. Reference: the event with the most traces,
    then the weighted mean of all events."""
    win = np.isin(TAU, SS_WIN)
    pulses = [np.nan_to_num(np.nanmean(c["y"][:, win], axis=0)) for c in collections]
    n = [len(c["y"]) for c in collections]
    ref = pulses[int(np.argmax(n))]
    for _ in range(2):
        signs = [1.0 if p @ ref >= 0 else -1.0 for p in pulses]
        ref = np.sum([s * k * p for s, k, p in zip(signs, n, pulses)], axis=0)
    return signs


def merge(collections):
    """Traces of several events together, each event flipped as event_signs says."""
    collections = [c for c in collections if len(c["y"])]
    signs = event_signs(collections) if collections else []
    m = {k: [] for k in KEYS}
    m["shift"] = {}
    for c, sign in zip(collections, signs):
        for k in KEYS:
            m[k] += list(c[k] * sign) if k == "y" else list(c[k])
        for p, v in c["shift"].items():
            m["shift"].setdefault(p, []).extend(v)
    return _arrays(m)


def subset(c, keep):
    """Traces where the boolean array `keep` is True."""
    s = {k: c[k][keep] for k in KEYS}
    s["shift"] = {p: v[keep] for p, v in c["shift"].items()}
    return s


def stack(y, shift):
    """Mean of the traces after the moveout shift (each trace moved by +shift)."""
    moved = np.array([np.interp(TAU, TAU + sh, tr, left=np.nan, right=np.nan) for tr, sh in zip(y, shift)])
    return np.nanmean(moved, axis=0)


def ss_pulse(y):
    """Stacked SS pulse (SS_WIN) of SS-aligned traces, WITHOUT moveout: the reference
    for the precursor times. (In a moveout-corrected stack the SS pulse is smeared.)"""
    return _at(np.nanmean(y, axis=0), TAU, MEAS_WIN)


def measure_precursor(st, t_pred, ref):
    """Cross-correlate the reference SS pulse with the stack near t_pred (+-SEARCH s).
    Returns residual (s, observed - PREM), correlation, amplitude relative to SS."""
    best = None
    for L in np.arange(-SEARCH, SEARCH + 1.0):
        s = _at(st, TAU, MEAS_WIN + t_pred + L)
        c = s @ ref / (np.linalg.norm(s) * np.linalg.norm(ref) + 1e-30)
        if best is None or c > best[1]:             # same polarity as SS (positive impedance jump)
            best = (L, c)
    L, c = best
    if -SEARCH < L < SEARCH:                         # sub-sample refinement
        cs = [_at(st, TAU, MEAS_WIN + t_pred + L + d) @ ref for d in (-1.0, 0.0, 1.0)]
        den = cs[0] - 2 * cs[1] + cs[2]
        if den < 0:
            L += 0.5 * (cs[0] - cs[2]) / den
    amp = _at(st, TAU, MEAS_WIN + t_pred + L) @ ref / (ref @ ref)
    return float(L), float(c), float(amp)


def analyse(c, phases, n_boot=200, seed=0):
    """
    Stack for each phase, measure it, and test it.
    Returns {phase: dict(stack, lo, hi, t_pred, residual, residual_std, amp, p_value, cc, seen, n)}.

    residual_std : bootstrap standard deviation of the residual
    p_value      : fraction of null stacks whose precursor amplitude reaches the observed one.
                   Null stacks give random polarities: coherent precursors cancel,
                   the noise level stays (cf. the noise stacks of Korenaga 2013, GJI 195).
                   Taking the best correlation within +-SEARCH s always finds something in
                   noise, so the null stacks go through exactly the same measurement.
    seen         : p_value < 0.05 and the residual is not at the edge of the search window

    Noise is shared by all stations of one event (source coda, other phases, other
    earthquakes), so it does not average out over the traces of one event. With at
    least MIN_EVENTS events, the bootstrap resamples whole EVENTS and the null stacks
    flip whole events. With fewer (e.g. one-event stacks), traces are used instead:
    then p_value is too optimistic.
    """
    rng = np.random.default_rng(seed)
    n = len(c["y"])
    names, idx = np.unique(c["event"], return_inverse=True)
    by_event = len(names) >= MIN_EVENTS
    members = [np.flatnonzero(idx == k) for k in range(len(names))]
    ref = ss_pulse(c["y"])
    res = {}
    for p, taup_name in phases.items():
        t_pred = relative_to_ss(taup_name, REF_DEPTH, REF_DIST)
        st = stack(c["y"], c["shift"][p])
        resid, cc, amp = measure_precursor(st, t_pred, ref)
        boots, b_res, null_amp = [], [], []
        for _ in range(n_boot):
            if by_event:
                i = np.concatenate([members[k] for k in rng.integers(0, len(names), len(names))])
                signs = rng.choice([-1.0, 1.0], len(names))[idx]
            else:
                i = rng.integers(0, n, n)
                signs = rng.choice([-1.0, 1.0], n)
            b = stack(c["y"][i], c["shift"][p][i])
            b_res.append(measure_precursor(b, t_pred, ss_pulse(c["y"][i]))[0])
            boots.append(b)
            null_amp.append(measure_precursor(stack(c["y"] * signs[:, None], c["shift"][p]), t_pred, ref)[2])
        lo, hi = np.nanpercentile(boots, [2.5, 97.5], axis=0)
        p_value = float(np.mean(np.array(null_amp) >= amp))
        res[p] = dict(stack=st, lo=lo, hi=hi, t_pred=t_pred, residual=resid, residual_std=float(np.std(b_res)),
                      amp=amp, p_value=p_value, cc=cc, n=n,
                      seen=bool(p_value < 0.05 and abs(resid) < SEARCH - 1))
    return res


def cap_centres(region, spacing):
    """Cap centres on a roughly equal-area grid inside region = (lat, lon, radius)."""
    lat0, lon0, rad = region
    out = []
    for lat in np.arange(-90.0, 90.1, spacing):
        n = max(1, int(round(360 * np.cos(np.radians(lat)) / spacing)))
        for lon in np.arange(n) * 360.0 / n:
            if geometry.in_region(lat, lon, region):
                out.append((float(lat), float((lon + 180) % 360 - 180)))
    return out


def caps(c, region, phases, radius, spacing, min_traces, n_boot=100):
    """Common-midpoint stacks in caps of `radius` deg; rows for caps with enough traces."""
    rows = []
    for clat, clon in cap_centres(region, spacing):
        keep = np.array([geometry.distance(a, b, clat, clon) <= radius
                         for a, b in zip(c["mid_lat"], c["mid_lon"])])
        if keep.sum() < min_traces:
            continue
        r = analyse(subset(c, keep), phases, n_boot=n_boot)
        row = dict(lat=clat, lon=clon, n=int(keep.sum()))
        for p, v in r.items():
            row[f"{p}_residual"] = round(v["residual"], 2)
            row[f"{p}_std"] = round(v["residual_std"], 2)
            row[f"{p}_amp"] = round(v["amp"], 4)
            row[f"{p}_p"] = round(v["p_value"], 3)
            row[f"{p}_seen"] = v["seen"]
        rows.append(row)
    return rows


# ---------------------------------------------------------------------------- figures
def plot_stacks(c, res, phases, dist_min, dist_max, title, filename):
    """Record section of the aligned traces and one stack per phase, with the
    bootstrap 95% band, the PREM time and the measured time."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    colours = ["tab:red", "tab:blue", "tab:green"]
    fig, axes = plt.subplots(1, 1 + len(phases), figsize=(14, 6),
                             gridspec_kw={"width_ratios": [1.3] + [1] * len(phases)})
    # record section: mean trace in 2-degree bins (aligned on SS, no moveout), as in classic SS-precursor figures
    ax = axes[0]
    n = len(c["y"])
    width, gain, clip = 2.0, 15.0, 0.1             # gain: degrees of offset per 1 x SS; clipped at 10% of SS
    edges = np.arange(np.floor(dist_min), dist_max + width, width)
    for a, b in zip(edges[:-1], edges[1:]):
        inside = (c["dist"] >= a) & (c["dist"] < b)
        if inside.sum() < 2:
            continue
        d = 0.5 * (a + b)
        w = d + gain * np.clip(c["y"][inside].mean(axis=0), -clip, clip)
        ax.plot(TAU, w, "k", lw=0.6)
        ax.fill_between(TAU, d, w, where=w > d, color="k", lw=0)
        ax.text(TAU[-1] + 3, d, str(int(inside.sum())), fontsize=6, va="center", color="grey")
    dd = np.linspace(dist_min, dist_max, 30)
    for (p, taup_name), col in zip(phases.items(), colours):
        ax.plot([relative_to_ss(taup_name, REF_DEPTH, x) for x in dd], dd, color=col, lw=1, label=f"PREM {p}")
    ax.set_xlim(TAU[0], TAU[-1]); ax.set_ylim(dist_min - width, dist_max + width)
    ax.set_xlabel("time relative to SS (s)"); ax.set_ylabel("distance (deg)")
    ax.set_title(f"{title}: {n} traces in {width:.0f}-deg bins (number right), clipped at {clip:.0%} of SS",
                 fontsize=9)
    ax.legend(fontsize=8, loc="lower left")
    for ax, (p, _), col in zip(axes[1:], phases.items(), colours):
        r = res[p]
        ax.fill_between(TAU, r["lo"], r["hi"], color="0.8", label="bootstrap 95%")
        ax.plot(TAU, r["stack"], "k", lw=1)
        ax.axvline(r["t_pred"], color=col, ls="--", lw=1, label=f"PREM at {REF_DIST:.0f} deg")
        ax.axvline(r["t_pred"] + r["residual"], color=col, lw=1.5, label="measured")
        ax.set_xlim(-300, -100); ax.set_ylim(-0.15, 0.15)
        ax.set_xlabel("time relative to SS (s)")
        ax.set_title(f"{p}: {r['residual']:+.1f} \u00b1 {r['residual_std']:.1f} s, "
                     f"amp {r['amp']:.3f}, p={r['p_value']:.2f}, {'seen' if r['seen'] else 'NOT seen'}", fontsize=10)
        ax.legend(fontsize=8, loc="lower left")
    fig.tight_layout()
    fig.savefig(filename, dpi=130)
    plt.close(fig)


def plot_caps(rows, phases, region, filename, what="SS residual"):
    """Map of cap residuals per phase (filled = seen, open = not seen)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from .plotting import wrap
    clon = region[1] if region is not None else 0.0
    fig, axes = plt.subplots(1, len(phases), figsize=(6 * len(phases), 5))
    ring = [geometry.destination(region[0], region[1], az, region[2]) for az in range(0, 361, 5)] if region else []
    for ax, p in zip(np.atleast_1d(axes), phases):
        lon = wrap([r["lon"] for r in rows], clon)
        lat = [r["lat"] for r in rows]
        val = np.array([r[f"{p}_residual"] for r in rows])
        seen = np.array([r[f"{p}_seen"] for r in rows])
        vmax = max(3.0, np.nanmax(np.abs(val))) if len(val) else 3.0
        sc = ax.scatter(lon[seen], np.array(lat)[seen], c=val[seen], cmap="RdBu_r", vmin=-vmax, vmax=vmax,
                        s=120, edgecolors="k")
        ax.scatter(lon[~seen], np.array(lat)[~seen], facecolors="none", edgecolors="0.5", s=120)
        if ring:
            ax.plot(wrap([q[1] for q in ring], clon), [q[0] for q in ring], "k-", lw=0.8)
        ax.set_aspect(1 / np.cos(np.radians(region[0] if region else 0)))
        ax.set_xlabel("longitude"); ax.set_ylabel("latitude")
        ax.set_title(f"{p} - {what} (s); blue = earlier = deeper", fontsize=10)
        plt.colorbar(sc, ax=ax, shrink=0.8)
    fig.tight_layout()
    fig.savefig(filename, dpi=130)
    plt.close(fig)
