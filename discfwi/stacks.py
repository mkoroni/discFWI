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
from .processing import bandpass

TAU = np.arange(-350.0, 61.0, 1.0)     # time relative to the observed SS (s)
GRID = np.arange(-450.0, 101.0, 1.0)   # time relative to the PREM SS (s), raw windows
REF_DIST = 140.0                       # moveout reference distance (Shearer 1993)
REF_DEPTH = 30.0                       # km; reference source depth for the moveout
SS_WIN = np.arange(-30.0, 31.0, 1.0)   # SS pulse window for aligning SS
MEAS_WIN = np.arange(-15.0, 16.0, 1.0) # shorter window for measuring precursors: less cross-talk
                                       # between S400S and S670S (tested: 410 bias from a +-4 s 660
                                       # signal drops from ~0.7 to ~0.4 s)
MAX_LAG = 10                           # s, SS alignment search
SEARCH = 15                            # s, precursor search around the PREM time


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
                  snr_min=3.0, cc_min=0.8, iterations=3):
    """
    SS-aligned, SS-normalised transverse traces of one event, on TAU.
    Returns a dict of arrays (y, dist, mid_lat, mid_lon, cc, shift per phase)
    and a dict of skip reasons.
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
        tr = bandpass(st[0].copy(), period_min, period_max)
        t = (tr.stats.starttime - ev.time) + tr.times()
        t_ss = measure.predicted_arrival("SS", ev.depth_km, d)
        x = _at(tr.data, t - t_ss, GRID)
        near = np.abs(GRID) <= 20
        if np.any(np.isnan(x[near])) or np.any(np.isnan(_at(x, GRID, TAU[[0, -1]]))):
            skip("record too short")
            continue
        k = int(np.argmax(np.abs(np.where(near, x, 0.0))))
        t_first = measure.first_arrival(ev.depth_km, d)
        noise = tr.data[(t > t_first - 250) & (t < t_first - 20)]
        if noise.size < 50 or abs(x[k]) < snr_min * np.sqrt(np.mean(noise ** 2)):
            skip("weak SS")
            continue
        raw.append(dict(x=x, lag=GRID[k], amp=x[k], s=s))

    # 2. align on the event's own stacked SS pulse (repeat: the pulse sharpens as alignment improves)
    for _ in range(iterations):
        if not raw:
            break
        ref = np.nanmean([_at(r["x"], GRID, SS_WIN + r["lag"]) / r["amp"] for r in raw], axis=0)
        ref /= np.max(np.abs(ref))
        for r in raw:
            best = _best_lag(r["x"], GRID, ref, r["lag"], MAX_LAG)
            if best is not None:
                r["lag"], r["cc"], r["amp"] = best
    kept = [r for r in raw if abs(r.get("cc", 0.0)) >= cc_min]
    if len(kept) < len(raw):
        skipped["SS shape (cc)"] = len(raw) - len(kept)

    # 3. normalised traces on TAU, and the moveout shift of each phase to REF_DIST
    out = dict(y=[], dist=[], mid_lat=[], mid_lon=[], cc=[], event=[], shift={p: [] for p in phases})
    for r in kept:
        out["y"].append(_at(r["x"], GRID, TAU + r["lag"]) / r["amp"])
        out["dist"].append(r["s"]["dist_deg"])
        out["mid_lat"].append(r["s"]["mid_lat"])
        out["mid_lon"].append(r["s"]["mid_lon"])
        out["cc"].append(abs(r["cc"]))
        out["event"].append(ev.name)
        for p, taup_name in phases.items():     # moves the precursor to its time at REF_DIST, REF_DEPTH
            out["shift"][p].append(relative_to_ss(taup_name, REF_DEPTH, REF_DIST)
                                   - relative_to_ss(taup_name, ev.depth_km, r["s"]["dist_deg"]))
    return _arrays(out), skipped


def _arrays(c):
    c = dict(c)
    for k in ("y", "dist", "mid_lat", "mid_lon", "cc", "event"):
        c[k] = np.array(c[k])
    c["shift"] = {p: np.array(v) for p, v in c["shift"].items()}
    return c


def merge(collections):
    """Traces of several events together."""
    m = dict(y=[], dist=[], mid_lat=[], mid_lon=[], cc=[], event=[], shift={})
    for c in collections:
        for k in ("y", "dist", "mid_lat", "mid_lon", "cc", "event"):
            m[k] += list(c[k])
        for p, v in c["shift"].items():
            m["shift"].setdefault(p, []).extend(v)
    return _arrays(m)


def subset(c, keep):
    """Traces where the boolean array `keep` is True."""
    s = {k: c[k][keep] for k in ("y", "dist", "mid_lat", "mid_lon", "cc", "event")}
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

    residual_std : bootstrap (traces resampled with replacement) standard deviation
    p_value      : fraction of null stacks whose precursor amplitude reaches the observed one.
                   Null stacks give every trace a random polarity: coherent precursors cancel,
                   the noise level stays (cf. the noise stacks of Korenaga 2013, GJI 195).
                   Taking the best correlation within +-SEARCH s always finds something in
                   noise, so the null stacks go through exactly the same measurement.
    seen         : p_value < 0.05 and the residual is not at the edge of the search window
    """
    rng = np.random.default_rng(seed)
    n = len(c["y"])
    ref = ss_pulse(c["y"])
    res = {}
    for p, taup_name in phases.items():
        t_pred = relative_to_ss(taup_name, REF_DEPTH, REF_DIST)
        st = stack(c["y"], c["shift"][p])
        resid, cc, amp = measure_precursor(st, t_pred, ref)
        boots, b_res, null_amp = [], [], []
        for _ in range(n_boot):
            i = rng.integers(0, n, n)
            b = stack(c["y"][i], c["shift"][p][i])
            b_res.append(measure_precursor(b, t_pred, ss_pulse(c["y"][i]))[0])
            boots.append(b)
            signs = rng.choice([-1.0, 1.0], n)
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
    ax = axes[0]
    n = len(c["y"])
    gain = 0.5 * (np.ptp(c["dist"]) + 1) / max(n, 1) / 0.1
    for i in np.argsort(c["dist"]):
        ax.plot(TAU, c["dist"][i] + gain * np.clip(c["y"][i], -0.3, 0.3), "k", lw=0.3)
    dd = np.linspace(dist_min, dist_max, 30)
    for (p, taup_name), col in zip(phases.items(), colours):
        ax.plot([relative_to_ss(taup_name, REF_DEPTH, x) for x in dd], dd, color=col, lw=1, label=f"PREM {p}")
    ax.set_xlim(TAU[0], TAU[-1])
    ax.set_xlabel("time relative to SS (s)"); ax.set_ylabel("distance (deg)")
    ax.set_title(f"{title}: {n} traces, aligned on SS (clipped at 0.3)", fontsize=10)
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


def plot_caps(rows, phases, region, filename):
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
        ax.set_title(f"{p} - SS residual (s); blue = earlier = deeper", fontsize=10)
        plt.colorbar(sc, ax=ax, shrink=0.8)
    fig.tight_layout()
    fig.savefig(filename, dpi=130)
    plt.close(fig)
