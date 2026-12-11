"""
04_measure_and_adjoint.py - measure precursor time shifts and write adjoint sources.

For one event and one precursor (S400S or S670S):
  1. read the SPECFEM synthetics (N, E) and rotate them to T
  2. filter them exactly like the data
  3. put the data on the synthetic time axis
  4. window +-HALF_WINDOW s around the PREM arrival of the precursor
  5. quality control: cross-correlation, time shift, signal-to-noise
  6. for good stations: cross-correlation traveltime adjoint source (pyadjoint),
     rotated back to N and E, written in SPECFEM format

Input : work/data/<EVENT>/proc.mseed, stations.csv   (step 03)
        SPECFEM OUTPUT_FILES of the forward run      (NET.STA.??[NEZ].sem.ascii)
Output: work/adjoint/<EVENT>/<PHASE>/SEM/NET.STA.??[NEZ].adj   -> copy to SPECFEM SEM/
        work/adjoint/<EVENT>/<PHASE>/STATIONS_ADJOINT         -> copy to SPECFEM DATA/
        work/adjoint/<EVENT>/<PHASE>/measurements.csv          all stations, kept or not
        work/adjoint/<EVENT>/<PHASE>/time_shifts.png           map at the bounce points

Run   : python 04_measure_and_adjoint.py C201704282023A S670S path/to/OUTPUT_FILES

Conventions (checked in the SPECFEM3D_GLOBE source, devel branch Dec 2026):
  - synthetics: time 0 = centroid time; first column of .sem.ascii = time
  - adjoint files: SEM/NET.STA.<band>N/E/Z.adj, two columns, exactly as many lines
    as the forward seismograms (keep NTSTEP_BETWEEN_OUTPUT_SAMPLE = 1)
  - time shift dt > 0 means the observed precursor arrives LATER than the synthetic
"""
import os
import sys
import glob
import csv
import numpy as np
import obspy
from obspy.taup import TauPyModel
from obspy.signal.rotate import rotate_ne_rt, rotate_rt_ne
import pyadjoint
import config as C
from common import read_event, bandpass

event, phase, specfem_dir = sys.argv[1], sys.argv[2], sys.argv[3]
out = os.path.join(C.WORKDIR, "adjoint", event, phase)
os.makedirs(os.path.join(out, "SEM"), exist_ok=True)

t0, ev_lat, ev_lon, ev_depth = read_event(event)
data = obspy.read(os.path.join(C.WORKDIR, "data", event, "proc.mseed"))
stations = list(csv.DictReader(open(os.path.join(C.WORKDIR, "data", event, "stations.csv"))))
prem = TauPyModel("prem")
pyadj_config = pyadjoint.get_config("cc_traveltime", min_period=C.PERIOD_MIN, max_period=C.PERIOD_MAX,
                                    taper_type="hann",               # 0.5*(1-cos), as in the old windoweb.m
                                    taper_percentage=2 * C.TAPER,    # pyadjoint wants the total of both ends
                                    use_cc_error=False)              # misfit = 0.5 * sum(dt^2), as in the 2021 paper


def read_synthetics(net, sta):
    """Time axis and N, E, Z of one station; band code (e.g. 'MX') from the file names."""
    files = glob.glob(os.path.join(specfem_dir, f"{net}.{sta}.??N.sem.ascii"))
    if not files:
        return None
    band = os.path.basename(files[0]).split(".")[2][:2]
    comps = {}
    for c in "NEZ":
        d = np.loadtxt(os.path.join(specfem_dir, f"{net}.{sta}.{band}{c}.sem.ascii"))
        t, comps[c] = d[:, 0], d[:, 1]
    return t, comps, band


def as_trace(values, t, net="XX", sta="XX", channel="MXT"):
    tr = obspy.Trace(values.astype(float))
    tr.stats.delta = t[1] - t[0]
    tr.stats.starttime = t0 + t[0]
    tr.stats.network, tr.stats.station, tr.stats.channel = net, sta, channel
    return tr


def arrival(phase_name, dist):
    arr = prem.get_travel_times(source_depth_in_km=ev_depth, distance_in_degree=dist,
                                phase_list=[phase_name])
    return arr[0].time if arr else None


def first_arrival(dist):
    arr = prem.get_travel_times(source_depth_in_km=ev_depth, distance_in_degree=dist,
                                phase_list=["P", "Pdiff", "PKP", "PKIKP", "PKiKP"])
    return min(a.time for a in arr)


def cc_and_shift(obs, syn, dt):
    """Normalised cross-correlation maximum and time shift (s), obs relative to syn."""
    c = np.correlate(obs, syn, mode="full") / np.sqrt(np.sum(obs**2) * np.sum(syn**2))
    k = np.argmax(c)
    return c[k], (k - (len(syn) - 1)) * dt


def window_taper(n_total, i1, i2):
    w = np.zeros(n_total)
    seg = np.ones(i2 - i1)
    m = int(C.TAPER * len(seg))
    if m > 0:
        ramp = 0.5 * (1 - np.cos(np.pi * np.arange(m) / m))
        seg[:m], seg[-m:] = ramp, ramp[::-1]
    w[i1:i2] = seg
    return w


rows, kept_lines = [], []
stations_file = open(os.path.join(C.WORKDIR, "events", event, "STATIONS")).read().splitlines()
total_misfit = 0.0

for s in stations:
    net, sta = s["net"], s["sta"]
    dist, baz = float(s["dist_deg"]), float(s["baz_deg"])
    row = {"net": net, "sta": sta, "dist": dist, "mid_lat": s["mid_lat"], "mid_lon": s["mid_lon"],
           "dt": "", "cc": "", "snr": "", "misfit": "", "kept": False, "reason": ""}
    rows.append(row)

    syn = read_synthetics(net, sta)
    obs_tr = data.select(network=net, station=sta, component="T")
    t_arr = arrival(C.PHASES[phase], dist)
    if syn is None or len(obs_tr) == 0 or t_arr is None:
        row["reason"] = "no synthetic / no data / no arrival"
        continue
    t, comps, band = syn
    dt_syn = t[1] - t[0]

    # synthetics: filter like the data, rotate N/E -> T
    n = bandpass(as_trace(comps["N"], t)).data
    e = bandpass(as_trace(comps["E"], t)).data
    syn_T = rotate_ne_rt(n, e, baz)[1]

    # data on the synthetic time axis (zero outside the recording)
    o = obs_tr[0]
    obs_times = (o.stats.starttime - t0) + o.times()
    obs_T = np.interp(t, obs_times, o.data, left=0.0, right=0.0)

    # window and quality control
    i1, i2 = np.searchsorted(t, [t_arr - C.HALF_WINDOW, t_arr + C.HALF_WINDOW])
    w = window_taper(len(t), i1, i2)
    cc, shift = cc_and_shift((obs_T * w)[i1:i2], (syn_T * w)[i1:i2], dt_syn)
    tn = first_arrival(dist)
    noise = obs_T[(t > tn - 250) & (t < tn - 20)]
    snr = np.sqrt(np.mean(obs_T[i1:i2] ** 2)) / max(np.sqrt(np.mean(noise ** 2)), 1e-30)
    row.update(dt=round(shift, 2), cc=round(cc, 3), snr=round(snr, 2))

    if cc < C.CC_MIN:
        row["reason"] = "low cc"
    elif abs(shift) > C.DT_MAX:
        row["reason"] = "large shift"
    elif snr < C.SNR_MIN:
        row["reason"] = "low snr"
    if row["reason"]:
        continue

    # adjoint source (pyadjoint works on traces with the same time axis)
    window = [[t[i1] - t[0], t[i2 - 1] - t[0]]]                  # seconds from the first sample
    adj = pyadjoint.calculate_adjoint_source(observed=as_trace(obs_T, t, net, sta),
                                             synthetic=as_trace(syn_T, t, net, sta),
                                             config=pyadj_config, windows=window)
    adj_T = adj.adjoint_source[::-1]            # pyadjoint stores it time-reversed; SPECFEM wants forward time
    adj_N, adj_E = rotate_rt_ne(np.zeros_like(adj_T), adj_T, baz)
    for c, values in (("N", adj_N), ("E", adj_E), ("Z", np.zeros_like(adj_T))):
        np.savetxt(os.path.join(out, "SEM", f"{net}.{sta}.{band}{c}.adj"),
                   np.column_stack([t, values]), fmt="%.6f %.8e")
    total_misfit += adj.misfit
    row.update(misfit=round(adj.misfit, 4), kept=True)
    kept_lines += [l for l in stations_file if l.split()[:2] == [sta, net]]

# outputs
with open(os.path.join(out, "STATIONS_ADJOINT"), "w") as f:
    f.write("\n".join(kept_lines) + ("\n" if kept_lines else ""))
with open(os.path.join(out, "measurements.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)

kept = [r for r in rows if r["kept"]]
print(f"{event} {phase}: {len(kept)} of {len(rows)} stations kept, total misfit {total_misfit:.2f} s^2")
for reason in sorted({r['reason'] for r in rows if r['reason']}):
    print(f"  rejected ({reason}): {sum(r['reason'] == reason for r in rows)}")

if kept:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(9, 4.5))
    sc = ax.scatter([float(r["mid_lon"]) for r in kept], [float(r["mid_lat"]) for r in kept],
                    c=[r["dt"] for r in kept], cmap="RdBu_r", vmin=-C.DT_MAX, vmax=C.DT_MAX, s=25)
    ax.set_xlim(-180, 180); ax.set_ylim(-90, 90)
    ax.set_xlabel("longitude"); ax.set_ylabel("latitude")
    ax.set_title(f"{event} {phase}: time shift at bounce points (s)")
    plt.colorbar(sc, ax=ax, label="dt = observed - synthetic (s)")
    fig.savefig(os.path.join(out, "time_shifts.png"), dpi=150, bbox_inches="tight")
