"""
STEP 04 - measure precursor time shifts and write adjoint sources.

For one event and one precursor (S400S or S670S), every station:
  1. read the SPECFEM synthetics, filter like the data, rotate N/E -> T
  2. put the data on the synthetic time axis
  3. window +-HALF_WINDOW s around the PREM arrival of the precursor
  4. quality control: cross-correlation, time shift, signal-to-noise
  5. good stations: cross-correlation traveltime adjoint source (pyadjoint),
     rotated back to N/E, written in SPECFEM format

Input : work/data/<EVENT>/proc.mseed, stations.csv      (step 03)
        work/events/<EVENT>/STATIONS                     (step 03)
        OUTPUT_FILES of the SPECFEM forward run
Output: work/adjoint/<EVENT>/<PHASE>/SEM/*.adj           -> SPECFEM SEM/
        work/adjoint/<EVENT>/<PHASE>/STATIONS_ADJOINT    -> SPECFEM DATA/
        work/adjoint/<EVENT>/<PHASE>/measurements.csv    all stations, kept or not
        work/adjoint/<EVENT>/<PHASE>/time_shifts.png     map at the bounce points
Run   : python 04_measure_and_adjoint.py C201704282023A S670S path/to/OUTPUT_FILES

dt > 0 means the observed precursor arrives LATER than the synthetic.
"""
import csv
import os
import sys
import numpy as np
import obspy
from obspy.signal.rotate import rotate_ne_rt
import config as C
from discfwi import events, data, specfem_io, measure, adjoint, plotting
from discfwi.processing import bandpass

event, phase, specfem_dir = sys.argv[1], sys.argv[2], sys.argv[3]
out = os.path.join(C.WORKDIR, "adjoint", event, phase)
os.makedirs(os.path.join(out, "SEM"), exist_ok=True)

ev = events.read_cmtsolution(os.path.join(C.WORKDIR, "events", event, "CMTSOLUTION"))
obs = obspy.read(os.path.join(C.WORKDIR, "data", event, "proc.mseed"))
stations = data.read_station_table(os.path.join(C.WORKDIR, "data", event, "stations.csv"))
stations_lines = open(os.path.join(C.WORKDIR, "events", event, "STATIONS")).read().splitlines()


def filtered(values, t):
    """Synthetic component filtered exactly like the data."""
    tr = obspy.Trace(np.asarray(values, dtype=float))
    tr.stats.delta = t[1] - t[0]
    return bandpass(tr, C.PERIOD_MIN, C.PERIOD_MAX).data


rows, kept_lines, total_misfit = [], [], 0.0
for s in stations:
    net, sta = s["net"], s["sta"]
    row = dict(net=net, sta=sta, dist=s["dist_deg"], mid_lat=s["mid_lat"], mid_lon=s["mid_lon"],
               dt="", cc="", snr="", misfit="", kept=False, reason="")
    rows.append(row)

    syn = specfem_io.read_synthetics(specfem_dir, net, sta)
    obs_T = obs.select(network=net, station=sta, component="T")
    t_arr = measure.predicted_arrival(C.PHASES[phase], ev.depth_km, s["dist_deg"])
    if syn is None or len(obs_T) == 0 or t_arr is None:
        row["reason"] = "no synthetic / no data / no arrival"
        continue

    # synthetic T, and the data on the same time axis (zero outside the recording)
    t, comps, band = syn
    syn_T = rotate_ne_rt(filtered(comps["N"], t), filtered(comps["E"], t), s["baz_deg"])[1]
    o = obs_T[0]
    t_obs = (o.stats.starttime - ev.time) + o.times()
    obs_on_t = np.interp(t, t_obs, o.data, left=0.0, right=0.0)

    # the whole window must lie inside the synthetic and the observed record
    t1, t2 = t_arr - C.HALF_WINDOW, t_arr + C.HALF_WINDOW
    if t1 < max(t[0], t_obs[0]) or t2 > min(t[-1], t_obs[-1]):
        row["reason"] = "window outside record"
        continue

    # measurement and quality control
    m = measure.measure(t, obs_on_t, syn_T, t_arr, measure.first_arrival(ev.depth_km, s["dist_deg"]),
                        C.HALF_WINDOW, C.TAPER)
    row.update(dt=round(m["dt"], 2), cc=round(m["cc"], 3), snr=round(m["snr"], 2))
    row["reason"] = measure.quality(m, C.CC_MIN, C.DT_MAX, C.SNR_MIN)
    if row["reason"]:
        continue

    # adjoint source on T -> N, E -> files
    misfit, adj_T, shift = adjoint.cc_traveltime(t, obs_on_t, syn_T, m["i1"], m["i2"],
                                                 C.PERIOD_MIN, C.PERIOD_MAX, C.TAPER, ev.time, net, sta)
    adj_N, adj_E = adjoint.transverse_to_ne(adj_T, s["baz_deg"])
    specfem_io.write_adjoint_sources(os.path.join(out, "SEM"), net, sta, band, t, adj_N, adj_E)
    total_misfit += misfit
    row.update(dt=round(shift, 2), misfit=round(misfit, 4), kept=True)   # dt from pyadjoint, matches the misfit
    kept_lines += [l for l in stations_lines if l.split()[:2] == [sta, net]]

# outputs
with open(os.path.join(out, "STATIONS_ADJOINT"), "w") as f:
    f.write("\n".join(kept_lines) + ("\n" if kept_lines else ""))
with open(os.path.join(out, "measurements.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)

kept = [r for r in rows if r["kept"]]
print(f"{event} {phase}: {len(kept)} of {len(rows)} stations kept, total misfit {total_misfit:.2f} s^2")
for reason in sorted({r["reason"] for r in rows if r["reason"]}):
    print(f"  rejected ({reason}): {sum(r['reason'] == reason for r in rows)}")
if kept:
    plotting.map_points([r["mid_lon"] for r in kept], [r["mid_lat"] for r in kept], [r["dt"] for r in kept],
                        f"{event} {phase}: time shift at bounce points", os.path.join(out, "time_shifts.png"),
                        vmax=C.DT_MAX, label="dt = observed - synthetic (s)",
                        central_lon=C.REGION[1] if C.REGION is not None else 0.0)
