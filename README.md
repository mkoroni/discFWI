# discFWI – full-waveform imaging of the 410 and 660 km discontinuities

Real-data version of the workflow in Koroni & Trampert (2021, GJI 226, 1498–1516):
SS precursors (S400S, S670S) on the transverse component, cross-correlation
traveltime misfit in ±20 s windows, SPECFEM3D_GLOBE boundary kernels, smoothing by
projection onto spherical harmonics up to degree 20.

The first goal is **one real-data gradient** (iteration 0) for 410 and 660 topography.
The model update (steepest descent) comes later.

**Status and next steps: [PLAN.md](PLAN.md).**

## The pipeline

```
 laptop                                   Daint (SPECFEM3D_GLOBE)
 ──────                                   ───────────────────────
 01 select events  → CMTSOLUTION ─┐
 02 download data                 │
 03 process data   → STATIONS ────┼────→  A  forward run (SAVE_FORWARD)
 03b precursor stacks (data only) │
                                  │             │ OUTPUT_FILES/*.sem.ascii
 04 measure + adjoint sources  ←──┼─────────────┘
          │ SEM/*.adj, STATIONS_ADJOINT
          └───────────────────────┼────→  B  kernel run (one per phase)
                                  │          xcombine_surf_data
 05 kernels → gradient .ylm    ←──┴───────── d400/d670_kernel_point.surf
```

| step | what | input | output |
|---|---|---|---|
| 01 | pick earthquakes | GCMT NDK file | `work/events/<EV>/CMTSOLUTION` |
| 02 | download data | CMTSOLUTION | `work/data/<EV>/raw`, `stations` |
| 03 | process data (DISP, Z/R/T, 22–250 s) | raw data | `proc.mseed`, `stations.csv`, `STATIONS` |
| `build_ss_database.py` | 01–03 and 03b for 300 events, in the background, resumable | GCMT NDK file | `work/database/`, then as 01–03b |
| 03b | are the precursors visible? SS-aligned stacks (data only) | `proc.mseed` | `precursor_stack.png`, `stacks/all_events.png`, `caps.png` |
| 03c | simulation list, bounce-point coverage, SPECFEM inputs | processed events | `simulation_list.csv`, `coverage.png`, `specfem_inputs/` |
| 03d | record sections and vespagrams per event (SS on T, PP on Z) | `proc.mseed` | `work/sections/` |
| 03e | single-station waveforms, Z/R/T | `proc.mseed` | `work/waveforms/` |
| 03f | batch of events for Daint (most stacked traces first) | `stacks/summary.csv`, `specfem_inputs/` | `work/batch/<NAME>.tar.gz` |
| A | forward run | CMTSOLUTION, STATIONS | `OUTPUT_FILES/*.sem.ascii` |
| 06 | synthetic stacks, processed exactly like the data; data minus synthetics per cap | synthetics + data | `work/compare/` |
| 04 | time shifts, QC, adjoint sources | data + synthetics | `SEM/*.adj`, `STATIONS_ADJOINT`, `measurements.csv` |
| B | kernel run + combine | SEM, STATIONS_ADJOINT | `d400/d670_kernel_point.surf` |
| 05 | smoothed gradient | .surf files | `work/kernels/gradient_d400.ylm`, `.png` |

Steps A and B are described in `specfem/README_specfem.md`.

```bash
python 01_select_events.py
python 02_download_data.py
python 03_process_data.py
python 03b_check_precursors.py all                # data only, no SPECFEM
python 03c_simulation_list.py                     # which events to run, in which order
python 03d_record_sections.py C201704282023A      # record sections, vespagrams
python 03f_daint_batch.py                         # 25 events for Daint, most traces first
#   A: forward runs on Daint (specfem/submit_batch.sh), copy OUTPUT_FILES back to synthetics/<EVENT>/
python 06_compare_synthetic_stacks.py             # synthetic stacks vs data stacks
python 04_measure_and_adjoint.py C201704282023A S670S path/to/OUTPUT_FILES
python 04_measure_and_adjoint.py C201704282023A S400S path/to/OUTPUT_FILES
#   B: kernel run on Daint (one per phase), copy the .surf files back
python 05_kernels_to_ylm.py 670 work/kernels/*/d670_kernel_point.surf
python 05_kernels_to_ylm.py 400 work/kernels/*/d400_kernel_point.surf
```

As in the 2021 paper, the S400S and S670S gradients come from separate kernel runs
(adjoint sources from S400S windows only, or from S670S windows only).

## The toolkit (`discfwi/`)

The numbered scripts only read `config.py` and call the package.
The work is done in these modules; every function takes its settings as arguments.

| module | what it does | main functions |
|---|---|---|
| `geometry` | distance, back-azimuth, bounce point | `station_geometry`, `midpoint`, `destination` |
| `processing` | the filter and the window taper | `bandpass`, `window_taper` |
| `events` | GCMT → selected events → CMTSOLUTION | `load_catalog`, `select_events`, `read_cmtsolution` |
| `data` | download, response removal, rotation | `download`, `process_event`, `read_station_table` |
| `specfem_io` | SPECFEM files in and out | `read_synthetics`, `write_adjoint_sources`, `write_stations`, `read_surf_points` |
| `measure` | arrivals, windows, time shift, QC | `predicted_arrival`, `measure`, `quality` |
| `stacks` | SS-aligned precursor stacks, caps, bootstrap, null test | `collect_event`, `merge`, `analyse`, `caps` |
| `sections` | record sections and vespagrams | `load_traces`, `vespagram`, `plot` |
| `synthetics` | SPECFEM synthetics processed like the data | `process_synthetics`, `write_like_data` |
| `adjoint` | pyadjoint CC traveltime, T → N/E | `cc_traveltime`, `transverse_to_ne` |
| `sh` | spherical harmonics, SPECFEM full_sh order | `ylm`, `fit`, `evaluate`, `read_ylm`, `write_ylm` |
| `kernels` | .surf → coefficients, sum over events | `surf_to_ylm`, `total_gradient` |
| `plotting` | maps | `map_points`, `map_ylm` |

Example, in a notebook:

```python
from discfwi import sh, kernels, plotting
c = kernels.surf_to_ylm("d670_kernel_point.surf", lmax=20, ellipticity=True)
plotting.map_ylm(c, "S670S kernel, one event", "k670.png")
```

## Target region

`REGION` in `config.py` is a circle (centre latitude, centre longitude, radius).
Only SS bounce points inside it are used: step 01 keeps events at the right
distance from the region, step 02 downloads only stations whose bounce point lies
inside, and step 03 drops any other station. The default is the NW Pacific
(48°N 160°E, radius 15°: Japan, Kurils, Kamchatka, western Aleutians).
`REGION = None` uses the whole Earth.

## Precursor stacks (step 03b)

Step 03b follows the established SS-precursor stacking of Shearer (1993, GJI 115,
878–904) and Flanagan & Shearer (1998, JGR 103, 2673–2692):

1. Transverse component, shallow events, 110–160°, filtered to 22–75 s
   (`STACK_PERIOD_MAX`): this removes long-period SS sidelobes from the precursor window.
2. SS aligned by cross-correlation (±20 s around PREM, sub-sample, polarity free):
   first to the SS pulse of the event's cleanest trace, then three times to the
   event's stacked SS pulse. Time 0 is then put at the centre (envelope peak) of the
   stacked pulse. Amplitude and polarity are normalised to SS.
   Why: at 22–75 s, SS is nearly antisymmetric (two lobes of almost equal size).
   Picking each trace's largest lobe mixes the two lobes in one stack (found and fixed
   18 Dec 2026). For the same reason an event has no natural sign: `merge` flips whole
   events so that all stacked SS pulses have the same polarity.
3. Traces dropped if SS signal-to-noise < 3 (`SS_SNR_MIN`), SS correlation < 0.8 (`SS_CC_MIN`),
   or SS / rms in the 300–50 s before SS < 5 (`WINDOW_SNR_MIN`, noisy horizontals).
4. Stacked along PREM moveout for S400S and S670S, referenced to 140° and 30 km source depth:
   per event, all events, and in common-midpoint caps of 10° radius (`CAP_RADIUS`).
5. SdS–SS times measured by cross-correlating the stacked SS pulse (±15 s) with the
   stacked precursor, within ±15 s of PREM. The SS pulse comes from the stack without
   moveout; in a moveout-corrected stack, SS is smeared.
6. Uncertainty: bootstrap resampling of whole events (`N_BOOTSTRAP`).
   Detection: compared with null stacks that give every event a random polarity
   (coherent precursors cancel, noise stays; cf. Korenaga 2013, GJI 195). "Seen" means p < 0.05.
   Noise is shared by the stations of one event, so the number of independent data is
   the number of events. With fewer than 10 events, traces are resampled: too optimistic.

Residual = observed minus PREM SdS–SS time. Negative = earlier = deeper reflector.
No crust or 3-D velocity corrections yet, so residuals are not yet topography.

**Not every peak in a stack is a precursor.** The zero-phase 22–75 s filter rings
before SS (about 3% of SS at 110–140 s before it, 1–2% at 145–210 s), and other
phases cross the precursor windows. Step 06 stacks SPECFEM synthetics exactly like
the data: peaks in both stacks come from SS or other phases, and data minus synthetics
per cap is what the 410 and 660 still have to explain (the synthetics already hold
crust, 3-D mantle and flat discontinuities).

Tested on fake data with known answers (`tests/test_precursor_stack.py`): SS alignment to
0.1 s, a ±4 s 660 pattern recovered in caps to within about 0.4 s, and no detections
in data without precursors. Known limit: a 4 s 660 signal leaks about 0.4 s into the
410 measurement at these periods. Caps that straddle a sharp change average across it.

## Event selection

`01_select_events.py` takes the largest events first (Mw 6.5–7.5, depth ≤ 75 km,
2010–2024) and keeps an event only if it is at least `MIN_EVENT_SEPARATION_DEG`
from every event already kept. This spreads sources, and so bounce points.
Events in `ALWAYS_INCLUDE` are kept in any case (e.g. the Mindanao event
C201704282023A from the bachelor thesis).

## Install (laptop)

```bash
pip install git+https://github.com/adjtomo/pyadjoint.git
pip install -e .              # installs discfwi and numpy, scipy, matplotlib, obspy
```

The GCMT catalogue in NDK format comes from https://www.globalcmt.org/CMTfiles.html
(set `GCMT_NDK` in `config.py`).

## Files

```
config.py                  all settings
01_ ... 05_*.py            the steps
discfwi/                   the toolkit (table above)
specfem/README_specfem.md  steps A and B on Daint
specfem/set_parfile.sh     switches the Par_file to forward / kernel / prem_test
specfem/make_run.sh        makes one run folder per event on Daint
specfem/submit_batch.sh    run folders and forward runs for a batch from step 03f
specfem/job_daint.sh       Slurm job (account sm115, uenv prgenv-gnu)
tests/                     checks, run them after any change
```

## Checked conventions

These were read in the SPECFEM3D_GLOBE source (devel branch, Dec 2026), not assumed:

- **Synthetics**: time 0 = centroid time (PDE time + `time shift`) for a single CMT.
  Data are therefore cut relative to the centroid.
- **Adjoint sources**: `SEM/NET.STA.<band>N|E|Z.adj`, two columns, as many lines as the
  forward seismograms; the time column is ignored. Keep `NTSTEP_BETWEEN_OUTPUT_SAMPLE = 1`.
  The band code (e.g. `MX`) is taken from the synthetic file names.
- **Topography files** (`T410.dat`, `T660.dat`): `lmax`, then `(lmax+1)^2` coefficients;
  km, **positive = deeper**; evaluated at **geographic** latitude.
  `tests/test_sh.py` compares `discfwi/sh.py` with a line-by-line copy of SPECFEM's
  `ylm.f90`.
- **Boundary kernels** are only computed if `SAVE_KERNELS_BOUNDARY = .true.` in
  `setup/constants.h` (compile time; off by default).
- **`*_point.surf`** (from `xcombine_surf_data`): int32 number of points, then
  float32 x, y, z, value per point.

Check against the old work: the step-05 fit applied to the old
`d400_kernel_point.surf` reproduces the old coefficients
(`d400_kernel_point_1Dvs3Dt_stacks`) with a correlation of 0.99–1.00 at every degree.
The old fit was damped at high degrees (old amplitudes 2.5× smaller at degree 20);
the new fit is a plain least-squares projection.

## Things to keep in mind

- **Quality control** (`CC_MIN`, `DT_MAX`, `SNR_MIN`) is set to first guesses.
  Look at `measurements.csv` and `time_shifts.png` of the first event before
  trusting the numbers; single-trace precursors are weak.
- **Window length**: a ±20 s window is shorter than the dominant period of the
  precursors in the 22–250 s band. The cross-correlation shift is then biased
  towards zero. On the PREM test run (NEX 64, dominant period 67–100 s), a true
  delay of 4 s was measured as 1.1–1.7 s with ±20 s windows; ±40 s windows or a
  22–50 s band recovered 3–4 s. The adjoint source is still consistent with the
  measurement (the gradient is correct for this misfit), but time-shift maps
  underestimate the delays. The real runs (NEX 256, smaller events) have more
  short-period energy, so the bias will be smaller there; check it on the first event.
- **`ELLIPTICITY`** in `config.py` must match the Par_file of the run that made the
  kernels (the old synthetic runs had it off).
- SPECFEM's Legendre recursion is slightly inaccurate near the poles at high order;
  for realistic topography this changes depths by less than 20 m (tested).
- Steps 02 and 03 have run on 300 real events (Dec 2026, `build_ss_database.py`).
- `runs/` holds small outputs of test runs on Daint, used by the tests.

## Tests

```bash
python tests/test_sh.py           # spherical harmonics vs SPECFEM's Fortran
python tests/test_toolkit.py      # geometry, event selection, kernels + step 05
python tests/test_pipeline.py     # toy event: steps 01 and 04 end to end
python tests/test_specfem_output.py   # step 04 on real SPECFEM output (runs/prem_test)
python tests/test_precursor_stack.py  # step 03b finds known precursors in noisy fake data
python tests/test_region.py           # region selection, multi-event stacks, simulation list
python tests/test_event_noise.py      # event-level bootstrap and null test vs trace-level
python tests/test_sections.py         # record sections, vespagram, polarity
python tests/test_build_database.py   # event list and quiet-time rule of build_ss_database
python tests/test_compare_synthetic.py  # step 06: data minus synthetics recovers a known +3 s
bash tests/test_make_run.sh           # run folders for Daint, on a fake SPECFEM folder
bash tests/test_submit_batch.sh       # a batch of runs, with fake SPECFEM and sbatch
```

`runs/prem_test` (CPU) and `runs/prem_test_gpu` (GPU) agree to 2e-5:
```bash
python -c "import numpy as np; a=np.loadtxt('runs/prem_test/IU.ANMO.MXZ.sem.ascii'); b=np.loadtxt('runs/prem_test_gpu/IU.ANMO.MXZ.sem.ascii'); print(abs(a-b).max()/abs(a).max())"
```
