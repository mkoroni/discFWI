# discFWI – full-waveform imaging of the 410 and 660 km discontinuities

Real-data version of the workflow in Koroni & Trampert (2021, GJI 226, 1498–1516):
SS precursors (S400S, S670S) on the transverse component, cross-correlation
traveltime misfit in ±20 s windows, SPECFEM3D_GLOBE boundary kernels, smoothing by
projection onto spherical harmonics up to degree 20.

The first goal is **one real-data gradient** (iteration 0) for 410 and 660 topography.
The model update (steepest descent) comes later.

## The steps

| step | what | where |
|---|---|---|
| 01 | pick earthquakes, write `CMTSOLUTION` | laptop |
| 02 | download data | laptop (internet) |
| 03 | process data, write `STATIONS` | laptop |
| — | forward run (`SAVE_FORWARD`) | Daint, see `specfem/README_specfem.md` |
| 04 | measure time shifts, write adjoint sources | laptop |
| — | kernel run, combine boundary kernels | Daint |
| 05 | kernels → smoothed gradient `.ylm` + map | laptop |

All settings are in **`config.py`**. Every script starts with a short description of
its input and output. Everything is written below `work/`.

```bash
python 01_select_events.py
python 02_download_data.py
python 03_process_data.py
#   ... forward run on Daint, copy OUTPUT_FILES back ...
python 04_measure_and_adjoint.py C201704282023A S670S path/to/OUTPUT_FILES
python 04_measure_and_adjoint.py C201704282023A S400S path/to/OUTPUT_FILES
#   ... kernel run on Daint (one per phase), copy the .surf files back ...
python 05_kernels_to_ylm.py 670 work/kernels/*/d670_kernel_point.surf
python 05_kernels_to_ylm.py 400 work/kernels/*/d400_kernel_point.surf
```

As in the 2021 paper, the S400S and S670S gradients come from separate kernel runs
(adjoint sources from S400S windows only, or from S670S windows only).

## Install (laptop)

```bash
pip install obspy scipy matplotlib
pip install git+https://github.com/adjtomo/pyadjoint.git
```

The GCMT catalogue in NDK format comes from https://www.globalcmt.org/CMTfiles.html
(set `GCMT_NDK` in `config.py`).

## Files

```
config.py                  all settings
common.py                  small helpers (event, distance/back-azimuth/bounce point, filter)
sh_tools.py                spherical harmonics in the SPECFEM full_sh convention
01_select_events.py ... 05_kernels_to_ylm.py   the steps
specfem/README_specfem.md  what to do on Daint
specfem/set_parfile.sh     switches the Par_file to forward / kernel / prem_test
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
  `tests/test_sh_tools.py` compares `sh_tools.py` with a line-by-line copy of SPECFEM's
  `ylm.f90`.
- **Boundary kernels** are only computed if `SAVE_KERNELS_BOUNDARY = .true.` in
  `setup/constants.h` (compile time; off by default).
- **`*_point.surf`** (from `xcombine_surf_data`): int32 number of points, then
  float32 x, y, z, value per point.

Check against the old work: `05_kernels_to_ylm.py` applied to the old
`d400_kernel_point.surf` reproduces the old coefficients
(`d400_kernel_point_1Dvs3Dt_stacks`) with a correlation of 0.99–1.00 at every degree.
The old fit was damped at high degrees (old amplitudes 2.5× smaller at degree 20);
the new fit is a plain least-squares projection.

## Things to keep in mind

- **Quality control** (`CC_MIN`, `DT_MAX`, `SNR_MIN`) is set to first guesses.
  Look at `measurements.csv` and `time_shifts.png` of the first event before
  trusting the numbers; single-trace precursors are weak.
- **Window length**: with ±20 s windows and periods up to 250 s, a long precursor
  pulse is cut by the window and the measured shift is biased towards zero.
  The adjoint source is consistent with the measurement, but keep it in mind
  when interpreting time shifts.
- **`ELLIPTICITY`** in `config.py` must match the Par_file of the run that made the
  kernels (the old synthetic runs had it off).
- SPECFEM's Legendre recursion is slightly inaccurate near the poles at high order;
  for realistic topography this changes depths by less than 20 m (tested).

## Tests

```bash
python tests/test_sh_tools.py     # spherical harmonics vs SPECFEM's Fortran
python tests/test_pipeline.py     # toy event: steps 01 and 04 end to end
```
