# discFWI – where we are

Updated 14 Dec 2026. Kept up to date with every push.

**Goal:** the first real-data gradient for 410 and 660 topography (iteration 0),
for the SSA 2027 talk (Seattle, 20–24 April 2027).
SSA abstract deadline: **13 Jan 2027** (Session 41). For the abstract, the method
plus real precursor time shifts from one or two events is enough.

## Done

- Pipeline steps 01–05 and the `discfwi` toolkit on GitHub; all tests pass.
- SPECFEM3D_GLOBE (devel) compiled on Daint with GPUs.
- PREM test on Daint (Bolivia 1994, NEX 64):
  arrivals match PREM travel times; GPU and CPU seismograms agree to 2e-5;
  GPU 7 s, CPU 23 min.
- Step 04 runs on real SPECFEM output (two bugs found and fixed).

## Now

1. **Laptop:** steps 01–03 for one event, Mindanao 2017 (`C201704282023A`).
   First contact with real FDSN data: expect bugs, send the output.
2. **Daint:** `SAVE_KERNELS_BOUNDARY = .true.` in `setup/constants.h`
   (recompile inside the uenv if not); `T410.dat` and `T660.dat` in
   `DATA/full_sphericalharmonic_model` all zeros (flat starting discontinuities).

## Next

3. Forward run for Mindanao: `set_parfile.sh forward`, NEX 256, 24 GPUs.
   Expected roughly 10–20 min.
4. Step 04 for S670S and S400S. Look at `measurements.csv` and `time_shifts.png`.
5. Kernel runs (one per phase), `xcombine_surf_data`, step 05:
   the first single-event 410 and 660 kernels.
6. All events (15–20): the first real-data gradient.
7. Later: model update (steepest descent), iteration 1.

## Open decisions (Maria)

- **Window and band.** ±20 s with 22–250 s (as in 2021) underestimates time shifts
  when the precursors are long-period (PREM test: 4 s measured as 1.1–1.7 s).
  Options: keep it, ±40 s windows, or a 22–50 s band. Decide after the first event.
- **Quality control** (`CC_MIN`, `DT_MAX`, `SNR_MIN`): after the first event.
- **Events:** which ones to always include; minimum separation (now 15°).

## Daint notes

- Compile only inside the uenv; submit with `sbatch` from outside it.
- `GPU_DEVICE = *` (Daint's GPUs are GH200, not "Tesla").
- Tests: short `--time`; if a log shows `STOP`, `scancel` the job.
