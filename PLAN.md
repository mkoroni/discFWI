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
- Daint build ready for kernels: `SAVE_KERNELS_BOUNDARY = .true.`; full_sh starting model
  S20RTS + CRUST2.0 with flat 410 and 660 (`T410.dat`, `T660.dat` = zeros).

## Now

1. **Laptop:** steps 01–03 and 03b for one event, Mindanao 2017 (`C201704282023A`).
   First contact with real FDSN data: expect bugs, send the output.
   03b (data only, no node hours) shows whether S400S and S670S are visible
   in SS-aligned stacks: the first real-data figure.
## Next

3. Forward run for Mindanao: `set_parfile.sh forward`, NEX 256, 24 GPUs.
   Expected roughly 10–20 min.
4. Step 04 for S670S and S400S. Look at `measurements.csv` and `time_shifts.png`.
5. Kernel runs (one per phase), `xcombine_surf_data`, step 05:
   the first single-event 410 and 660 kernels.
6. All events (15–20): the first real-data gradient.
7. Later: model update (steepest descent), iteration 1.

## Node hours (estimates)

From the NEX 64 test on 6 GPUs (7 s). Scaled to NEX 256 on 24 GPUs (6 nodes),
45 min of seismogram. The first real forward run gives the real number.

| what | node hours |
|---|---|
| 03b precursor stacks | 0 (laptop) |
| one forward run (time shifts vs 3D synthetics) | ~1–2 |
| one kernel run (UNDO_ATTENUATION, ~3–4× forward) | ~3–6 |
| one event: forward + S400S and S670S kernel runs (as in 2021) | ~7–14 |
| one event: forward + one combined kernel run (gradient of the total misfit) | ~4–8 |
| 20 events, combined kernels | ~80–160 |

Cheaper: NEX 192 (about 2.4× cheaper; shortest period ~23 s, so filter from 25 s),
or fewer events.

**Allocation:** 70 node hours until 31 Dec 2026, then 1046 until 31 Mar 2027.

| when | what | node hours |
|---|---|---|
| December | Mindanao end to end: forward, S400S and S670S kernels. Measures the real cost. | ~10–15 |
| by 13 Jan | SSA abstract: stacks, time shifts, first single-event kernels | 0 |
| January–February | 15–20 events: the first real-data gradient | ~150–300 |
| March | model update and iteration 1: does the misfit go down? | ~150–300 |

## Open decisions (Maria)

- **Window and band.** ±20 s with 22–250 s (as in 2021) underestimates time shifts
  when the precursors are long-period (PREM test: 4 s measured as 1.1–1.7 s).
  Options: keep it, ±40 s windows, or a 22–50 s band. Decide after the first event.
- **Quality control** (`CC_MIN`, `DT_MAX`, `SNR_MIN`): after the first event.
- **Events:** which ones to always include; minimum separation (now 15°).
- **Kernel runs:** separate S400S and S670S runs (as in 2021) or one combined run per
  event (half the cost; it is the gradient of the total misfit, but the 410 and 660
  parts can no longer be traced to one phase).

## Daint notes

- Compile only inside the uenv; submit with `sbatch` from outside it.
- `GPU_DEVICE = *` (Daint's GPUs are GH200, not "Tesla").
- Tests: short `--time`; if a log shows `STOP`, `scancel` the job.
