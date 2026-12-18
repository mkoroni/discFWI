# discFWI – where we are

Updated 18 Dec 2026. Kept up to date with every push.

**Goal:** real-data 410 and 660 topography from SS precursors with SPECFEM3D_GLOBE
boundary kernels, for the SSA 2027 talk (Seattle, 20–24 April 2027).
SSA abstract deadline: **13 Jan 2027** (Session 41). The abstract text stands; at most
one sentence with numbers is added if the December tests work.

## Done

- Pipeline steps 01–05 and the `discfwi` toolkit; all tests pass.
- SPECFEM3D_GLOBE (devel) on Daint with GPUs; PREM test matches PREM travel times;
  GPU and CPU agree to 2e-5. Build ready for kernels (`SAVE_KERNELS_BOUNDARY`),
  full_sh starting model S20RTS + CRUST2.0 with flat 410 and 660.
- SS database: 300 events (Mw 6.0–7.5, depth ≤ 75 km, 2000–2024, quiet-time rule)
  downloaded and processed, NW Pacific bounce points (18 Dec).
- Precursor stacks (03b) with event-level bootstrap and null test, window-SNR cut;
  record sections and vespagrams (03d); single-station waveforms (03e).
- 18 Dec, before the alignment fix: 18,847 traces from ~300 events,
  S400S −1.7 ± 0.5 s (marginal: about the size of the filter ringing),
  S670S +6.1 ± 0.5 s (likely real). **These numbers must be redone** (next item).
- 18 Dec: **bug fixed in the SS alignment.** SS is nearly antisymmetric at 22–75 s;
  picking each trace's largest lobe put some traces on one lobe and some on the other,
  within and between events. Now all traces follow the cleanest trace, time 0 is the
  centre of the stacked pulse, and whole events are flipped to one polarity.
  Tested: data minus synthetics recovers a known +3 s at the 660 and 0 s at the 410.
- Step 06 (synthetic stacks, data minus synthetics per cap), step 03f and
  `specfem/submit_batch.sh` (a batch of forward runs); record length 50 min.

## Now (December: 70 node hours expire 31 Dec)

1. **Laptop:** `python 03b_check_precursors.py all` with the fixed alignment.
   Compare with the numbers above. Then `python 03c_simulation_list.py`.
2. **Daint, test run:** `python 03f_daint_batch.py`, copy the batch, then
   `bash specfem/submit_batch.sh ~/batch1 1` (one event). Gives the real node hours per
   run and the size of the output (`specfem/README_specfem.md`, "A batch of forward runs").
3. **Daint, the rest:** `bash specfem/submit_batch.sh ~/batch1`, as many events as the
   test run says fit in the 70 node hours (estimate 1–2 per run: 25–35 events).
4. **Laptop, early January:** `python 06_compare_synthetic_stacks.py`.
   Peaks in both stacks are SS ringing or other phases; data minus synthetics per cap
   is what the 410 and 660 have to explain. This decides the sentence with numbers
   in the abstract.

## Next (January–March: 1046 node hours until 31 Mar)

5. Stacked misfit: ΔT per cap from data minus synthetic stacks; adjoint source of a
   stack fᵢ = (aᵢ/N)·f_S(t − tᵢ), with the alignment shift tᵢ and amplitude aᵢ of each
   trace frozen. A minimal version, enough for real data.
6. Kernel runs (one per event, or per phase), `xcombine_surf_data`, step 05:
   the first real-data 410 and 660 gradients.
7. Two or three topography updates with the velocity model fixed. Does the misfit go down?

Parked until after April: theory paper for stacked FWI, PP precursors, Christine Thomas's
data, S multiples, moveout test.

## Node hours (estimates)

From the NEX 64 test on 6 GPUs (7 s). Scaled to NEX 256 on 24 GPUs (6 nodes),
50 min of seismogram. The December test run gives the real number.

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
| December | one test forward run, then forward runs for the events with most stacked traces | up to 70 |
| by 13 Jan | SSA abstract: real stacks, data minus synthetics per cap | 0 |
| January–February | kernels: the first real-data gradients | ~150–300 |
| March | 2–3 topography updates: does the misfit go down? | ~150–300 |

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
