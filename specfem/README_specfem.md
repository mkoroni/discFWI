# SPECFEM3D_GLOBE on Daint – what to do

Always: **compile inside the uenv, submit from outside it.**

```bash
uenv start --view=default prgenv-gnu/26.9:v2@daint%gh200   # for make
exit                                                         # before sbatch
```

## Once

1. **Switch on boundary kernels** (compile-time constant, off by default).
   After `./configure`, in `setup/constants.h`:
   ```fortran
   logical, parameter :: SAVE_KERNELS_BOUNDARY = .true.
   ```
2. **Compile** (inside the uenv):
   ```bash
   make clean && make -j16 all          # 'all' also builds the tools ('make aux')
   ls bin/xmeshfem3D bin/xspecfem3D bin/xcombine_surf_data
   ```
3. **Model.** `MODEL = full_sh` reads `DATA/full_sphericalharmonic_model/`:
   S20RTS (`M*.dat`), CRUST2.0 (`C*.dat`, `MOHO.dat`) and flat 410/660
   (`T410.dat`, `T660.dat` all zero). That is the 3-D background of the 2021 paper
   with flat discontinuities as the starting model. Check:
   ```bash
   head -3 DATA/full_sphericalharmonic_model/T410.dat   # 20, then zeros
   ```
4. **Memory for UNDO_ATTENUATION.** `set_parfile.sh` sets
   `PERCENT_OF_MEM_TO_USE_PER_CORE = 100.d0` and `MEMORY_INSTALLED_PER_CORE_IN_GB = 60.d0`
   (per MPI rank, one rank per GH200). Check once on a compute node with `free -g`
   (4 ranks per node) and lower the value in `set_parfile.sh` if needed.

## Per event: one run folder each

Every event runs in its own folder under `/ritom/scratch/cscs/mkoroni/discfwi_runs/`,
so no run overwrites another. `make_run.sh` makes the folder; you start the job.

**1. Copy the event inputs from the laptop to Daint** (on the laptop, in `discFWI_clean`):
```bash
scp -r work/specfem_inputs daint:~/discfwi_inputs
```
(without the `daint` shortcut: `scp -r -J mkoroni@ela.cscs.ch work/specfem_inputs mkoroni@daint.alps.cscs.ch:~/discfwi_inputs`)

**2. Make the run folders** (on Daint):
```bash
cd ~/discFWI
git pull
bash specfem/make_run.sh ~/discfwi_inputs/C201704282023A
```
It prints the Par_file settings and, at the end, the exact `sbatch` command.
Do the same for each event.

**3. Start each run** from outside the uenv, with the command the script printed:
```bash
cd /ritom/scratch/cscs/mkoroni/discfwi_runs/C201704282023A
sbatch --job-name=fwd_C201704282023A ~/discFWI/specfem/job_daint.sh mesh+solve
```

**4. Check it**:
```bash
squeue -u $USER
tail -5 discFWI_*.log
tail -3 OUTPUT_FILES/output_solver.txt
```
A `STOP` line in the log means: `scancel <jobid>` and send the log.
The last line of `output_solver.txt` should say the simulation ended.

**5. Bring the synthetics to the laptop** (they are large, so pack them first; on Daint):
```bash
cd /ritom/scratch/cscs/mkoroni/discfwi_runs/C201704282023A
tar czf synthetics_C201704282023A.tar.gz OUTPUT_FILES/*.sem.ascii OUTPUT_FILES/output_solver.txt
```
then on the laptop:
```bash
scp daint:/ritom/scratch/cscs/mkoroni/discfwi_runs/C201704282023A/synthetics_C201704282023A.tar.gz .
mkdir -p synthetics/C201704282023A
tar xzf synthetics_C201704282023A.tar.gz -C synthetics/C201704282023A
python 04_measure_and_adjoint.py C201704282023A S670S synthetics/C201704282023A/OUTPUT_FILES
```

## A batch of forward runs (December: about 25 events)

The same steps for many events at once. Do one test run first: it gives the real
node hours per run before the rest of the allocation goes.

**1. Pick and pack the events** (laptop, in `discFWI_clean`, after step 03b with all events):
```bash
python 03f_daint_batch.py
scp work/batch/batch1.tar.gz daint:~/
```
It takes the 25 events with the most stacked traces and prints their share of the stack
and a node-hour estimate.

**2. The test run: the first event only** (on Daint, outside the uenv):
```bash
cd ~ && tar xzf batch1.tar.gz
cd ~/discFWI && git pull
bash specfem/submit_batch.sh ~/batch1 1
```
When it has finished, the real cost and the size of the output:
```bash
sacct -j <jobid> --format=JobID,Elapsed,NNodes,State
du -sh /ritom/scratch/cscs/mkoroni/discfwi_runs/<EVENT>/OUTPUT_FILES
```
Node hours = Elapsed (in hours) × NNodes. Check `tail -3 OUTPUT_FILES/output_solver.txt` too.

**3. The rest** (events with a run folder are skipped, so the test event is not run again):
```bash
bash specfem/submit_batch.sh ~/batch1
squeue --me
```

**4. All synthetics to the laptop** (on Daint, when all jobs are done):
```bash
cd /ritom/scratch/cscs/mkoroni/discfwi_runs
tar czf ~/synthetics_batch1.tar.gz $(sed 's|$|/OUTPUT_FILES|' ~/batch1/events.txt)
```
then on the laptop, in `discFWI_clean`:
```bash
scp daint:~/synthetics_batch1.tar.gz .
mkdir -p synthetics
tar xzf synthetics_batch1.tar.gz -C synthetics
python 06_compare_synthetic_stacks.py
```
The ascii seismograms are large (a few hundred MB per event is likely; `du -sh` after
the test run says how large). Check the size before packing all events.

## Kernel run (later, same run folder)

After step 04 has made the adjoint sources for one phase (laptop: `work/adjoint/<EVENT>/<PHASE>/`),
copy `SEM/` and `STATIONS_ADJOINT` into the event's run folder on Daint, then in that folder:
```bash
cp -r <copied>/SEM/* SEM/
cp <copied>/STATIONS_ADJOINT DATA/
bash ~/discFWI/specfem/set_parfile.sh kernel
sbatch --job-name=krn_<EVENT> ~/discFWI/specfem/job_daint.sh solve
```
Then collect the boundary kernels into one file each:
```bash
mkdir -p KERNELS_<PHASE>
./bin/xcombine_surf_data all d400_kernel 400 DATABASES_MPI KERNELS_<PHASE> 1 0
./bin/xcombine_surf_data all d670_kernel 670 DATABASES_MPI KERNELS_<PHASE> 1 0
```
Arguments: slices (`all`), kernel name, surface, input folder, output folder,
1 = high resolution (all GLL points), 0 = 2-D array.
Output: `d400_kernel_point.surf`, `d670_kernel_point.surf` → laptop, step 05.

For the second phase, rerun the forward run first (the kernel run may change what
the forward run saved), or make a second run folder for that phase.

## Quick check of a new build

```bash
bash ~/discFWI/specfem/set_parfile.sh prem_test     # 6 GPUs, NEX 64, PREM, 15 min
```
and submit with 6 ranks and a short time limit:
```bash
sbatch --ntasks=6 --time=00:30:00 job_daint.sh mesh+solve
```

**If one rank stops with an error, the other ranks wait until the time limit.**
So always give tests a short `--time`, and look at the log after a minute
(`tail -f discFWI_<jobid>.log`). If it shows a `STOP ...` line, cancel with `scancel <jobid>`.

## Rules of thumb

- ranks = 6 × NPROC_XI × NPROC_ETA = `--ntasks` (one GPU each)
- NEX must be a multiple of 16 and of 8 × NPROC
- shortest period ≈ 17 s × 256 / NEX (the mesher prints the exact value)
- NCHUNKS = 6 (whole Earth) needs `ABSORBING_CONDITIONS = .false.`
