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
4. **Memory for UNDO_ATTENUATION.** In the Par_file, set
   `PERCENT_OF_MEM_TO_USE_PER_CORE = 100.d0` and
   `MEMORY_INSTALLED_PER_CORE_IN_GB` to the free host memory **per rank**
   (one rank per GH200; check `free -g` on a compute node and divide by 4).

## Per event

```bash
cd ~/specfem3d_globe
cp ~/discFWI/work/events/<EVENT>/CMTSOLUTION DATA/
cp ~/discFWI/work/events/<EVENT>/STATIONS    DATA/
```

**1. Forward run** (saves what the kernel run needs):
```bash
bash ~/discFWI/specfem/set_parfile.sh forward
sbatch ~/discFWI/specfem/job_daint.sh mesh+solve    # later events: "solve" (same mesh)
```
Check `OUTPUT_FILES/output_mesher.txt` (shortest period) and `output_solver.txt`.

**2. Adjoint sources** (laptop): copy `OUTPUT_FILES/*.sem.ascii` over, then
```bash
python 04_measure_and_adjoint.py <EVENT> S670S path/to/OUTPUT_FILES
```
Copy back to Daint:
```bash
rm -rf SEM && cp -r <...>/work/adjoint/<EVENT>/S670S/SEM SEM
cp <...>/work/adjoint/<EVENT>/S670S/STATIONS_ADJOINT DATA/
```

**3. Kernel run** (same mesh, no mesher):
```bash
bash ~/discFWI/specfem/set_parfile.sh kernel
sbatch ~/discFWI/specfem/job_daint.sh solve
```
`output_solver.txt` ends with the maximum values of the d400 and d670 kernels.

**4. Collect the boundary kernels into one file each:**
```bash
mkdir -p KERNELS_<EVENT>_S670S
./bin/xcombine_surf_data all d400_kernel 400 DATABASES_MPI KERNELS_<EVENT>_S670S 1 0
./bin/xcombine_surf_data all d670_kernel 670 DATABASES_MPI KERNELS_<EVENT>_S670S 1 0
```
Arguments: slices (`all`), kernel name, surface, input folder, output folder,
1 = high resolution (all GLL points), 0 = 2-D array.
Output: `d400_kernel_point.surf`, `d670_kernel_point.surf` → laptop, step 05.

Repeat 2–4 with `S400S` for the 410 gradient (the forward run can be reused only
if nothing in `DATABASES_MPI` was overwritten in between; if unsure, rerun the forward).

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
