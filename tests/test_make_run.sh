#!/bin/bash
# test_make_run.sh - specfem/make_run.sh on a fake SPECFEM folder (no SPECFEM needed).
# Checks: run folder made, programs and model linked, per-event files copied,
# Par_file switched to forward mode, a second call refuses to overwrite.
# Run:  bash tests/test_make_run.sh
set -e
REPO=$(cd "$(dirname "$0")/.." && pwd)
T=/tmp/discfwi_test_make_run
rm -rf $T && mkdir -p $T/specfem/bin $T/specfem/DATA/full_sphericalharmonic_model $T/inputs/EVTEST

# a fake SPECFEM: programs, a Par_file with the lines set_parfile.sh changes, a model folder
touch $T/specfem/bin/xmeshfem3D $T/specfem/bin/xspecfem3D && chmod +x $T/specfem/bin/*
for k in SIMULATION_TYPE SAVE_FORWARD NCHUNKS NEX_XI NEX_ETA NPROC_XI NPROC_ETA MODEL OCEANS ELLIPTICITY \
         TOPOGRAPHY GRAVITY ROTATION ATTENUATION ABSORBING_CONDITIONS UNDO_ATTENUATION \
         PARTIAL_PHYS_DISPERSION_ONLY RECORD_LENGTH_IN_MINUTES NTSTEP_BETWEEN_OUTPUT_SAMPLE \
         OUTPUT_SEISMOS_ASCII_TEXT ROTATE_SEISMOGRAMS_RT ADIOS_ENABLED HDF5_ENABLED GPU_MODE GPU_RUNTIME \
         GPU_PLATFORM GPU_DEVICE PERCENT_OF_MEM_TO_USE_PER_CORE MEMORY_INSTALLED_PER_CORE_IN_GB; do
  echo "$k                 = old" >> $T/specfem/DATA/Par_file
done
echo "20" > $T/specfem/DATA/full_sphericalharmonic_model/T410.dat
echo "old" > $T/specfem/DATA/CMTSOLUTION
echo "old" > $T/specfem/DATA/STATIONS
echo "PDE 2017 4 28 20 23 17.6 5.5 125.1 30 6.9 6.9 MINDANAO" > $T/inputs/EVTEST/CMTSOLUTION
printf "AAA XX 40.0 -100.0 0.0 0.0\nBBB XX 41.0 -101.0 0.0 0.0\n" > $T/inputs/EVTEST/STATIONS

SPECFEM=$T/specfem RUNS=$T/runs bash $REPO/specfem/make_run.sh $T/inputs/EVTEST > $T/out.txt
R=$T/runs/EVTEST
[ -L $R/bin ] && [ -x $R/bin/xspecfem3D ]                                 || { echo "FAIL bin link"; exit 1; }
[ -L $R/DATA/full_sphericalharmonic_model ]                               || { echo "FAIL model link"; exit 1; }
[ ! -L $R/DATA/Par_file ] && [ ! -L $R/DATA/CMTSOLUTION ]                 || { echo "FAIL copies"; exit 1; }
cmp -s $R/DATA/CMTSOLUTION $T/inputs/EVTEST/CMTSOLUTION                   || { echo "FAIL CMTSOLUTION"; exit 1; }
cmp -s $R/DATA/STATIONS $T/inputs/EVTEST/STATIONS                         || { echo "FAIL STATIONS"; exit 1; }
for d in OUTPUT_FILES DATABASES_MPI SEM; do [ -d $R/$d ] || { echo "FAIL $d"; exit 1; }; done
grep -q "^SIMULATION_TYPE = 1$" $R/DATA/Par_file                         || { echo "FAIL forward mode"; exit 1; }
grep -q "^SAVE_FORWARD = .true.$" $R/DATA/Par_file                       || { echo "FAIL SAVE_FORWARD"; exit 1; }
grep -q "^NEX_XI = 256$" $R/DATA/Par_file                                || { echo "FAIL NEX"; exit 1; }
grep -q "^MEMORY_INSTALLED_PER_CORE_IN_GB = 60.d0$" $R/DATA/Par_file     || { echo "FAIL memory"; exit 1; }
grep -q "^SIMULATION_TYPE *= old$" $T/specfem/DATA/Par_file              || { echo "FAIL: SPECFEM's own Par_file was changed"; exit 1; }
grep -q "(2 stations)" $T/out.txt                                        || { echo "FAIL station count"; exit 1; }
grep -q "sbatch --job-name=fwd_EVTEST" $T/out.txt                         || { echo "FAIL printed command"; exit 1; }
if SPECFEM=$T/specfem RUNS=$T/runs bash $REPO/specfem/make_run.sh $T/inputs/EVTEST > /dev/null; then
  echo "FAIL: overwrote an existing run folder"; exit 1
fi
tail -3 $T/out.txt
echo "make_run test passed"
