#!/bin/bash
# =============================================================================
# make_run.sh - make one SPECFEM run folder for one earthquake (on Daint).
#
# Why: SPECFEM writes its results into the folder it runs in. If all events ran
# in the same folder, each event would overwrite the one before (including the
# saved forward wavefield that the kernel run needs later). So every event gets
# its own folder. The big things (the programs, the Earth model) are only LINKED,
# not copied, so a run folder stays small until the run fills it.
#
# Usage (on Daint):
#     bash ~/discFWI/specfem/make_run.sh  FOLDER
# where FOLDER holds the event's CMTSOLUTION and STATIONS
# (step 03c writes these folders on the laptop: work/specfem_inputs/<EVENT>/).
#
# Example:
#     bash ~/discFWI/specfem/make_run.sh  ~/discfwi_inputs/C201704282023A
#
# The script does NOT start the job. At the end it prints the command that does.
# =============================================================================

# ---- 1. where things are on Daint (change these two lines if folders move) ---
# (the ${X:-...} form only lets the test in tests/ use other folders; on Daint
#  these two paths are used as written)
SPECFEM=${SPECFEM:-/ritom/scratch/cscs/mkoroni/specfem3d_globe}   # the compiled SPECFEM
RUNS=${RUNS:-/ritom/scratch/cscs/mkoroni/discfwi_runs}            # run folders are made in here

# ---- 2. the input -------------------------------------------------------------
INPUT=$1                                  # folder with CMTSOLUTION and STATIONS
HERE=$(cd "$(dirname "$0")" && pwd)       # this script's folder (discFWI/specfem)

if [ -z "$INPUT" ]; then
  echo "usage: bash make_run.sh FOLDER   (FOLDER has CMTSOLUTION and STATIONS)"
  exit 1
fi
INPUT=$(cd "$INPUT" && pwd)               # full path, so it still works after we cd
EVENT=$(basename "$INPUT")                # the folder name is the event name
RUN=$RUNS/$EVENT

# stop early, with a clear message, if something is missing
for f in CMTSOLUTION STATIONS; do
  if [ ! -f "$INPUT/$f" ]; then echo "missing: $INPUT/$f"; exit 1; fi
done
if [ ! -x "$SPECFEM/bin/xspecfem3D" ]; then
  echo "SPECFEM not compiled? missing: $SPECFEM/bin/xspecfem3D"; exit 1
fi
if [ -e "$RUN" ]; then
  echo "already exists: $RUN"
  echo "(rename or remove it first, if you really want to start this event again)"
  exit 1
fi

# ---- 3. make the run folder ---------------------------------------------------
mkdir -p "$RUN/DATA" "$RUN/OUTPUT_FILES" "$RUN/DATABASES_MPI" "$RUN/SEM"
cd "$RUN"

# the programs: a link to SPECFEM's bin folder
ln -s "$SPECFEM/bin" bin

# the Earth model and other inputs: link everything in SPECFEM's DATA folder ...
for f in "$SPECFEM"/DATA/*; do
  name=$(basename "$f")
  case $name in
    Par_file|CMTSOLUTION|STATIONS|STATIONS_ADJOINT) ;;   # ... except these four
    *) ln -s "$f" "DATA/$name" ;;
  esac
done

# ... because these are different for every event: copy them in
cp "$SPECFEM/DATA/Par_file" DATA/Par_file
cp "$INPUT/CMTSOLUTION"     DATA/CMTSOLUTION
cp "$INPUT/STATIONS"        DATA/STATIONS

# ---- 4. Par_file settings for a forward run ------------------------------------
echo "Par_file settings for $EVENT:"
bash "$HERE/set_parfile.sh" forward

# ---- 5. what to do next --------------------------------------------------------
NSTA=$(grep -c . DATA/STATIONS)
echo
echo "Run folder ready: $RUN  ($NSTA stations)"
echo "Start it from OUTSIDE the uenv with:"
echo "    cd $RUN && sbatch --job-name=fwd_$EVENT $HERE/job_daint.sh mesh+solve"
