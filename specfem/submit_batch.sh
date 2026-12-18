#!/bin/bash
# submit_batch.sh - a run folder and a forward run for every event of a batch (step 03f).
#
#   bash specfem/submit_batch.sh BATCH_FOLDER [HOW_MANY]
#
# BATCH_FOLDER: the unpacked batch, with events.txt and one folder per event.
# HOW_MANY:     only the first events of the list (1 = the test run).
# Events that already have a run folder are skipped, so you can run it again
# after the test run, or after adding events.
#
# Run it on Daint from the discFWI folder, OUTSIDE a uenv session (it calls sbatch).
# Uses the same SPECFEM and RUNS folders as make_run.sh.

BATCH=$1
HOW_MANY=${2:-100000}
HERE=$(cd "$(dirname "$0")" && pwd)
RUNS=${RUNS:-/ritom/scratch/cscs/mkoroni/discfwi_runs}

if [ -z "$BATCH" ] || [ ! -f "$BATCH/events.txt" ]; then
  echo "usage: bash submit_batch.sh BATCH_FOLDER [HOW_MANY]   (BATCH_FOLDER has events.txt)"
  exit 1
fi
BATCH=$(cd "$BATCH" && pwd)

submitted=0
for EVENT in $(head -n "$HOW_MANY" "$BATCH/events.txt"); do
  if [ -e "$RUNS/$EVENT" ]; then
    echo "$EVENT: run folder exists, skipped"
    continue
  fi
  if ! bash "$HERE/make_run.sh" "$BATCH/$EVENT" > "/tmp/make_run_$EVENT.log" 2>&1; then
    echo "$EVENT: make_run.sh failed, see /tmp/make_run_$EVENT.log"
    continue
  fi
  mv "/tmp/make_run_$EVENT.log" "$RUNS/$EVENT/make_run.log"
  (cd "$RUNS/$EVENT" && sbatch --job-name="fwd_$EVENT" "$HERE/job_daint.sh" mesh+solve)
  submitted=$((submitted + 1))
done
echo "$submitted forward runs submitted. Check them with:  squeue --me"
