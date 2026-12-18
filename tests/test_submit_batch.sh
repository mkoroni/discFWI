#!/bin/bash
# test_submit_batch.sh - specfem/submit_batch.sh with a fake SPECFEM and a fake sbatch.
# Checks: HOW_MANY = 1 makes one run folder and submits once; a second call skips
# it and does the rest; the job command is the forward run (mesh+solve).
# Run:  bash tests/test_submit_batch.sh
set -e
REPO=$(cd "$(dirname "$0")/.." && pwd)
T=/tmp/discfwi_test_submit_batch
rm -rf $T && mkdir -p $T/specfem/bin $T/specfem/DATA $T/fakebin $T/batch1
touch $T/specfem/bin/xmeshfem3D $T/specfem/bin/xspecfem3D && chmod +x $T/specfem/bin/*
for k in SIMULATION_TYPE SAVE_FORWARD NCHUNKS NEX_XI NEX_ETA RECORD_LENGTH_IN_MINUTES; do
  echo "$k = old" >> $T/specfem/DATA/Par_file
done
for e in EVA EVB EVC; do
  mkdir $T/batch1/$e
  echo "PDE 2017 4 28 20 23 17.6 5.5 125.1 30 6.9 6.9 TEST" > $T/batch1/$e/CMTSOLUTION
  echo "AAA XX 40.0 -100.0 0.0 0.0" > $T/batch1/$e/STATIONS
  echo $e >> $T/batch1/events.txt
done
# fake sbatch: writes what it was asked to do
cat > $T/fakebin/sbatch <<'END'
#!/bin/bash
echo "$PWD $*" >> /tmp/discfwi_test_submit_batch/sbatch_calls.txt
echo "Submitted batch job 1"
END
chmod +x $T/fakebin/sbatch

export PATH=$T/fakebin:$PATH SPECFEM=$T/specfem RUNS=$T/runs
bash $REPO/specfem/submit_batch.sh $T/batch1 1 > $T/out1.txt
[ -d $T/runs/EVA ] && [ ! -d $T/runs/EVB ]                        || { echo "FAIL test run: folders"; exit 1; }
[ $(wc -l < $T/sbatch_calls.txt) -eq 1 ]                           || { echo "FAIL test run: sbatch calls"; exit 1; }
grep -q "runs/EVA --job-name=fwd_EVA .*job_daint.sh mesh+solve" $T/sbatch_calls.txt || { echo "FAIL job command"; cat $T/sbatch_calls.txt; exit 1; }
grep -q "^RECORD_LENGTH_IN_MINUTES = 50.d0$" $T/runs/EVA/DATA/Par_file || { echo "FAIL record length"; exit 1; }
[ -f $T/runs/EVA/make_run.log ]                                    || { echo "FAIL log"; exit 1; }
bash $REPO/specfem/submit_batch.sh $T/batch1 > $T/out2.txt
grep -q "EVA: run folder exists, skipped" $T/out2.txt              || { echo "FAIL skip"; exit 1; }
[ $(wc -l < $T/sbatch_calls.txt) -eq 3 ] && [ -d $T/runs/EVC ]     || { echo "FAIL second call"; exit 1; }
cat $T/out2.txt
echo "submit_batch test passed"
