"""
STEP 03f - pick the events for a batch of SPECFEM forward runs, and pack their inputs.

Takes the events with the most traces in the precursor stacks (step 03b, after all
quality cuts): they carry most of the stack, so their synthetics matter most.
Packs their CMTSOLUTION and STATIONS (from step 03c) into one file to copy to Daint.

Input : work/stacks/summary.csv            (step 03b)
        work/specfem_inputs/<EVENT>/       (step 03c)
Output: work/batch/<NAME>.tar.gz, which unpacks to
            <NAME>/events.txt              event names, most traces first
            <NAME>/<EVENT>/CMTSOLUTION, STATIONS
Run   : python 03f_daint_batch.py                (25 events, name batch1)
        python 03f_daint_batch.py 30 batch2
"""
import csv
import os
import sys
import tarfile
import config as C

N = int(sys.argv[1]) if len(sys.argv) > 1 else 25
NAME = sys.argv[2] if len(sys.argv) > 2 else "batch1"
NODE_HOURS_PER_RUN = (1.0, 2.0)          # rough; the test run gives the real number

phase = list(C.PHASES)[0]                # every phase row has the same trace count
counts = [(int(r["n_traces"]), r["event"])
          for r in csv.DictReader(open(os.path.join(C.WORKDIR, "stacks", "summary.csv")))
          if r["event"] != "all" and r["phase"] == phase]
counts.sort(reverse=True)

chosen = []
for n, name in counts:
    folder = os.path.join(C.WORKDIR, "specfem_inputs", name)
    if all(os.path.exists(os.path.join(folder, f)) for f in ("CMTSOLUTION", "STATIONS")):
        chosen.append((n, name))
    else:
        print(f"  {name}: no SPECFEM inputs (run step 03c), left out")
    if len(chosen) == N:
        break

out_dir = os.path.join(C.WORKDIR, "batch")
os.makedirs(out_dir, exist_ok=True)
list_file = os.path.join(out_dir, f"{NAME}.txt")
with open(list_file, "w") as f:
    f.write("".join(name + "\n" for _, name in chosen))

tar_file = os.path.join(out_dir, f"{NAME}.tar.gz")
with tarfile.open(tar_file, "w:gz") as tar:
    tar.add(list_file, arcname=f"{NAME}/events.txt")
    for _, name in chosen:
        for f in ("CMTSOLUTION", "STATIONS"):
            tar.add(os.path.join(C.WORKDIR, "specfem_inputs", name, f), arcname=f"{NAME}/{name}/{f}")

total = sum(n for n, _ in counts)
used = sum(n for n, _ in chosen)
print(f"{len(chosen)} events, {used} of {total} stacked traces ({100 * used / max(total, 1):.0f}%)")
for n, name in chosen:
    print(f"  {name:16s} {n:5d} traces")
lo, hi = NODE_HOURS_PER_RUN
print(f"forward runs: about {lo * len(chosen):.0f}-{hi * len(chosen):.0f} node hours (estimate; check with the test run)")
print(f"\nwritten: {tar_file}")
print("next, on your laptop:")
print(f"    scp {tar_file} daint:~/")
print("then on Daint, see specfem/README_specfem.md, 'A batch of forward runs'")
