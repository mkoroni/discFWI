"""
STEP 03d - look at the data by eye: record sections and vespagrams, per event.

For each event, two figures:
  SS precursors on the transverse component (T)
  PP precursors on the vertical component (Z)
Each figure: a record section with the PREM times of the precursors and of
phases that can get in the way, and two vespagrams (linear and 4th root).
Traces are band-passed like the stacks (PERIOD_MIN - STACK_PERIOD_MAX s) and
divided by their own SS (or PP) amplitude. Weak SS (or PP) traces are left out.

Input : work/data/<EVENT>/proc.mseed, stations.csv     (step 03)
Output: work/sections/<EVENT>_SS.png, <EVENT>_PP.png
Run   : python 03d_record_sections.py                    (the 5 events with most stations)
        python 03d_record_sections.py C201006121926A     (chosen events)
"""
import glob
import os
import sys
import config as C
from discfwi import data, sections

BAND = (C.PERIOD_MIN, C.STACK_PERIOD_MAX)
N_DEFAULT = 5

names = sys.argv[1:]
if not names:
    counts = []
    for f in glob.glob(os.path.join(C.WORKDIR, "data", "*", "proc.mseed")):
        d = os.path.dirname(f)
        counts.append((len(data.read_station_table(os.path.join(d, "stations.csv"))), os.path.basename(d)))
    names = [n for _, n in sorted(counts, reverse=True)[:N_DEFAULT]]

out_dir = os.path.join(C.WORKDIR, "sections")
for name in names:
    for family in ("SS", "PP"):
        c, skipped = sections.load_traces(os.path.join(C.WORKDIR, "events", name),
                                          os.path.join(C.WORKDIR, "data", name),
                                          family, BAND, C.DIST_MIN, C.DIST_MAX)
        print(f"{name} {family}: {len(c['y'])} traces, skipped {skipped}")
        if len(c["y"]) < 5:
            continue
        filename = os.path.join(out_dir, f"{name}_{family}.png")
        sections.plot(c, family, BAND, filename)
        print(f"  -> {filename}")
