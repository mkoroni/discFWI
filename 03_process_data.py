"""
STEP 03 - process the observed data and write the SPECFEM STATIONS file.

Each station: instrument response removed (displacement, m), rotated to Z/R/T,
band-passed PERIOD_MIN-PERIOD_MAX s, sampled every DATA_DT s from the centroid time.

Input : work/data/<EVENT>/raw, stations    (step 02)
Output: work/data/<EVENT>/proc.mseed, stations.csv
        work/events/<EVENT>/STATIONS       -> SPECFEM DATA/
Run   : python 03_process_data.py
"""
import glob
import os
import config as C
from discfwi import events, data, specfem_io

for data_dir in sorted(glob.glob(os.path.join(C.WORKDIR, "data", "*"))):
    name = os.path.basename(data_dir)
    ev = events.read_cmtsolution(os.path.join(C.WORKDIR, "events", name, "CMTSOLUTION"))
    rows, skipped = data.process_event(ev, data_dir, C.PERIOD_MIN, C.PERIOD_MAX, C.DATA_DT, C.REGION)
    specfem_io.write_stations(os.path.join(C.WORKDIR, "events", name, "STATIONS"), rows)
    print(f"{name}: {len(rows)} stations processed, skipped {skipped}")
