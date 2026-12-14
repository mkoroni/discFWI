"""
STEP 02 - download observed seismograms (needs internet; run on the laptop).

Input : work/events/<EVENT>/CMTSOLUTION   (step 01)
Output: work/data/<EVENT>/raw/*.mseed, work/data/<EVENT>/stations/*.xml
        With config.REGION set, only stations whose SS bounce point lies in the region.
Run   : python 02_download_data.py          (events already downloaded are skipped)
"""
import glob
import os
import config as C
from discfwi import events, data

for cmt in sorted(glob.glob(os.path.join(C.WORKDIR, "events", "*", "CMTSOLUTION"))):
    ev = events.read_cmtsolution(cmt)
    out = os.path.join(C.WORKDIR, "data", ev.name)
    if glob.glob(os.path.join(out, "raw", "*.mseed")):
        print(f"{ev.name}: already downloaded")
        continue
    print(f"{ev.name}: downloading ...")
    data.download(ev, out, C.DIST_MIN, C.DIST_MAX, C.RECORD_MINUTES, C.CHANNELS, C.PROVIDERS, C.REGION)
