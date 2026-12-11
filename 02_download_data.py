"""
02_download_data.py - download observed seismograms for every event.

Input : work/events/events.csv (step 01)
Output: work/data/<EVENT>/raw/*.mseed      waveforms
        work/data/<EVENT>/stations/*.xml   instrument responses

Run on your laptop (needs internet):  python 02_download_data.py
Events already downloaded are skipped, so you can rerun after an interruption.
"""
import os
import csv
import obspy
from obspy.clients.fdsn.mass_downloader import CircularDomain, Restrictions, MassDownloader
import config as C

events = list(csv.DictReader(open(os.path.join(C.WORKDIR, "events", "events.csv"))))
downloader = MassDownloader(providers=C.PROVIDERS)

for ev in events:
    name = ev["event"]
    out = os.path.join(C.WORKDIR, "data", name)
    if os.path.isdir(os.path.join(out, "raw")) and os.listdir(os.path.join(out, "raw")):
        print(f"{name}: already downloaded, skipping")
        continue
    t0 = obspy.UTCDateTime(ev["centroid_time"])

    domain = CircularDomain(latitude=float(ev["lat"]), longitude=float(ev["lon"]),
                            minradius=C.DIST_MIN, maxradius=C.DIST_MAX)
    restrictions = Restrictions(
        starttime=t0 - 300,                         # 5 min of noise before the event
        endtime=t0 + C.RECORD_MINUTES * 60,
        reject_channels_with_gaps=True,
        minimum_length=0.95,
        channel_priorities=C.CHANNELS,
        location_priorities=["", "00", "10", "01", "20"],
        minimum_interstation_distance_in_m=0,
    )
    print(f"{name}: downloading ...")
    downloader.download(domain, restrictions,
                        mseed_storage=os.path.join(out, "raw"),
                        stationxml_storage=os.path.join(out, "stations"))
