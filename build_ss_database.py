"""
build_ss_database.py - build a large, clean SS database for the precursor stacks.

Runs for hours to days in the background on the laptop. Event by event, it
  1. picks earthquakes from the GCMT catalogue (settings below),
  2. downloads the data     (the same function as step 02),
  3. processes the data     (the same function as step 03),
and every RESTACK_EVERY new events it re-makes the stacks (step 03b).

You can stop it any time. Start it again and it goes on where it stopped:
finished events are skipped. While the laptop is offline, it waits.
Region, distances, channels and filters come from config.py, as for the FWI.

Check the event list first (a few minutes, downloads no seismograms):
    python build_ss_database.py list
Start it in the background (the Mac stays awake while it runs):
    nohup caffeinate -i python -u build_ss_database.py >> work/database.log 2>&1 &
Follow it:
    tail -f work/database.log
Stop it:
    pkill -f build_ss_database.py

Output:
    work/events/<EVENT>/, work/data/<EVENT>/    as in steps 01-03
    work/database/events.csv                    the chosen events and how far each got
    work/stacks/                                stacks of all database events (step 03b)
    work/simulation_list.csv                    step 03c, at the end
"""
import glob
import logging
import os
import subprocess
import sys
import time
import urllib.error
import urllib.request
import warnings
import numpy as np
import obspy
import config as C
from discfwi import events, data, specfem_io

# ----------------------------------------------------------------------------
# Settings of the database (everything else comes from config.py)
# ----------------------------------------------------------------------------
START_TIME = "2000-01-01"
END_TIME = "2024-12-31"
MW_MIN = 6.0
MW_MAX = 7.5              # larger events often have long, complex sources
DEPTH_MAX_KM = 75.0       # shallow events, as in config.py
MAX_EVENTS = 300          # largest first; raise it later to add smaller events

# Skip an event if another event of similar size happened from 2 h before to
# 1 h after it. "Similar" = Mw at least (Mw - 1.5). Its waves would be about as
# large as the precursors (a few % of SS) and would sit on top of them.
QUIET_BEFORE_H = 2.0
QUIET_AFTER_H = 1.0
QUIET_DMW = 1.5

RESTACK_EVERY = 50        # re-make the stacks after this many newly processed events

GCMT_URL = "https://www.ldeo.columbia.edu/~gcmt/projects/CMT/catalog"
MONTHS = ["jan", "feb", "mar", "apr", "may", "jun", "jul", "aug", "sep", "oct", "nov", "dec"]
ONLINE_TEST = ["https://service.iris.edu/fdsnws/station/1/version",
               "https://geofon.gfz.de/fdsnws/station/1/version"]
TABLE = os.path.join(C.WORKDIR, "database", "events.csv")


def say(text):
    print(time.strftime("%Y-%m-%d %H:%M  ") + text, flush=True)


# ----------------------------------------------------------------------------
# 1. Catalogue and events
# ----------------------------------------------------------------------------
def get_catalogue():
    """Download the GCMT files that are missing (1976-2020 in one file, then one
    file per month) and read them all."""
    os.makedirs("gcmt", exist_ok=True)
    files = [("jan76_dec20.ndk", f"{GCMT_URL}/jan76_dec20.ndk")]
    for year in range(2021, int(END_TIME[:4]) + 1):
        for mon in MONTHS:
            name = f"{mon}{year % 100:02d}.ndk"
            files.append((name, f"{GCMT_URL}/NEW_MONTHLY/{year}/{name}"))

    for name, url in files:
        path = os.path.join("gcmt", name)
        if os.path.exists(path):
            continue
        try:
            urllib.request.urlretrieve(url, path + ".part")
            os.rename(path + ".part", path)      # only complete files get the .ndk name
            say(f"downloaded {name}")
        except Exception as e:
            say(f"could not download {name} ({e}); going on without it")

    catalog = obspy.Catalog()
    for f in sorted(glob.glob(os.path.join("gcmt", "*.ndk"))):
        try:
            catalog += obspy.read_events(f)
        except Exception as e:
            say(f"could not read {f} ({e}); going on without it")
    return catalog


def drop_busy_events(chosen, catalog):
    """Split the events into quiet ones (kept) and ones with another event of
    similar size shortly before or after (dropped, with the reason)."""
    every = [events.summary(ev) for ev in catalog]
    names = np.array([e.name for e in every])
    t = np.array([e.time.timestamp for e in every])
    mw = np.array([e.mw for e in every])

    kept, dropped = [], {}
    for e, ev in chosen:
        dt = t - e.time.timestamp
        other = ((dt > -QUIET_BEFORE_H * 3600) & (dt < QUIET_AFTER_H * 3600)
                 & (names != e.name) & (mw >= e.mw - QUIET_DMW))
        if other.any():
            i = np.flatnonzero(other)[np.argmax(mw[other])]
            dropped[e.name] = f"Mw {mw[i]:.1f} event {dt[i] / 60:+.0f} min from it"
        else:
            kept.append((e, ev))
    return kept, dropped


def choose_events(catalog):
    """Events that fit the settings, quiet ones only, largest first."""
    chosen = events.select_events(catalog, START_TIME, END_TIME, MW_MIN, MW_MAX, DEPTH_MAX_KM,
                                  max_events=len(catalog), region=C.REGION,
                                  dist_min=C.DIST_MIN, dist_max=C.DIST_MAX)
    kept, dropped = drop_busy_events(chosen, catalog)
    say(f"{len(chosen)} events fit the settings; {len(dropped)} dropped because another "
        f"event was too close in time; taking the {min(MAX_EVENTS, len(kept))} largest "
        f"of the {len(kept)} left")
    for name, reason in dropped.items():
        if os.path.isdir(os.path.join(C.WORKDIR, "data", name)):
            say(f"  note: {name} (already downloaded) is left out: {reason}")
    return kept[:MAX_EVENTS]


def write_table(chosen, status):
    os.makedirs(os.path.dirname(TABLE), exist_ok=True)
    with open(TABLE, "w") as f:
        f.write("event,centroid_time,lat,lon,depth_km,mw,status\n")
        for e, _ in chosen:
            f.write(f"{e.name},{e.time},{e.lat},{e.lon},{e.depth_km},{e.mw:.2f},"
                    f"{status.get(e.name, 'to do')}\n")


# ----------------------------------------------------------------------------
# 2. and 3. Download and process one event
# ----------------------------------------------------------------------------
def wait_for_internet():
    """Return when a data centre answers; otherwise try again every 5 minutes."""
    while True:
        for url in ONLINE_TEST:
            try:
                urllib.request.urlopen(url, timeout=30)
                return
            except urllib.error.HTTPError:
                return                          # the server answered, so we are online
            except Exception:
                pass
        say("offline; trying again in 5 minutes")
        time.sleep(300)


def do_event(e, ev):
    """Download and process one event (each only if not done before).
    Returns its status for the table."""
    ev_dir = os.path.join(C.WORKDIR, "events", e.name)
    data_dir = os.path.join(C.WORKDIR, "data", e.name)
    if not os.path.exists(os.path.join(ev_dir, "CMTSOLUTION")):
        events.write_cmtsolution(ev, ev_dir)
    cmt = events.read_cmtsolution(os.path.join(ev_dir, "CMTSOLUTION"))

    if os.path.exists(os.path.join(data_dir, "NO_DATA")):
        return "no data"
    if not glob.glob(os.path.join(data_dir, "raw", "*.mseed")):
        wait_for_internet()
        try:
            data.download(cmt, data_dir, C.DIST_MIN, C.DIST_MAX, C.RECORD_MINUTES,
                          C.CHANNELS, C.PROVIDERS, C.REGION)
        except Exception as err:
            return f"download failed ({type(err).__name__}); tried again at the next start"
        if not glob.glob(os.path.join(data_dir, "raw", "*.mseed")):
            os.makedirs(data_dir, exist_ok=True)
            open(os.path.join(data_dir, "NO_DATA"), "w").close()
            return "no data"

    if not os.path.exists(os.path.join(data_dir, "stations.csv")):
        try:
            rows, skipped = data.process_event(cmt, data_dir, C.PERIOD_MIN, C.PERIOD_MAX,
                                               C.DATA_DT, C.REGION)
            specfem_io.write_stations(os.path.join(ev_dir, "STATIONS"), rows)
        except Exception as err:
            return f"processing failed ({type(err).__name__}: {err})"
    n = len(data.read_station_table(os.path.join(data_dir, "stations.csv")))
    return f"{n} stations"


def restack(chosen):
    """Step 03b on the database events that have processed data."""
    names = [e.name for e, _ in chosen
             if os.path.exists(os.path.join(C.WORKDIR, "data", e.name, "proc.mseed"))]
    if names:
        say(f"re-making the stacks from {len(names)} events (step 03b) ...")
        subprocess.run([sys.executable, "03b_check_precursors.py"] + names)


# ----------------------------------------------------------------------------
def main():
    warnings.simplefilter("ignore")      # ObsPy response warnings would fill the log
    logging.getLogger("obspy.clients.fdsn.mass_downloader").setLevel(logging.WARNING)

    catalog = get_catalogue()
    say(f"{len(catalog)} events in the catalogue")
    chosen = choose_events(catalog)
    status = {}
    write_table(chosen, status)
    if sys.argv[1:] == ["list"]:
        for e, _ in chosen:
            print(f"  {e.name}  Mw {e.mw:.1f}  depth {e.depth_km:3.0f} km  ({e.lat:6.1f}, {e.lon:7.1f})")
        say(f"list written to {TABLE}; nothing downloaded")
        return

    new = 0
    for i, (e, ev) in enumerate(chosen, 1):
        processed_before = os.path.exists(os.path.join(C.WORKDIR, "data", e.name, "stations.csv"))
        status[e.name] = do_event(e, ev)
        say(f"[{i}/{len(chosen)}] {e.name} Mw {e.mw:.1f}: {status[e.name]}")
        write_table(chosen, status)
        if not processed_before and status[e.name].endswith("stations"):
            new += 1
        if new >= RESTACK_EVERY:
            restack(chosen)
            new = 0

    restack(chosen)
    say("simulation list (step 03c) ...")
    subprocess.run([sys.executable, "03c_simulation_list.py"])
    say(f"finished; status of every event in {TABLE}")


if __name__ == "__main__":
    main()
