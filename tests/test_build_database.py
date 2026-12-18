"""
test_build_database.py - checks the bookkeeping of build_ss_database.py
without internet: event choice, the "another event too close in time" rule,
skipping finished events, failed downloads, events without data.

The catalogue is ObsPy's GCMT test file (6 events, March 2013). With the
settings below, three events can reach the region. Two of them are 80 min
apart, so the later one must be dropped. Downloads and processing are faked.

Run:  python tests/test_build_database.py      (takes a few seconds)
"""
import os
import shutil
import sys
import obspy

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
TMP = "/tmp/discfwi_dbtest"
shutil.rmtree(TMP, ignore_errors=True)
shutil.copytree(REPO, TMP, ignore=shutil.ignore_patterns(".git", "work", "gcmt"))
os.chdir(TMP)
os.makedirs("gcmt")
shutil.copy(os.path.join(os.path.dirname(obspy.__file__), "io", "ndk", "tests", "data",
                         "multiple_events.ndk"), "gcmt/jan76_dec20.ndk")
sys.path.insert(0, TMP)
import build_ss_database as B

B.START_TIME, B.END_TIME = "2013-01-01", "2020-12-31"     # no monthly files to fetch
B.MW_MIN, B.DEPTH_MAX_KM = 5.0, 200.0
B.RESTACK_EVERY = 1
B.wait_for_internet = lambda: None
calls = {"download": 0, "restack": 0, "subprocess": 0}
B.restack = lambda chosen: calls.__setitem__("restack", calls["restack"] + 1)
B.subprocess.run = lambda *a, **k: calls.__setitem__("subprocess", calls["subprocess"] + 1)

# ---------------------------------------------------------------- event choice
catalog = B.get_catalogue()
assert len(catalog) == 6
chosen = B.choose_events(catalog)
names = [e.name for e, _ in chosen]
assert names == ["C201303020011A", "C201303020753A"], names
_, dropped = B.drop_busy_events(B.events.select_events(
    catalog, B.START_TIME, B.END_TIME, B.MW_MIN, B.MW_MAX, B.DEPTH_MAX_KM, 100,
    region=B.C.REGION, dist_min=B.C.DIST_MIN, dist_max=B.C.DIST_MAX), catalog)
assert list(dropped) == ["C201303020130A"], dropped
assert "-80 min" in dropped["C201303020130A"], dropped
print("event choice ok:", names, dropped)


# ---------------------------------------------------------------- run 1: one download fails, one finds nothing
def download_run1(ev, out_dir, *args):
    calls["download"] += 1
    if ev.name == "C201303020011A":
        raise ConnectionError("network gone")
    os.makedirs(os.path.join(out_dir, "raw"), exist_ok=True)      # finds no data


B.data.download = download_run1
sys.argv = ["build_ss_database.py"]
B.main()
table = open(B.TABLE).read()
assert "C201303020011A" in table and "download failed (ConnectionError)" in table, table
assert os.path.exists("work/data/C201303020753A/NO_DATA")
assert calls["download"] == 2 and calls["restack"] == 1 and calls["subprocess"] == 1, calls
print("run 1 ok")


# ---------------------------------------------------------------- run 2: the failed one works now
def download_run2(ev, out_dir, *args):
    calls["download"] += 1
    os.makedirs(os.path.join(out_dir, "raw"), exist_ok=True)
    open(os.path.join(out_dir, "raw", "XX.AAA..LHZ.mseed"), "w").close()


def process_run2(ev, data_dir, *args):
    rows = [dict(net="XX", sta=s, lat=0.0, lon=0.0, elev_m=0.0, dist_deg=120.0, baz_deg=0.0,
                 mid_lat=48.0, mid_lon=160.0) for s in ("AAA", "BBB")]
    B.data.write_station_table(os.path.join(data_dir, "stations.csv"), rows)
    return rows, {}


B.data.download = download_run2
B.data.process_event = process_run2
B.main()
table = open(B.TABLE).read()
assert "C201303020011A" in table and ",2 stations" in table, table
assert ",no data" in table, table
assert calls["download"] == 3, calls                  # NO_DATA event not tried again
assert os.path.exists("work/events/C201303020011A/STATIONS")
assert calls["restack"] == 3, calls                   # 1 new event (RESTACK_EVERY = 1) + the final one
print("run 2 ok")

# ---------------------------------------------------------------- run 3: nothing left to do
B.main()
assert calls["download"] == 3, calls
print("run 3 ok")

# ---------------------------------------------------------------- 'list' only writes the table
sys.argv = ["build_ss_database.py", "list"]
B.main()
assert calls["download"] == 3, calls
print("build_ss_database test passed")
