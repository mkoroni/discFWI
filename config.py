"""
config.py - every setting of the workflow in one place.
Change values here, not inside the scripts.
"""

# ----------------------------------------------------------------------------
# Folders
# ----------------------------------------------------------------------------
WORKDIR = "work"                  # all outputs go below this folder
GCMT_NDK = "gcmt/jan76_dec20.ndk"     # GCMT catalogue file(s) in NDK format,
                                  # from https://www.globalcmt.org/CMTfiles.html

# ----------------------------------------------------------------------------
# Target region: only SS bounce points inside this circle are used
# (centre latitude, centre longitude, radius in degrees); None = whole Earth.
# NW Pacific: Japan, Kurils, Kamchatka, western and central Aleutians.
# ----------------------------------------------------------------------------
REGION = (48.0, 160.0, 15.0)

# ----------------------------------------------------------------------------
# Step 01: earthquakes
# ----------------------------------------------------------------------------
START_TIME = "2010-01-01"
END_TIME = "2020-12-31"            # jan76_dec20.ndk ends here
MW_MIN = 6.5
MW_MAX = 7.5
DEPTH_MAX_KM = 75.0               # shallow events, as usual for SS precursors
MAX_EVENTS = 10                   # largest events first
MIN_EVENT_SEPARATION_DEG = 15.0   # spread the sources: no two events closer than this
ALWAYS_INCLUDE = ["C201704282023A"]   # Mindanao 2017 (bachelor thesis event); skipped if not in the catalogue

# ----------------------------------------------------------------------------
# Step 02: data download
# ----------------------------------------------------------------------------
DIST_MIN = 110.0                  # epicentral distance range (degrees),
DIST_MAX = 160.0                  # as in Koroni & Trampert (2021)
RECORD_MINUTES = 60.0             # data length after the origin time
CHANNELS = ["LH[ZNE12]", "BH[ZNE12]"]   # first choice first
PROVIDERS = None                  # None = all FDSN data centres

# ----------------------------------------------------------------------------
# Step 03 and 04: processing, same for data and synthetics
# ----------------------------------------------------------------------------
PERIOD_MIN = 22.0                 # s; band 4-45.4 mHz as in the 2021 paper
PERIOD_MAX = 250.0                # s
DATA_DT = 1.0                     # s; sampling of the processed data

# ----------------------------------------------------------------------------
# Step 04: windows, quality control, adjoint sources
# ----------------------------------------------------------------------------
# TauP names of the precursors in PREM (PREM has its discontinuities at 400 and 670 km)
PHASES = {"S400S": "S^400S", "S670S": "S^670S"}
HALF_WINDOW = 20.0                # s; window = predicted arrival +- 20 s
TAPER = 0.1                       # cosine taper at EACH end of the window
                                  # (10% each end, as windoweb.m with m=10 in the old code)

# a measurement is kept only if all three are true
CC_MIN = 0.7                      # cross-correlation coefficient in the window
DT_MAX = 8.0                      # s; |time shift| (half the shortest period ~ 11 s)
SNR_MIN = 2.0                     # rms in window / rms of noise before the first arrival

# ----------------------------------------------------------------------------
# Step 03b: precursor stacks from data only (Shearer 1993; Flanagan & Shearer 1998)
# ----------------------------------------------------------------------------
STACK_PERIOD_MAX = 75.0           # s; stacks use PERIOD_MIN-75 s (removes long-period SS sidelobes)
SS_SNR_MIN = 3.0                  # SS amplitude / noise before the first arrival
SS_CC_MIN = 0.8                   # SS must correlate with the event's stacked SS pulse
CAP_RADIUS = 10.0                 # deg; common-midpoint caps
CAP_SPACING = 5.0                 # deg between cap centres
CAP_MIN_TRACES = 20               # fewer traces: no cap stack
N_BOOTSTRAP = 200                 # bootstrap resamples for the stack uncertainties

# ----------------------------------------------------------------------------
# Step 05: kernels -> spherical harmonics
# ----------------------------------------------------------------------------
LMAX = 20                         # degree of the expansion (as in full_sh)
ELLIPTICITY = True                # must match ELLIPTICITY in the SPECFEM Par_file
