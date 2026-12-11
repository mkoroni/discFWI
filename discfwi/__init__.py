"""
discfwi - toolkit for full-waveform imaging of mantle discontinuities
(410 and 660 km) with SS precursors and SPECFEM3D_GLOBE boundary kernels.

Modules
    geometry    distances, back-azimuths, bounce points
    processing  the band-pass filter and window taper used everywhere
    events      GCMT catalogue -> selected earthquakes -> CMTSOLUTION
    data        download and process observed seismograms, STATIONS file
    specfem_io  read SPECFEM synthetics and kernels, write adjoint sources
    measure     predicted arrivals, windows, time shifts, quality control
    adjoint     cross-correlation traveltime adjoint sources (pyadjoint)
    sh          spherical harmonics in the SPECFEM full_sh convention
    kernels     boundary kernels -> smoothed gradient (.ylm)
    plotting    maps

The numbered scripts in the repository (01_..., 02_..., ...) are the pipeline;
they only read config.py and call these functions.
"""
__version__ = "0.2.0"
