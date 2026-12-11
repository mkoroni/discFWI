"""
STEP 05 - boundary kernels -> smoothed gradient (.ylm, degree LMAX).

SPECFEM writes the 400/670 boundary kernels per process; xcombine_surf_data
(see specfem/README_specfem.md) gathers them into one file per event:
    d400_kernel_point.surf  /  d670_kernel_point.surf
Each file is fitted with spherical harmonics up to LMAX (the smoothing of
Koroni & Trampert 2021) and the fits are summed over events.

Input : one .surf file per event
Output: work/kernels/gradient_d<DEPTH>.ylm   (SPECFEM full_sh format)
        work/kernels/gradient_d<DEPTH>.png
Run   : python 05_kernels_to_ylm.py 400 work/kernels/*/d400_kernel_point.surf
"""
import os
import sys
import config as C
from discfwi import kernels, plotting, sh

depth, files = sys.argv[1], sys.argv[2:]
out_dir = os.path.join(C.WORKDIR, "kernels")
os.makedirs(out_dir, exist_ok=True)

total = kernels.total_gradient(files, C.LMAX, C.ELLIPTICITY)
out = os.path.join(out_dir, f"gradient_d{depth}.ylm")
sh.write_ylm(out, total)
plotting.map_ylm(total, f"smoothed d{depth} gradient, {len(files)} event(s), degree {C.LMAX}",
                 out.replace(".ylm", ".png"))
print(f"written {out} (rms {sh.rms(total):.3e}) and the map")
