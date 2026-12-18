"""
test_event_noise.py - the precursor test must not be fooled by noise that all
stations of one event share (source coda, other phases, other earthquakes).

Fake stacks of 40 events x 100 traces, all at the reference distance. Every
trace has SS, its own small noise, and its event's noise (the same for all 100
traces of that event, band 22-75 s like the stacks).
  1. no precursors: flipping single traces (the old test) finds "precursors"
     in the event noise; flipping whole events (the new test) does not
  2. with precursors (8% of SS): the new test still finds both

Run:  python tests/test_event_noise.py      (about a minute)
"""
import os
import sys
import numpy as np

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, REPO)
from discfwi import stacks

PHASES = {"S400S": "S^400S", "S670S": "S^670S"}
tau = stacks.TAU
rng = np.random.default_rng(3)


def pulse(tc, period=30.0):
    x = (tau - tc) / (period / 4)
    return -x * np.exp(-x**2)


def band_noise(rms):
    f = np.fft.rfftfreq(len(tau), 1.0)
    spec = np.fft.rfft(rng.standard_normal(len(tau)))
    spec[(f < 1 / 75.0) | (f > 1 / 22.0)] = 0
    x = np.fft.irfft(spec, len(tau))
    return rms * x / np.std(x)


def fake(precursor_amp, n_ev=40, n_tr=100):
    ss = pulse(0.0) / np.max(np.abs(pulse(0.0)))
    t400 = stacks.relative_to_ss(PHASES["S400S"], stacks.REF_DEPTH, stacks.REF_DIST)
    t670 = stacks.relative_to_ss(PHASES["S670S"], stacks.REF_DEPTH, stacks.REF_DIST)
    signal = ss + precursor_amp * (np.roll(ss, int(round(t400))) + np.roll(ss, int(round(t670))))
    y, ev = [], []
    for e in range(n_ev):
        shared = band_noise(0.1)
        for _ in range(n_tr):
            y.append(signal + shared + band_noise(0.1))
            ev.append(f"E{e:02d}")
    n = len(y)
    return dict(y=np.array(y), event=np.array(ev), dist=np.full(n, 140.0), mid_lat=np.zeros(n),
                mid_lon=np.zeros(n), cc=np.ones(n), shift={p: np.zeros(n) for p in PHASES})


# ---------------------------------------------------------------- 1. event noise only
c = fake(0.0)
old = stacks.MIN_EVENTS
stacks.MIN_EVENTS = 10**9                      # force the old, trace-by-trace test
res_old = stacks.analyse(c, PHASES, n_boot=100)
stacks.MIN_EVENTS = old
res_new = stacks.analyse(c, PHASES, n_boot=100)
for p in PHASES:
    print(f"no precursors, {p}: trace test p = {res_old[p]['p_value']:.2f}, "
          f"event test p = {res_new[p]['p_value']:.2f}")
assert any(res_old[p]["p_value"] < 0.05 for p in PHASES), "the old test should be fooled here"
assert not any(res_new[p]["seen"] for p in PHASES), res_new

# ---------------------------------------------------------------- 2. with precursors
res = stacks.analyse(fake(0.08), PHASES, n_boot=100)
for p in PHASES:
    print(f"with precursors, {p}: residual {res[p]['residual']:+.1f} s, p = {res[p]['p_value']:.2f}")
    assert res[p]["seen"] and abs(res[p]["residual"]) < 2.0, (p, res[p]["residual"], res[p]["p_value"])
print("event-noise test passed")
