"""Finish the 0.1 cm run of the bin-size test (run_highfreq.py --tag _bins10
was stopped by its time limit after 115 of 240 replicas, 2026-12-14).

Runs the replicas that have no statepoint, with the model files and seeds the
driver wrote, then saves the values in the driver's format. It prints no
results, so the planned 240 replicas are kept without a look at part of them.

    nice -n 19 python stage4/highfreq_finish.py"""

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run_stage4  # noqa: E402,F401  (sets the path to common/)
import openmc  # noqa: E402
from harness import run_openmc  # noqa: E402

N, BATCHES = 240, 20
work = HERE / "work_hf_bins10" / "hf1_10000"
vals = []
for r in range(N):
    d = work / f"rep{r:02d}"
    sp_file = d / f"statepoint.{BATCHES}.h5"
    if not sp_file.exists():
        t = run_openmc(d)
        print(f"rep {r}: {t:.0f} s", flush=True)
    with openmc.StatePoint(sp_file) as sp:
        assert sp.n_realizations == BATCHES
        st = openmc.noise.complex_tally_stats(sp.get_tally(name="tl"))
        vals.append(st["value"].squeeze())
gate = np.load(HERE / "stage4_hf1_10000Hz_bins4.npz")
keys = ("ref", "ref_nofission", "mask", "edges", "k", "eta")
np.savez(HERE / "stage4_hf1_10000Hz_bins10.npz",
         vals=np.array(vals).reshape(N, -1), **{k: gate[k] for k in keys})
print("done")
