"""False-alarm rate of STD-C on the high-frequency slabs (brief R1).
Run from noise_dev/:  python stage4/highfreq_null.py

Gaussian replicas with mean equal to the S_N reference and the covariance
measured in the 60-replica 3 kHz diagnosis (tags _diagc4, _diagc10).
Printed: fraction failing (any, |z| and tolerance clause, integral,
Hotelling), for R = 20 and 60 and both tolerance rules."""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "common"))
from harness import std_correlated  # noqa: E402

rng = np.random.default_rng(5)
for n in ("hf1", "hf2"):
    for c in (4, 10):
        d = np.load(HERE / f"stage4_{n}_3000Hz_diagc{c}.npz")
        m = d["mask"]
        v, r = d["vals"][:, m], d["ref"][m]
        X = np.hstack([v.real, v.imag])
        X = X - X.mean(0)
        for R in (20, 60):
            for sig in (None, 3):
                f = np.zeros(4)
                for _ in range(1500):
                    Y = rng.standard_normal((R, len(X))) @ X
                    Y /= np.sqrt(len(X) - 1)
                    y = Y[:, :len(r)] + 1j * Y[:, len(r):] + r
                    ok, i = std_correlated(y, r, significance=sig)
                    f += [not ok, not i["ok_raw"], not i["ok_int"],
                          not i["ok_hot"]]
                print(f"{n}, {c} bins/cm, R {R}, significance {sig}: "
                      + " ".join(f"{x:.3f}" for x in f / 1500), flush=True)
