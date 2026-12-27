"""False-alarm rate of Check 2's gate 2, and the S_N reference error at
1000 Hz. Run from noise_dev/:  python msrx/check2_null.py

Gaussian replicas with mean equal to the S_N reference and the covariance
measured in the 20-replica runs, as in stage4/highfreq_null.py.
"""
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

sys.path[:0] = ["msrx", "common", "reference"]
from check2_slab import sn  # noqa: E402
from harness import std_correlated  # noqa: E402

N = 1500


def gate_set(f):
    d = np.load(f"msrx/check2_mc_{f}.npz")
    r = d["ref"].ravel()
    return d["ratio"].reshape(20, -1), r, np.abs(r) > .1 * np.abs(r).max()


def null(case):
    f, R = case
    X, r, m = gate_set(f)
    C = X - X.mean(0)
    rng = np.random.default_rng([1, f, R])
    bad = only_z = 0
    for _ in range(N):
        V = r + rng.standard_normal((R, 20)) @ C / np.sqrt(19)
        ok, i = std_correlated(V, r, m, significance=3)
        bad += not ok
        only_z += (not ok and i["ok_int"] and i["ok_hot"]
                   and i["raw"]["ok_amp"] and i["raw"]["ok_ph"])
    return (f"{f} Hz, {R} replicas: fails {bad / N:.3f}, on |z| < 3 only "
            f"{only_z / N:.3f}")


if __name__ == "__main__":
    cases = [(f, R) for f in (1, 10, 100, 1000) for R in (20, 60)]
    with ProcessPoolExecutor(4) as ex:
        for line in ex.map(null, cases):
            print(line, flush=True)
    _, r, m = gate_set(1000)
    fine = sn("limit", 1, 16, 64, [1000.0])[2][1000.0].ravel()
    e = np.abs(fine / r - 1)
    print(f"S_N at 16/cm, S64 against the reference: max {e[m].max():.1e}; "
          f"fast group at 16-17 cm {e[2 * 16]:.1e}")
