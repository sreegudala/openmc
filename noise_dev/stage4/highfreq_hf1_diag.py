"""Post hoc look at the hf1 10 kHz misses of the R1 gate (2026-12-14).

Does not change the gate. Compares the stored replicas of the gate run (20)
and of the rerun (60) with the gate's S_N reference and with finer ones.

    python stage4/highfreq_hf1_diag.py"""

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from run_highfreq import case, reference, worst  # noqa: E402

F = 10000.0
mat, width, G, src, spec, nb = case("hf1")
runs = {t: np.load(HERE / f"stage4_hf1_10000Hz{t}.npz")
        for t in ("", "_rerun")}
edges = runs[""]["edges"]
mask = runs[""]["mask"]
refs = {}
for per_cm, n in ((8, 32), (8, 64), (16, 64), (32, 64), (16, 32), (16, 128),
                  (32, 128)):
    _, r, _ = reference(mat, width, per_cm, n, src, spec, [F], edges)
    refs[per_cm, n] = r[F][:, 0] * (edges[1] - edges[0]) / (src[1] - src[0])
fine = refs[32, 128]
print("gate reference reproduced:",
      np.abs(refs[16, 64] - runs[""]["ref"]).max() / np.abs(fine).max())
for key, r in refs.items():
    ea, ep = worst(r, fine, mask)
    print(f"  {key[0]:3d} cells/cm S{key[1]:<4d} from 32/cm S128: "
          f"{100 * ea:.4f} %, {ep:.4f} deg")


def z(v, r):
    n = len(v)
    d = v.mean(0) - r
    return np.array([d.real / (v.real.std(0, ddof=1) / n**0.5),
                     d.imag / (v.imag.std(0, ddof=1) / n**0.5)])


x = 0.5 * (edges[1:] + edges[:-1])[mask]
both = np.concatenate([runs[t]["vals"] for t in runs])
sets = {"gate (20)": runs[""]["vals"], "rerun (60)": runs["_rerun"]["vals"],
        "both (80)": both}
for label, r in (("gate reference", refs[16, 64]), ("32/cm S128", fine)):
    print(f"\nz against {label}; x = " + " ".join(f"{v:6.1f}" for v in x))
    for name, v in sets.items():
        zz = z(v[:, mask], r[mask])
        for part, row in zip(("Re", "Im"), zz):
            print(f"  {name:11s} {part}  " +
                  " ".join(f"{t:+6.2f}" for t in row))
print("\ndeviation of both (80) from 32/cm S128, % and deg, with sigma")
q = both[:, mask] / fine[mask]
m = q.mean(0)
w = q / m
s = w.std(0, ddof=1) / len(q)**0.5
sa = w.real.std(0, ddof=1) / len(q)**0.5
sp = np.degrees(w.imag.std(0, ddof=1) / len(q)**0.5)
for i in range(len(x)):
    print(f"  x {x[i]:5.1f}: {100 * (abs(m[i]) - 1):+.3f} +- {100 * sa[i]:.3f}"
          f" %, {np.degrees(np.angle(m[i])):+.3f} +- {sp[i]:.3f} deg")
