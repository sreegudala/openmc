"""Bin-size test of the hf1 10 kHz miss (plan in stage4_gate.md, 2026-12-14).

Statistic: deviation from S_N (32 cells/cm, S128), Im part summed over the
tally bins at 14.5 and 15.5 cm, over its sigma. The other columns are logged.

The last two rows are the gate run and its rerun, which suggested the test;
they are logged only.

    python stage4/highfreq_bins.py"""

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from run_highfreq import case, reference  # noqa: E402

F = 10000.0
mat, width, G, src, spec, nb = case("hf1")
edges = np.linspace(-width / 2, width / 2, nb + 1)
x = 0.5 * (edges[1:] + edges[:-1])
_, r, _ = reference(mat, width, 32, 128, src, spec, [F], edges)
ref = r[F][:, 0] * (edges[1] - edges[0]) / (src[1] - src[0])
near = np.isclose(x, 14.5) | np.isclose(x, 15.5)
scale = abs(ref[near].sum())

print("bins (cm)  reps   Im sum, % of |ref|      z     Re sum, %           z"
      "   worst gated bin |z|")
for tag, h in (("_bins1", 1.0), ("_bins2", 0.5), ("_bins4", 0.25),
               ("_bins10", 0.1), ("", 0.25), ("_rerun", 0.25)):
    path = HERE / f"stage4_hf1_10000Hz{tag}.npz"
    if not path.exists():
        print(f"{h:8g}   no data")
        continue
    d = np.load(path)
    dev = d["vals"] - ref
    n = len(dev)
    s = 100 * dev[:, near].sum(1) / scale
    out = []
    for v in (s.imag, s.real):
        e = v.std(ddof=1) / n**0.5
        out.append(f"{v.mean():+.3f} +- {e:.3f}  {v.mean() / e:+6.2f}")
    g = dev[:, d["mask"]]
    zs = [np.abs(p.mean(0) / (p.std(0, ddof=1) / n**0.5)).max()
          for p in (g.real, g.imag)]
    print(f"{h:8g}   {n:4d}   {out[0]}   {out[1]}   {max(zs):.2f}")
