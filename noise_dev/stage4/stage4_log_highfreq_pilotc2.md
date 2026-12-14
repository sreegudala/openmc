# High-frequency limit

```
hf1: 1 group(s), 60 cm, S_N k = 1.00000411
  10000 Hz: 7 gated bins; S_N coarsening changes them by <= 1.67e-03, 0.084 deg; fission changes the source-group slab integral by 0.3509
  hf1 10000 Hz (eta 5): FAIL (STD-C) bins [FAIL] n=14 bad=1 max|z|=3.19; amp 7 evaluated, max rel err 7.69e-03; phase 7 evaluated, max 0.434 deg | integral [ok] z Re=+1.32 Im=-1.23 | Hotelling [ok] k=12 T2=58.4 p=0.158 | logged: raw hist mean=+0.19 std=1.69, shape hist mean=+0.19 std=2.27, neighbour corr 0.58
    integral / S_N - 1: +0.00111 +- 0.00105 (Re), +0.00068 +- 0.00099 (Im)
    relative sigma in the gated bins: median 2.51e-03, max 5.62e-03; T 59s
hf2: 2 group(s), 100 cm, S_N k = 0.99819847
  10000 Hz: 50 gated bins; S_N coarsening changes them by <= 3.25e-04, 0.023 deg; fission changes the source-group slab integral by 0.4592
  hf2 10000 Hz (eta 5): PASS (STD-C) bins [ok] n=100 bad=0 max|z|=2.18; amp 50 evaluated, max rel err 7.06e-03; phase 50 evaluated, max 0.341 deg | integral [ok] z Re=+0.94 Im=-0.69 | Hotelling [ok] k=17 T2=8.7 p=1.000 | logged: raw hist mean=-0.00 std=0.98, shape hist mean=-0.03 std=1.15, neighbour corr 0.73
    integral / S_N - 1: +0.00105 +- 0.00114 (Re), +0.00085 +- 0.00100 (Im)
    relative sigma in the gated bins: median 2.60e-03, max 5.55e-03; T 73s

High-frequency limit: 1/2 gate checks passed
  FAILED: hf1 10000 Hz
```
