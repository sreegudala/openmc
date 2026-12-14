# High-frequency limit

```
hf1: 1 group(s), 60 cm, S_N k = 1.00000411
  10000 Hz: 7 gated bins; S_N coarsening changes them by <= 1.67e-03, 0.084 deg; fission changes the source-group slab integral by 0.3509
  hf1 10000 Hz (eta 5): FAIL (STD-C) bins [FAIL] n=14 bad=9 max|z|=7.66; amp 7 evaluated, max rel err 6.08e-03; phase 7 evaluated, max 1.329 deg | integral [ok] z Re=+2.61 Im=+0.07 | Hotelling [FAIL] k=12 T2=331.0 p=0.001 | logged: raw hist mean=+0.99 std=4.51, shape hist mean=+0.47 std=4.30, neighbour corr 0.63
    integral / S_N - 1: +0.00011 +- 0.00114 (Re), +0.00014 +- 0.00123 (Im)
    relative sigma in the gated bins: median 2.77e-03, max 5.23e-03; T 56s
hf2: 2 group(s), 100 cm, S_N k = 0.99819847
  10000 Hz: 50 gated bins; S_N coarsening changes them by <= 3.25e-04, 0.023 deg; fission changes the source-group slab integral by 0.4592
  hf2 10000 Hz (eta 5): PASS (STD-C) bins [ok] n=100 bad=0 max|z|=2.30; amp 50 evaluated, max rel err 5.37e-03; phase 50 evaluated, max 0.454 deg | integral [ok] z Re=+0.39 Im=-1.01 | Hotelling [ok] k=17 T2=29.5 p=0.966 | logged: raw hist mean=-0.22 std=1.15, shape hist mean=+0.20 std=1.64, neighbour corr 0.73
    integral / S_N - 1: +0.00166 +- 0.00145 (Re), +0.00062 +- 0.00124 (Im)
    relative sigma in the gated bins: median 2.92e-03, max 5.16e-03; T 126s

High-frequency limit: 1/2 gate checks passed
  FAILED: hf1 10000 Hz
```
