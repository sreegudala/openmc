# High-frequency limit

```
hf1: 1 group(s), 60 cm, S_N k = 1.00000411
  1000 Hz: 23 gated bins; S_N coarsening changes them by <= 4.76e-04, 0.019 deg; fission changes the source-group slab integral by 3.6394
  hf1 1000 Hz (eta 5): PASS (STD-C) bins [ok] n=46 bad=0 max|z|=2.89; amp 22 evaluated, max rel err 5.66e-03; phase 22 evaluated, max 0.612 deg | integral [ok] z Re=-2.40 Im=-0.05 | Hotelling [ok] k=14 T2=29.5 p=0.752 | logged: raw hist mean=-0.69 std=1.04, shape hist mean=-0.02 std=1.02, neighbour corr 0.93
    integral / S_N - 1: +0.00123 +- 0.00188 (Re), -0.00407 +- 0.00167 (Im)
    relative sigma in the gated bins: median 3.94e-03, max 9.71e-03; T 291s
  3000 Hz: 13 gated bins; S_N coarsening changes them by <= 7.91e-04, 0.032 deg; fission changes the source-group slab integral by 1.1675
  hf1 3000 Hz (eta 5): PASS (STD-C) bins [ok] n=26 bad=0 max|z|=1.40; amp 13 evaluated, max rel err 2.55e-03; phase 13 evaluated, max 0.275 deg | integral [ok] z Re=-0.50 Im=-0.36 | Hotelling [ok] k=13 T2=10.2 p=0.975 | logged: raw hist mean=-0.26 std=0.64, shape hist mean=+0.07 std=0.74, neighbour corr 0.82
    integral / S_N - 1: +0.00032 +- 0.00087 (Re), -0.00032 +- 0.00142 (Im)
    relative sigma in the gated bins: median 2.39e-03, max 5.08e-03; T 87s
  10000 Hz: 7 gated bins; S_N coarsening changes them by <= 1.67e-03, 0.084 deg; fission changes the source-group slab integral by 0.3509
  hf1 10000 Hz (eta 5): FAIL (STD-C) bins [FAIL] n=14 bad=1 max|z|=3.29; amp 7 evaluated, max rel err 7.42e-03; phase 7 evaluated, max 0.352 deg | integral [ok] z Re=+1.50 Im=-0.05 | Hotelling [ok] k=12 T2=39.2 p=0.333 | logged: raw hist mean=+0.43 std=1.39, shape hist mean=+0.06 std=1.58, neighbour corr 0.52
    integral / S_N - 1: +0.00114 +- 0.00128 (Re), +0.00131 +- 0.00100 (Im)
    relative sigma in the gated bins: median 2.77e-03, max 4.71e-03; T 61s
hf2: 2 group(s), 100 cm, S_N k = 0.99819847
  1000 Hz: 136 gated bins; S_N coarsening changes them by <= 6.54e-05, 0.005 deg; fission changes the source-group slab integral by 5.1388
  hf2 1000 Hz (eta 5): PASS (STD-C) bins [ok] n=272 bad=2 max|z|=4.45; amp 136 evaluated, max rel err 4.15e-03; phase 136 evaluated, max 0.303 deg | integral [ok] z Re=-0.85 Im=+0.07 | Hotelling [ok] k=17 T2=9.9 p=1.000 | logged: raw hist mean=-0.34 std=0.85, shape hist mean=-0.04 std=0.79, neighbour corr 0.92
    integral / S_N - 1: -0.00005 +- 0.00196 (Re), -0.00166 +- 0.00215 (Im)
    relative sigma in the gated bins: median 4.02e-03, max 8.65e-03; T 1396s
  3000 Hz: 80 gated bins; S_N coarsening changes them by <= 1.14e-04, 0.010 deg; fission changes the source-group slab integral by 1.5735
  hf2 3000 Hz (eta 5): PASS (STD-C) bins [ok] n=160 bad=0 max|z|=2.64; amp 80 evaluated, max rel err 9.82e-03; phase 80 evaluated, max 0.484 deg | integral [ok] z Re=-0.23 Im=-1.09 | Hotelling [ok] k=17 T2=21.0 p=0.990 | logged: raw hist mean=-0.38 std=0.96, shape hist mean=+0.08 std=1.08, neighbour corr 0.84
    integral / S_N - 1: +0.00163 +- 0.00104 (Re), -0.00091 +- 0.00146 (Im)
    relative sigma in the gated bins: median 2.47e-03, max 7.45e-03; T 226s
  10000 Hz: 50 gated bins; S_N coarsening changes them by <= 3.25e-04, 0.023 deg; fission changes the source-group slab integral by 0.4592
  hf2 10000 Hz (eta 5): FAIL (STD-C) bins [FAIL] n=100 bad=2 max|z|=3.96; amp 50 evaluated, max rel err 7.92e-03; phase 50 evaluated, max 0.325 deg | integral [ok] z Re=-1.14 Im=-0.87 | Hotelling [ok] k=17 T2=23.7 p=0.984 | logged: raw hist mean=-0.64 std=0.91, shape hist mean=+0.05 std=1.07, neighbour corr 0.76
    integral / S_N - 1: +0.00115 +- 0.00178 (Re), -0.00144 +- 0.00155 (Im)
    relative sigma in the gated bins: median 3.18e-03, max 6.13e-03; T 78s

High-frequency limit: 4/6 gate checks passed
  FAILED: hf1 10000 Hz
  FAILED: hf2 10000 Hz
```
