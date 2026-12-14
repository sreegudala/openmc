# High-frequency limit

```
hf1: 1 group(s), 60 cm, S_N k = 1.00000411
  10000 Hz: 7 gated bins; S_N coarsening changes them by <= 1.67e-03, 0.084 deg; fission changes the source-group slab integral by 0.3509
  hf1 10000 Hz (eta 5): FAIL (STD-C) bins [FAIL] n=14 bad=1 max|z|=3.37; amp 7 evaluated, max rel err 2.21e-03; phase 7 evaluated, max 0.161 deg | integral [ok] z Re=-0.05 Im=+1.83 | Hotelling [ok] k=13 T2=33.7 p=0.035 | logged: raw hist mean=+0.42 std=1.43, shape hist mean=-0.08 std=1.18, neighbour corr 0.54
    integral / S_N - 1: -0.00043 +- 0.00068 (Re), -0.00060 +- 0.00074 (Im)
    relative sigma in the gated bins: median 1.58e-03, max 2.92e-03; T 184s
hf2: 2 group(s), 100 cm, S_N k = 0.99819847
  10000 Hz: 50 gated bins; S_N coarsening changes them by <= 3.25e-04, 0.023 deg; fission changes the source-group slab integral by 0.4592
  hf2 10000 Hz (eta 5): PASS (STD-C) bins [ok] n=100 bad=0 max|z|=2.28; amp 50 evaluated, max rel err 4.68e-03; phase 50 evaluated, max 0.195 deg | integral [ok] z Re=+1.74 Im=-1.18 | Hotelling [ok] k=41 T2=45.9 p=0.997 | logged: raw hist mean=+0.29 std=1.11, shape hist mean=-0.02 std=0.98, neighbour corr 0.59
    integral / S_N - 1: +0.00014 +- 0.00063 (Re), +0.00117 +- 0.00070 (Im)
    relative sigma in the gated bins: median 1.54e-03, max 3.05e-03; T 249s

High-frequency limit: 1/2 gate checks passed
  FAILED: hf1 10000 Hz
```
