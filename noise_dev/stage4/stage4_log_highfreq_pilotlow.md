# High-frequency limit

```
hf1: 1 group(s), 60 cm, S_N k = 1.00000411
  1000 Hz: 23 gated bins; S_N coarsening changes them by <= 4.76e-04, 0.019 deg; fission changes the source-group slab integral by 3.6394
  hf1 1000 Hz (eta 5): PASS (STD-C) bins [ok] n=46 bad=0 max|z|=1.32; amp 23 evaluated, max rel err 6.74e-03; phase 22 evaluated, max 0.219 deg | integral [ok] z Re=+0.13 Im=+0.69 | Hotelling [ok] k=14 T2=12.0 p=0.979 | logged: raw hist mean=+0.17 std=0.72, shape hist mean=-0.05 std=0.91, neighbour corr 0.94
    integral / S_N - 1: -0.00105 +- 0.00132 (Re), +0.00046 +- 0.00213 (Im)
    relative sigma in the gated bins: median 4.29e-03, max 8.43e-03; T 293s
  3000 Hz: 13 gated bins; S_N coarsening changes them by <= 7.91e-04, 0.032 deg; fission changes the source-group slab integral by 1.1675
  hf1 3000 Hz (eta 5): FAIL (STD-C) bins [FAIL] n=26 bad=1 max|z|=3.10; amp 13 evaluated, max rel err 7.17e-03; phase 13 evaluated, max 0.309 deg | integral [ok] z Re=+0.75 Im=-2.08 | Hotelling [ok] k=14 T2=38.7 p=0.612 | logged: raw hist mean=+0.01 std=1.39, shape hist mean=+0.21 std=2.00, neighbour corr 0.87
    integral / S_N - 1: +0.00239 +- 0.00101 (Re), +0.00101 +- 0.00147 (Im)
    relative sigma in the gated bins: median 2.24e-03, max 4.88e-03; T 87s
hf2: 2 group(s), 100 cm, S_N k = 0.99819847
  1000 Hz: 136 gated bins; S_N coarsening changes them by <= 6.54e-05, 0.005 deg; fission changes the source-group slab integral by 5.1388
  hf2 1000 Hz (eta 5): PASS (STD-C) bins [ok] n=272 bad=0 max|z|=2.29; amp 136 evaluated, max rel err 6.69e-03; phase 132 evaluated, max 0.233 deg | integral [ok] z Re=+0.39 Im=+1.14 | Hotelling [ok] k=15 T2=10.7 p=0.995 | logged: raw hist mean=+0.54 std=0.75, shape hist mean=-0.01 std=0.86, neighbour corr 0.93
    integral / S_N - 1: -0.00282 +- 0.00261 (Re), +0.00047 +- 0.00214 (Im)
    relative sigma in the gated bins: median 4.48e-03, max 9.03e-03; T 1413s
  3000 Hz: 80 gated bins; S_N coarsening changes them by <= 1.14e-04, 0.010 deg; fission changes the source-group slab integral by 1.5735
  hf2 3000 Hz (eta 5): FAIL (STD-C) bins [FAIL] n=160 bad=4 max|z|=3.34; amp 80 evaluated, max rel err 6.34e-03; phase 80 evaluated, max 0.637 deg | integral [ok] z Re=+0.22 Im=+1.70 | Hotelling [ok] k=17 T2=27.0 p=0.975 | logged: raw hist mean=+0.64 std=1.30, shape hist mean=-0.08 std=1.47, neighbour corr 0.85
    integral / S_N - 1: -0.00222 +- 0.00147 (Re), +0.00034 +- 0.00128 (Im)
    relative sigma in the gated bins: median 2.70e-03, max 6.73e-03; T 226s

High-frequency limit: 2/4 gate checks passed
  FAILED: hf1 3000 Hz
  FAILED: hf2 3000 Hz
```
