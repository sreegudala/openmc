# High-frequency limit

```
hf1: 1 group(s), 60 cm, S_N k = 1.00000411
  1000 Hz: S_N refinement changes the 23 gated bins by <= 1.19e-04, 0.005 deg; fission changes them by <= 80.385, 120.44 deg, and the slab integral by 3.639
  hf1 1000 Hz (eta 5): PASS (STD-C) bins [ok] n=46 bad=0 max|z|=2.31; amp 0 evaluated, max rel err nan; phase 0 evaluated, max nan deg | integral [ok] z Re=+0.30 Im=-1.31 | Hotelling [ok] k=1 T2=0.3 p=0.625 | logged: raw hist mean=-0.23 std=1.07, shape hist mean=+0.19 std=1.27, neighbour corr 0.93
    relative sigma in the gated bins: median 3.22e-02, max 7.93e-02; T 4s
  3000 Hz: S_N refinement changes the 13 gated bins by <= 1.97e-04, 0.008 deg; fission changes them by <= 3.828, 74.95 deg, and the slab integral by 1.167
  hf1 3000 Hz (eta 5): FAIL (STD-C) bins [FAIL] n=26 bad=2 max|z|=5.37; amp 0 evaluated, max rel err nan; phase 2 evaluated, max 0.531 deg | integral [ok] z Re=+0.57 Im=-0.75 | Hotelling [ok] k=1 T2=0.1 p=0.752 | logged: raw hist mean=-0.14 std=1.71, shape hist mean=+0.28 std=1.90, neighbour corr 0.92
    relative sigma in the gated bins: median 2.03e-02, max 4.53e-02; T 1s
  10000 Hz: S_N refinement changes the 7 gated bins by <= 4.17e-04, 0.021 deg; fission changes them by <= 0.507, 29.51 deg, and the slab integral by 0.351
  hf1 10000 Hz (eta 5): FAIL (STD-C) bins [FAIL] n=14 bad=2 max|z|=4.78; amp 1 evaluated, max rel err 1.85e-02; phase 1 evaluated, max 0.005 deg | integral [ok] z Re=+1.07 Im=+1.34 | Hotelling [ok] k=1 T2=0.1 p=0.757 | logged: raw hist mean=+0.24 std=2.18, shape hist mean=-0.16 std=3.36, neighbour corr 0.71
    relative sigma in the gated bins: median 2.25e-02, max 4.09e-02; T 1s
hf2: 2 group(s), 100 cm, S_N k = 0.99819847
  1000 Hz: S_N refinement changes the 136 gated bins by <= 1.63e-05, 0.001 deg; fission changes them by <= inf, 135.00 deg, and the slab integral by inf
  hf2 1000 Hz (eta 5): FAIL (STD-C) bins [FAIL] n=272 bad=3 max|z|=3.85; amp 2 evaluated, max rel err 1.72e-02; phase 0 evaluated, max nan deg | integral [ok] z Re=-0.15 Im=-0.69 | Hotelling [ok] k=1 T2=0.0 p=0.865 | logged: raw hist mean=-0.16 std=0.91, shape hist mean=+0.03 std=1.02, neighbour corr 0.96
    relative sigma in the gated bins: median 4.18e-02, max 9.60e-02; T 29s
  3000 Hz: S_N refinement changes the 80 gated bins by <= 2.84e-05, 0.002 deg; fission changes them by <= inf, 135.00 deg, and the slab integral by inf
  hf2 3000 Hz (eta 5): FAIL (STD-C) bins [FAIL] n=160 bad=3 max|z|=4.40; amp 4 evaluated, max rel err 1.70e-02; phase 16 evaluated, max 0.916 deg | integral [ok] z Re=+0.18 Im=-0.13 | Hotelling [ok] k=1 T2=0.0 p=0.960 | logged: raw hist mean=+0.01 std=1.05, shape hist mean=-0.04 std=1.28, neighbour corr 0.91
    relative sigma in the gated bins: median 2.21e-02, max 1.01e-01; T 13s
  10000 Hz: S_N refinement changes the 50 gated bins by <= 8.12e-05, 0.006 deg; fission changes them by <= inf, 135.00 deg, and the slab integral by inf
  hf2 10000 Hz (eta 5): FAIL (STD-C) bins [FAIL] n=100 bad=12 max|z|=16.79; amp 0 evaluated, max rel err nan; phase 6 evaluated, max 1.639 deg | integral [FAIL] z Re=-9.90 Im=+0.03 | Hotelling [ok] k=1 T2=0.1 p=0.798 | logged: raw hist mean=-1.23 std=2.62, shape hist mean=+0.03 std=1.15, neighbour corr 0.83
    relative sigma in the gated bins: median 2.34e-02, max 7.32e-02; T 4s

High-frequency limit: 1/6 gate checks passed
  FAILED: hf1 3000 Hz
  FAILED: hf1 10000 Hz
  FAILED: hf2 1000 Hz
  FAILED: hf2 3000 Hz
  FAILED: hf2 10000 Hz
```
