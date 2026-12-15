# High-frequency limit: bin-size test (hf1, 10 kHz)

```
bins (cm)  reps   Im sum, % of |ref|      z     Re sum, %           z   worst gated bin |z|
       1     60   +0.633 +- 0.037  +17.32   -0.224 +- 0.040   -5.55   19.12
     0.5     60   +0.197 +- 0.050   +3.96   -0.005 +- 0.048   -0.10   4.74
    0.25    240   +0.017 +- 0.024   +0.69   -0.025 +- 0.021   -1.18   2.36
     0.1    240   -0.004 +- 0.028   -0.15   -0.013 +- 0.026   -0.51   0.66
    0.25     20   +0.130 +- 0.059   +2.20   +0.038 +- 0.067   +0.56   3.13
    0.25     60   +0.159 +- 0.044   +3.61   +0.010 +- 0.042   +0.25   3.17
  hf1 10000 Hz, 0.1 cm bins (240): PASS (STD-C) bins [ok] n=14 bad=0 max|z|=1.59; amp 7 evaluated, max rel err 1.04e-03; phase 7 evaluated, max 0.036 deg | integral [ok] z Re=-0.44 Im=+0.07 | Hotelling [ok] k=14 T2=19.2 p=0.211 | logged: raw hist mean=-0.08 std=0.71, shape hist mean=-0.07 std=0.67, neighbour corr 0.55
```
