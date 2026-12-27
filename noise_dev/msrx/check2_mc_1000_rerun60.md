# Check 2: branch at 1000 Hz

60 replicas x 20 batches x 10000 static particles (nskip 20, static_inactive 200), base seed 65001; host NETL-A94395-KC, NOISE_THREADS 2, OpenMC 3c0dd101d
  1000 Hz (eta 5, cancellation): PASS (STD-C) bins [ok] n=96 bad=0 max|z|=2.55; amp 48 evaluated, max rel err 2.90e-03; phase 48 evaluated, max 0.183 deg | integral [ok] z Re=+1.47 Im=+0.62 | Hotelling [ok] k=37 T2=35.1 p=0.997 | logged: raw hist mean=+0.66 std=0.77, shape hist mean=+0.05 std=1.00, neighbour corr 0.71
    48 of 60 entries gated; relative sigma median 1.2e-03; difference to S_N max 2.90e-03, 0.18 deg
  1000 Hz source integral: mean -6.862206e-04+0.000000e+00j vs -dSigma_t phi_0 -6.862340e-04; z Re +0.13, Im +0.00 -> PASS
    static k 1.31451 (S_N 1.314464); generations/batch 37; wall per replica 247 s
Gate 1000 Hz: PASS
