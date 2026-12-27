# Check 2: branch at 1000 Hz

20 replicas x 20 batches x 10000 static particles (nskip 20, static_inactive 200), base seed 64001; host c318-016.ls6.tacc.utexas.edu, NOISE_THREADS 12, OpenMC 8ed247ea9
  1000 Hz (eta 5, cancellation): FAIL (STD-C) bins [FAIL] n=96 bad=1 max|z|=3.29; amp 48 evaluated, max rel err 5.95e-03; phase 48 evaluated, max 0.106 deg | integral [ok] z Re=+0.30 Im=-1.83 | Hotelling [ok] k=17 T2=25.1 p=0.980 | logged: raw hist mean=-0.62 std=1.14, shape hist mean=-0.17 std=0.98, neighbour corr 0.77
    48 of 60 entries gated; relative sigma median 2.0e-03; difference to S_N max 5.95e-03, 0.11 deg
  1000 Hz source integral: mean -6.848189e-04+0.000000e+00j vs -dSigma_t phi_0 -6.849471e-04; z Re +0.81, Im +0.00 -> PASS
    static k 1.31428 (S_N 1.314464); generations/batch 38; wall per replica 64 s
Gate 1000 Hz: FAIL
