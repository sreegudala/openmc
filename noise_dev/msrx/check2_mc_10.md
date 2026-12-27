# Check 2: branch at 10 Hz

20 replicas x 20 batches x 10000 static particles (nskip 20, static_inactive 200), base seed 62001; host c318-013.ls6.tacc.utexas.edu, NOISE_THREADS 12, OpenMC 8ed247ea9
  10 Hz (eta 5): PASS (STD-C) bins [ok] n=120 bad=0 max|z|=2.54; amp 60 evaluated, max rel err 7.87e-03; phase 60 evaluated, max 0.083 deg | integral [ok] z Re=+0.72 Im=-1.89 | Hotelling [ok] k=12 T2=15.4 p=0.838 | logged: raw hist mean=-0.53 std=1.27, shape hist mean=+0.04 std=0.94, neighbour corr 0.95
    60 of 60 entries gated; relative sigma median 3.5e-03; difference to S_N max 7.87e-03, 0.08 deg
  10 Hz source integral: mean -6.836311e-04+0.000000e+00j vs -dSigma_t phi_0 -6.838046e-04; z Re +0.91, Im +0.00 -> PASS
    static k 1.31453 (S_N 1.314464); generations/batch 1116; wall per replica 1991 s
Gate 10 Hz: PASS
