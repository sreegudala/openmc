# Check 2: branch at 1 Hz

20 replicas x 20 batches x 10000 static particles (nskip 20, static_inactive 200), base seed 61001; host c318-017.ls6.tacc.utexas.edu, NOISE_THREADS 12, OpenMC 8ed247ea9
  1 Hz (eta 1): PASS (STD-C) bins [ok] n=120 bad=0 max|z|=1.45; amp 60 evaluated, max rel err 4.70e-03; phase 60 evaluated, max 0.011 deg | integral [ok] z Re=-0.88 Im=+0.29 | Hotelling [ok] k=11 T2=6.2 p=0.978 | logged: raw hist mean=-0.27 std=0.61, shape hist mean=+0.01 std=0.76, neighbour corr 0.90
    60 of 60 entries gated; relative sigma median 3.6e-03; difference to S_N max 4.70e-03, 0.01 deg
  1 Hz source integral: mean -6.858268e-04+0.000000e+00j vs -dSigma_t phi_0 -6.855784e-04; z Re -1.65, Im +0.00 -> PASS
    static k 1.31465 (S_N 1.314464); generations/batch 1113; wall per replica 1852 s
Gate 1 Hz: PASS
