# Check 2: branch at 100 Hz

20 replicas x 20 batches x 10000 static particles (nskip 20, static_inactive 200), base seed 63001; host c318-016.ls6.tacc.utexas.edu, NOISE_THREADS 12, OpenMC 8ed247ea9
  100 Hz (eta 5, cancellation): PASS (STD-C) bins [ok] n=120 bad=0 max|z|=1.93; amp 60 evaluated, max rel err 4.03e-03; phase 60 evaluated, max 0.158 deg | integral [ok] z Re=+0.46 Im=+0.13 | Hotelling [ok] k=14 T2=26.9 p=0.793 | logged: raw hist mean=+0.30 std=0.71, shape hist mean=+0.01 std=1.70, neighbour corr 0.97
    60 of 60 entries gated; relative sigma median 3.0e-03; difference to S_N max 4.03e-03, 0.16 deg
  100 Hz source integral: mean -6.860890e-04+0.000000e+00j vs -dSigma_t phi_0 -6.860761e-04; z Re -0.07, Im +0.00 -> PASS
    static k 1.31451 (S_N 1.314464); generations/batch 518; wall per replica 871 s
Gate 100 Hz: PASS
