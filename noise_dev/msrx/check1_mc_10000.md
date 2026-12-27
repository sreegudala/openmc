# Check 1: branch at 10000 Hz

20 replicas x 20 batches x 2000 static particles (nskip 20, static_inactive 200), base seed 56001; noise.keff 1.067338130337 (closed form; ref_inf 1.067338130337); host c318-016.ls6.tacc.utexas.edu, NOISE_THREADS 12, OpenMC 5af9fa08b
  10000 Hz (eta 5, cancellation): PASS n=4 bad=0 z_mean=+1.00 z_std=0.38 max|z|=1.43; amp: 2 evaluated, max rel err 2.02e-03; phase: 2 evaluated, max 0.108 deg
    group 1: dphi/phi0 = 5.800553e-05+4.410798e-04j +- (6.6e-07, 9.5e-07); closed form 5.705729e-05+4.403005e-04j
    group 2: dphi/phi0 = -5.431106e-06+4.525753e-04j +- (4.3e-07, 4.5e-07); closed form -5.934404e-06+4.523215e-04j
  10000 Hz source integral: mean -6.633234e-04+0.000000e+00j vs -dSigma_t phi_0 -6.633445e-04; z Re +0.05, Im +0.00 -> PASS
    phi0_2/phi0_1 0.14299 (closed 0.14288); static k 1.06741 +- 0.00025 (correlated; noise.keff 1.067338); generations/batch 15; T 177 s, wall per replica 9 s
Gate 10000 Hz: PASS
