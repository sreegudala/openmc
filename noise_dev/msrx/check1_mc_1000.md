# Check 1: branch at 1000 Hz

20 replicas x 20 batches x 2000 static particles (nskip 20, static_inactive 200), base seed 55001; noise.keff 1.067338130337 (closed form; ref_inf 1.067338130337); host c318-016.ls6.tacc.utexas.edu, NOISE_THREADS 12, OpenMC 5af9fa08b
  1000 Hz (eta 5, cancellation): PASS n=4 bad=0 z_mean=+0.47 z_std=0.30 max|z|=0.74; amp: 2 evaluated, max rel err 5.01e-04; phase: 2 evaluated, max 0.101 deg
    group 1: dphi/phi0 = -1.118706e-04+4.476186e-03j +- (1.0e-05, 1.2e-05); closed form -1.192646e-04+4.473750e-03j
    group 2: dphi/phi0 = -1.768835e-04+4.512741e-03j +- (1.1e-05, 9.5e-06); closed form -1.847990e-04+4.510583e-03j
  1000 Hz source integral: mean -6.641081e-04+0.000000e+00j vs -dSigma_t phi_0 -6.634946e-04; z Re -2.44, Im +0.00 -> PASS
    phi0_2/phi0_1 0.14289 (closed 0.14288); static k 1.06749 +- 0.00025 (correlated; noise.keff 1.067338); generations/batch 256; T 1706 s, wall per replica 85 s
Gate 1000 Hz: PASS
