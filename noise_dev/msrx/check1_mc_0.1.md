# Check 1: branch at 0.1 Hz

20 replicas x 20 batches x 2000 static particles (nskip 20, static_inactive 200), base seed 51001; noise.keff 1.067338130337 (closed form; ref_inf 1.067338130337); host c318-016.ls6.tacc.utexas.edu, NOISE_THREADS 12, OpenMC 5af9fa08b
  0.1 Hz (eta 1): PASS n=4 bad=0 z_mean=+0.98 z_std=0.99 max|z|=1.92; amp: 2 evaluated, max rel err 7.55e-03; phase: 2 evaluated, max 0.183 deg
    group 1: dphi/phi0 = -1.326499e-01+4.973501e-02j +- (6.1e-04, 4.9e-04); closed form -1.338181e-01+4.968638e-02j
    group 2: dphi/phi0 = -1.336627e-01+4.976098e-02j +- (6.4e-04, 4.9e-04); closed form -1.347832e-01+4.969096e-02j
  0.1 Hz source integral: mean -6.635899e-04+0.000000e+00j vs -dSigma_t phi_0 -6.635495e-04; z Re -0.12, Im +0.00 -> PASS
    phi0_2/phi0_1 0.14284 (closed 0.14288); static k 1.06764 +- 0.00025 (correlated; noise.keff 1.067338); generations/batch 1293; T 7430 s, wall per replica 372 s
Gate 0.1 Hz: PASS
