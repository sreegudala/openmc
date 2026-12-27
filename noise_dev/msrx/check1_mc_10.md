# Check 1: branch at 10 Hz

20 replicas x 20 batches x 2000 static particles (nskip 20, static_inactive 200), base seed 53001; noise.keff 1.067338130337 (closed form; ref_inf 1.067338130337); host c318-016.ls6.tacc.utexas.edu, NOISE_THREADS 12, OpenMC 5af9fa08b
  10 Hz (eta 1): PASS n=4 bad=0 z_mean=+0.19 z_std=0.82 max|z|=0.96; amp: 2 evaluated, max rel err 3.20e-03; phase: 2 evaluated, max 0.085 deg
    group 1: dphi/phi0 = -1.051986e-01+2.733760e-02j +- (4.5e-04, 2.5e-04); closed form -1.049034e-01+2.709481e-02j
    group 2: dphi/phi0 = -1.059661e-01+2.751107e-02j +- (4.2e-04, 2.5e-04); closed form -1.058131e-01+2.730566e-02j
  10 Hz source integral: mean -6.640760e-04+0.000000e+00j vs -dSigma_t phi_0 -6.643815e-04; z Re +1.03, Im +0.00 -> PASS
    phi0_2/phi0_1 0.14308 (closed 0.14288); static k 1.06793 +- 0.00025 (correlated; noise.keff 1.067338); generations/batch 937; T 5056 s, wall per replica 253 s
Gate 10 Hz: PASS
