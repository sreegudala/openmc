# Check 1: branch at 100 Hz

20 replicas x 20 batches x 2000 static particles (nskip 20, static_inactive 200), base seed 54001; noise.keff 1.067338130337 (closed form; ref_inf 1.067338130337); host c318-014.ls6.tacc.utexas.edu, NOISE_THREADS 12, OpenMC 5af9fa08b
  100 Hz (eta 3): PASS n=4 bad=0 z_mean=+0.51 z_std=0.44 max|z|=0.95; amp: 2 evaluated, max rel err 6.05e-04; phase: 2 evaluated, max 0.180 deg
    group 1: dphi/phi0 = -1.526760e-02+3.863992e-02j +- (1.5e-04, 2.2e-04); closed form -1.539643e-02+3.861583e-02j
    group 2: dphi/phi0 = -1.545556e-02+3.895715e-02j +- (1.4e-04, 2.0e-04); closed form -1.558506e-02+3.892630e-02j
  100 Hz source integral: mean -6.635221e-04+0.000000e+00j vs -dSigma_t phi_0 -6.634192e-04; z Re -0.35, Im +0.00 -> PASS
    phi0_2/phi0_1 0.14287 (closed 0.14288); static k 1.06709 +- 0.00025 (correlated; noise.keff 1.067338); generations/batch 1310; T 7662 s, wall per replica 383 s
Gate 100 Hz: PASS
