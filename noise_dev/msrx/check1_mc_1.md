# Check 1: branch at 1 Hz

20 replicas x 20 batches x 2000 static particles (nskip 20, static_inactive 200), base seed 52001; noise.keff 1.067338130337 (closed form; ref_inf 1.067338130337); host c318-016.ls6.tacc.utexas.edu, NOISE_THREADS 12, OpenMC 5af9fa08b
  1 Hz (eta 1): PASS n=4 bad=0 z_mean=-0.45 z_std=1.19 max|z|=1.53; amp: 2 evaluated, max rel err 3.18e-03; phase: 2 evaluated, max 0.138 deg
    group 1: dphi/phi0 = -1.125668e-01+1.136739e-02j +- (4.8e-04, 2.1e-04); closed form -1.127638e-01+1.166193e-02j
    group 2: dphi/phi0 = -1.133915e-01+1.137405e-02j +- (4.5e-04, 2.0e-04); closed form -1.137257e-01+1.168521e-02j
  1 Hz source integral: mean -6.638739e-04+0.000000e+00j vs -dSigma_t phi_0 -6.640890e-04; z Re +0.65, Im +0.00 -> PASS
    phi0_2/phi0_1 0.14307 (closed 0.14288); static k 1.06736 +- 0.00025 (correlated; noise.keff 1.067338); generations/batch 887; T 5036 s, wall per replica 252 s
Gate 1 Hz: PASS
