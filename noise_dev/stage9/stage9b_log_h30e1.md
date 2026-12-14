# Stage 9b: TRIGA dry run
EPS 0.1, noise.keff 1.001392, detectors det0, det1, det2, det3, det4, det5, arc0, arc1, arc2, arc3, arc4, arc5; reciprocity detectors arc0, arc3, arc5

## 30 Hz (eta 1)
  arc0: forward -1.5128e-04+2.7045e-04j (sigma 0.008), contraction -1.5119e-04+2.6557e-04j (sigma 0.012; P1 share 6.0e-04; 2 cm and 4 cm voxels change it by 7.1e-04, 3.6e-03); |fwd/contr| - 1 +0.0141, phase diff -0.43 deg; T fwd 56189s adj 1274954s; FOM adj/fwd 0.02
    drho estimate -16.9 +- 16.5 pcm
    sum|w| adjoint arc0: generation ratio 0.9967 (939 generations fitted), peak/first 1.06, generations/batch 518 -> ok
  arc3: forward -5.0493e-06+8.2317e-06j (sigma 0.014), contraction -5.4766e-06+7.5653e-06j (sigma 0.045; P1 share 5.9e-04; 2 cm and 4 cm voxels change it by 7.5e-04, 3.6e-03); |fwd/contr| - 1 +0.0340, phase diff -4.38 deg; T fwd 56189s adj 429242s; FOM adj/fwd 0.01
    drho estimate -92.7 +- 56.2 pcm
    sum|w| adjoint arc3: generation ratio 0.9961 (239 generations fitted), peak/first 6.95, generations/batch 108 -> ok
  arc5: forward -8.7627e-07+1.3843e-06j (sigma 0.025), contraction -6.9945e-07+1.2646e-06j (sigma 0.102; P1 share 6.2e-04; 2 cm and 4 cm voxels change it by 7.3e-04, 3.6e-03); |fwd/contr| - 1 +0.1336, phase diff +3.39 deg; T fwd 56189s adj 393015s; FOM adj/fwd 0.01
    drho estimate -34.2 +- 136.6 pcm
    sum|w| adjoint arc5: generation ratio 0.9949 (58 generations fitted), peak/first 28.70, generations/batch 29 -> ok
  reciprocity: PASS paired t -0.03 +1.55 -1.84 +1.95 +2.04 +1.07, integral t +0.05 +2.21, Hotelling p 0.048
    sum|w| forward A: generation ratio 0.9934 (984 generations fitted), peak/first 1.30, generations/batch 742 -> ok
  meshes: no stage9b_fwd_B_h30_30Hz.npz
  logged: dF/F0 -1.7080e-02+2.2077e-02j against G0 drho_N5 -1.7799e-02+2.2264e-02j (ratio - 1 -0.021, -0.91 deg)
    det0: dd/d0 -1.3085e-02+2.3174e-02j (sigma dd 0.010, d0 0.042); against G0 drho_N5 -0.066, -9.19 deg
    det1: dd/d0 -1.4023e-02+2.3083e-02j (sigma dd 0.012, d0 0.066); against G0 drho_N5 -0.052, -7.36 deg
    det2: dd/d0 -1.2212e-02+2.0382e-02j (sigma dd 0.021, d0 0.122); against G0 drho_N5 -0.166, -7.71 deg
    det3: dd/d0 -1.4962e-02+2.4423e-02j (sigma dd 0.031, d0 0.168); against G0 drho_N5 +0.005, -7.15 deg
    det4: dd/d0 -1.1852e-02+1.8415e-02j (sigma dd 0.049, d0 0.380); against G0 drho_N5 -0.232, -5.87 deg
    det5: dd/d0 -4.9498e-02+7.8844e-02j (sigma dd 0.087, d0 0.939); against G0 drho_N5 +2.266, -6.52 deg
    arc0: dd/d0 -1.3275e-02+2.3732e-02j (sigma dd 0.008, d0 0.017); against G0 drho_N5 -0.046, -9.42 deg
    arc1: dd/d0 -1.4334e-02+2.4475e-02j (sigma dd 0.009, d0 0.033); against G0 drho_N5 -0.005, -8.29 deg
    arc2: dd/d0 -1.3508e-02+2.2406e-02j (sigma dd 0.012, d0 0.044); against G0 drho_N5 -0.082, -7.56 deg
    arc3: dd/d0 -1.5829e-02+2.5806e-02j (sigma dd 0.014, d0 0.089); against G0 drho_N5 +0.062, -7.12 deg
    arc4: dd/d0 -1.5073e-02+2.3595e-02j (sigma dd 0.020, d0 0.139); against G0 drho_N5 -0.018, -6.07 deg
    arc5: dd/d0 -1.6650e-02+2.6303e-02j (sigma dd 0.025, d0 0.167); against G0 drho_N5 +0.092, -6.31 deg
    static k (active static generations, replica means): 1.00177 +- 0.00020; against noise.keff +38 pcm

Logged (amendment 2026-11-28): reciprocity offset as a reactivity gap of the transposed game, fitted over 3 frequency-detector points: drho -23.0 +- 15.7 pcm, chi2 1.7 / 2 (like-for-like eigenvalue gap: -16 +- 8 pcm)

Stage 9b: 5/6 gate checks passed
  FAIL meshes 30 Hz
