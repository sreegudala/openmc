# Stage 9b: TRIGA dry run
EPS 0.1, noise.keff 1.001392, detectors det0, det1, det2, det3, det4, det5, arc0, arc1, arc2, arc3, arc4, arc5; reciprocity detectors arc0, arc3, arc5

## 0.1 Hz (eta 1)
  arc0: forward -5.8513e-04+2.2795e-04j (sigma 0.009), contraction -5.9314e-04+2.2667e-04j (sigma 0.009; P1 share 5.9e-04; 2 cm and 4 cm voxels change it by 7.0e-04, 3.5e-03); |fwd/contr| - 1 -0.0110, phase diff -0.37 deg; T fwd 73028s adj 982332s; FOM adj/fwd 0.07
    drho estimate +4.7 +- 7.1 pcm
    sum|w| adjoint arc0: generation ratio 0.9958 (780 generations fitted), peak/first 1.00, generations/batch 441 -> ok
  arc3: forward -1.7785e-05+6.8937e-06j (sigma 0.010), contraction -1.8307e-05+7.2250e-06j (sigma 0.041; P1 share 5.9e-04; 2 cm and 4 cm voxels change it by 7.2e-04, 3.5e-03); |fwd/contr| - 1 -0.0308, phase diff +0.35 deg; T fwd 73028s adj 376256s; FOM adj/fwd 0.01
    drho estimate +17.9 +- 23.8 pcm
    sum|w| adjoint arc3: generation ratio 0.9960 (231 generations fitted), peak/first 5.01, generations/batch 102 -> ok
  arc5: forward -3.1059e-06+1.1965e-06j (sigma 0.017), contraction -3.0677e-06+1.1135e-06j (sigma 0.101; P1 share 6.0e-04; 2 cm and 4 cm voxels change it by 7.3e-04, 3.5e-03); |fwd/contr| - 1 +0.0199, phase diff -1.12 deg; T fwd 73028s adj 368641s; FOM adj/fwd 0.01
    drho estimate -14.7 +- 60.3 pcm
    sum|w| adjoint arc5: generation ratio 0.9948 (55 generations fitted), peak/first 31.75, generations/batch 28 -> ok
  reciprocity: PASS paired t +1.29 +0.76 -0.14 +0.28 -0.74 +0.46, integral t +1.33 +0.22, Hotelling p 0.394
    sum|w| forward A: generation ratio 0.9948 (1230 generations fitted), peak/first 1.32, generations/batch 901 -> ok
  meshes A vs B (12 detectors' delta d and dF/F0): PASS max |paired t| 1.03, integral -0.33 +0.16, Hotelling p 0.998, pair correlation -0.03; dF/F0 A -5.2158e-02+1.9988e-02j B -5.1976e-02+1.9919e-02j
    sum|w| forward B: generation ratio 0.9949 (1268 generations fitted), peak/first 1.33, generations/batch 928 -> ok
  logged: dF/F0 -5.2158e-02+1.9988e-02j against G0 drho_N5 -5.2846e-02+2.0068e-02j (ratio - 1 -0.012, -0.17 deg)
    det0: dd/d0 -4.9997e-02+1.9589e-02j (sigma dd 0.009, d0 0.033); against G0 drho_N5 -0.050, -0.60 deg
    det1: dd/d0 -6.4831e-02+2.5283e-02j (sigma dd 0.010, d0 0.103); against G0 drho_N5 +0.231, -0.51 deg
    det2: dd/d0 -6.4642e-02+2.5610e-02j (sigma dd 0.015, d0 0.126); against G0 drho_N5 +0.230, -0.82 deg
    det3: dd/d0 -4.7550e-02+1.8677e-02j (sigma dd 0.018, d0 0.282); against G0 drho_N5 -0.096, -0.65 deg
    det4: dd/d0 -1.0878e-01+4.0031e-02j (sigma dd 0.034, d0 0.532); against G0 drho_N5 +1.050, +0.59 deg
    det5: dd/d0 -8.1354e-02+2.9603e-02j (sigma dd 0.043, d0 0.581); against G0 drho_N5 +0.532, +0.80 deg
    arc0: dd/d0 -5.2099e-02+2.0296e-02j (sigma dd 0.009, d0 0.018); against G0 drho_N5 -0.011, -0.49 deg
    arc1: dd/d0 -5.2062e-02+2.0276e-02j (sigma dd 0.008, d0 0.023); against G0 drho_N5 -0.012, -0.48 deg
    arc2: dd/d0 -4.8400e-02+1.8727e-02j (sigma dd 0.010, d0 0.056); against G0 drho_N5 -0.082, -0.36 deg
    arc3: dd/d0 -4.8829e-02+1.8926e-02j (sigma dd 0.010, d0 0.093); against G0 drho_N5 -0.074, -0.39 deg
    arc4: dd/d0 -5.9158e-02+2.2687e-02j (sigma dd 0.015, d0 0.099); against G0 drho_N5 +0.121, -0.19 deg
    arc5: dd/d0 -6.6598e-02+2.5656e-02j (sigma dd 0.017, d0 0.236); against G0 drho_N5 +0.263, -0.27 deg
    static k (active static generations, replica means): 1.00142 +- 0.00021; against noise.keff +2 pcm

## 0.3 Hz (eta 1)
  arc0: forward -5.3747e-04+1.0781e-04j (sigma 0.009), contraction -5.3912e-04+1.0803e-04j (sigma 0.010; P1 share 6.1e-04; 2 cm and 4 cm voxels change it by 7.6e-04, 3.8e-03); |fwd/contr| - 1 -0.0030, phase diff -0.01 deg; T fwd 59653s adj 748925s; FOM adj/fwd 0.07
    drho estimate +2.0 +- 8.9 pcm
    sum|w| adjoint arc0: generation ratio 0.9944 (629 generations fitted), peak/first 1.00, generations/batch 373 -> ok
  arc3: forward -1.6344e-05+3.2515e-06j (sigma 0.012), contraction -1.6307e-05+3.2154e-06j (sigma 0.031; P1 share 6.0e-04; 2 cm and 4 cm voxels change it by 7.5e-04, 3.8e-03); |fwd/contr| - 1 +0.0026, phase diff -0.10 deg; T fwd 59653s adj 282956s; FOM adj/fwd 0.03
    drho estimate -1.9 +- 22.4 pcm
    sum|w| adjoint arc3: generation ratio 0.9943 (199 generations fitted), peak/first 6.51, generations/batch 90 -> ok
  arc5: forward -2.8540e-06+5.7103e-07j (sigma 0.017), contraction -2.9858e-06+4.2230e-07j (sigma 0.078; P1 share 6.2e-04; 2 cm and 4 cm voxels change it by 7.5e-04, 3.8e-03); |fwd/contr| - 1 -0.0348, phase diff -3.26 deg; T fwd 59653s adj 289730s; FOM adj/fwd 0.01
    drho estimate +16.9 +- 51.2 pcm
    sum|w| adjoint arc5: generation ratio 0.9952 (55 generations fitted), peak/first 21.28, generations/batch 27 -> ok
  reciprocity: PASS paired t +0.23 -0.07 +0.59 -0.08 +0.16 +1.68, integral t +0.23 -0.01, Hotelling p 0.526
    sum|w| forward A: generation ratio 0.9937 (1060 generations fitted), peak/first 1.31, generations/batch 773 -> ok
  meshes A vs B (12 detectors' delta d and dF/F0): PASS max |paired t| 1.64, integral -0.67 +0.31, Hotelling p 0.848, pair correlation 0.18; dF/F0 A -4.7906e-02+9.3798e-03j B -4.7555e-02+9.3041e-03j
    sum|w| forward B: generation ratio 0.9938 (1036 generations fitted), peak/first 1.32, generations/batch 787 -> ok
  logged: dF/F0 -4.7906e-02+9.3798e-03j against G0 drho_N5 -4.7981e-02+9.2675e-03j (ratio - 1 -0.001, -0.15 deg)
    det0: dd/d0 -4.5916e-02+9.1644e-03j (sigma dd 0.010, d0 0.041); against G0 drho_N5 -0.042, -0.36 deg
    det1: dd/d0 -5.1386e-02+1.0311e-02j (sigma dd 0.011, d0 0.088); against G0 drho_N5 +0.072, -0.41 deg
    det2: dd/d0 -5.5902e-02+1.1061e-02j (sigma dd 0.011, d0 0.156); against G0 drho_N5 +0.166, -0.26 deg
    det3: dd/d0 -4.3802e-02+8.9022e-03j (sigma dd 0.020, d0 0.250); against G0 drho_N5 -0.085, -0.56 deg
    det4: dd/d0 -3.9071e-01+7.7048e-02j (sigma dd 0.032, d0 0.619); against G0 drho_N5 +7.149, -0.22 deg
    det5: dd/d0 -9.0014e-02+1.6695e-02j (sigma dd 0.055, d0 0.836); against G0 drho_N5 +0.873, +0.42 deg
    arc0: dd/d0 -4.7178e-02+9.4638e-03j (sigma dd 0.009, d0 0.015); against G0 drho_N5 -0.015, -0.41 deg
    arc1: dd/d0 -4.7377e-02+9.5029e-03j (sigma dd 0.009, d0 0.034); against G0 drho_N5 -0.011, -0.41 deg
    arc2: dd/d0 -4.7832e-02+9.5275e-03j (sigma dd 0.010, d0 0.047); against G0 drho_N5 -0.002, -0.33 deg
    arc3: dd/d0 -5.4667e-02+1.0875e-02j (sigma dd 0.012, d0 0.090); against G0 drho_N5 +0.141, -0.32 deg
    arc4: dd/d0 -5.6712e-02+1.1398e-02j (sigma dd 0.015, d0 0.170); against G0 drho_N5 +0.184, -0.43 deg
    arc5: dd/d0 -7.4361e-02+1.4878e-02j (sigma dd 0.017, d0 0.309); against G0 drho_N5 +0.552, -0.38 deg
    static k (active static generations, replica means): 1.00131 +- 0.00019; against noise.keff -8 pcm

## 1 Hz (eta 1)
  arc0: forward -5.1163e-04+6.1288e-05j (sigma 0.009), contraction -5.1316e-04+6.2613e-05j (sigma 0.011; P1 share 5.8e-04; 2 cm and 4 cm voxels change it by 7.7e-04, 3.8e-03); |fwd/contr| - 1 -0.0032, phase diff +0.13 deg; T fwd 55620s adj 658555s; FOM adj/fwd 0.07
    drho estimate +2.5 +- 10.0 pcm
    sum|w| adjoint arc0: generation ratio 0.9935 (572 generations fitted), peak/first 1.00, generations/batch 343 -> ok
  arc3: forward -1.5249e-05+1.7847e-06j (sigma 0.015), contraction -1.5658e-05+1.6499e-06j (sigma 0.028; P1 share 5.9e-04; 2 cm and 4 cm voxels change it by 7.7e-04, 3.8e-03); |fwd/contr| - 1 -0.0249, phase diff -0.66 deg; T fwd 55620s adj 251880s; FOM adj/fwd 0.06
    drho estimate +16.7 +- 22.2 pcm
    sum|w| adjoint arc3: generation ratio 0.9936 (190 generations fitted), peak/first 4.57, generations/batch 85 -> ok
  arc5: forward -2.7839e-06+3.2102e-07j (sigma 0.019), contraction -3.1479e-06+4.0799e-07j (sigma 0.068; P1 share 5.9e-04; 2 cm and 4 cm voxels change it by 7.8e-04, 3.8e-03); |fwd/contr| - 1 -0.1172, phase diff +0.81 deg; T fwd 55620s adj 294321s; FOM adj/fwd 0.01
    drho estimate +83.6 +- 44.1 pcm
    sum|w| adjoint arc5: generation ratio 0.9926 (52 generations fitted), peak/first 27.12, generations/batch 27 -> ok
  reciprocity: PASS paired t +0.27 +1.07 +1.79 -0.81 +0.97 -0.95, integral t +0.40 -0.77, Hotelling p 0.304
    sum|w| forward A: generation ratio 0.9929 (947 generations fitted), peak/first 1.31, generations/batch 719 -> ok
  meshes A vs B (12 detectors' delta d and dF/F0): FAIL max |paired t| 3.44, integral -1.09 +1.15, Hotelling p 0.707, pair correlation 0.14; dF/F0 A -4.5696e-02+5.1769e-03j B -4.5061e-02+5.0330e-03j
    sum|w| forward B: generation ratio 0.9930 (941 generations fitted), peak/first 1.31, generations/batch 721 -> ok
  logged: dF/F0 -4.5696e-02+5.1769e-03j against G0 drho_N5 -4.5766e-02+5.1214e-03j (ratio - 1 -0.001, -0.08 deg)
    det0: dd/d0 -4.4971e-02+5.3418e-03j (sigma dd 0.009, d0 0.040); against G0 drho_N5 -0.017, -0.39 deg
    det1: dd/d0 -4.5574e-02+5.3714e-03j (sigma dd 0.009, d0 0.077); against G0 drho_N5 -0.004, -0.34 deg
    det2: dd/d0 -5.2357e-02+6.2105e-03j (sigma dd 0.017, d0 0.153); against G0 drho_N5 +0.145, -0.38 deg
    det3: dd/d0 -7.0978e-02+8.4734e-03j (sigma dd 0.025, d0 0.206); against G0 drho_N5 +0.552, -0.42 deg
    det4: dd/d0 -3.1211e-02+3.6381e-03j (sigma dd 0.040, d0 0.308); against G0 drho_N5 -0.318, -0.26 deg
    det5: dd/d0 -3.3494e-02+3.8372e-03j (sigma dd 0.047, d0 0.488); against G0 drho_N5 -0.268, -0.15 deg
    arc0: dd/d0 -4.6544e-02+5.5756e-03j (sigma dd 0.009, d0 0.017); against G0 drho_N5 +0.018, -0.45 deg
    arc1: dd/d0 -4.4410e-02+5.2706e-03j (sigma dd 0.009, d0 0.029); against G0 drho_N5 -0.029, -0.38 deg
    arc2: dd/d0 -4.2619e-02+5.0568e-03j (sigma dd 0.010, d0 0.043); against G0 drho_N5 -0.068, -0.38 deg
    arc3: dd/d0 -4.2427e-02+4.9655e-03j (sigma dd 0.015, d0 0.078); against G0 drho_N5 -0.072, -0.29 deg
    arc4: dd/d0 -4.5284e-02+5.4346e-03j (sigma dd 0.011, d0 0.141); against G0 drho_N5 -0.010, -0.46 deg
    arc5: dd/d0 -5.0772e-02+5.8547e-03j (sigma dd 0.019, d0 0.163); against G0 drho_N5 +0.110, -0.19 deg
    static k (active static generations, replica means): 1.00132 +- 0.00026; against noise.keff -7 pcm

## 3 Hz (eta 1)
  arc0: forward -4.9842e-04+8.3662e-05j (sigma 0.007), contraction -4.9337e-04+8.2944e-05j (sigma 0.009; P1 share 6.0e-04; 2 cm and 4 cm voxels change it by 7.5e-04, 3.7e-03); |fwd/contr| - 1 +0.0102, phase diff +0.01 deg; T fwd 55147s adj 649069s; FOM adj/fwd 0.06
    drho estimate -7.2 +- 8.5 pcm
    sum|w| adjoint arc0: generation ratio 0.9935 (564 generations fitted), peak/first 1.00, generations/batch 336 -> ok
  arc3: forward -1.5106e-05+2.4769e-06j (sigma 0.011), contraction -1.5241e-05+2.4604e-06j (sigma 0.030; P1 share 6.0e-04; 2 cm and 4 cm voxels change it by 7.7e-04, 3.8e-03); |fwd/contr| - 1 -0.0084, phase diff -0.14 deg; T fwd 55147s adj 257362s; FOM adj/fwd 0.03
    drho estimate +5.7 +- 22.7 pcm
    sum|w| adjoint arc3: generation ratio 0.9932 (190 generations fitted), peak/first 4.03, generations/batch 86 -> ok
  arc5: forward -2.5984e-06+4.2128e-07j (sigma 0.017), contraction -2.9561e-06+5.5907e-07j (sigma 0.053; P1 share 6.1e-04; 2 cm and 4 cm voxels change it by 7.5e-04, 3.7e-03); |fwd/contr| - 1 -0.1250, phase diff +1.50 deg; T fwd 55147s adj 288415s; FOM adj/fwd 0.02
    drho estimate +91.9 +- 35.5 pcm
    sum|w| adjoint arc5: generation ratio 0.9943 (54 generations fitted), peak/first 36.12, generations/batch 26 -> ok
  reciprocity: PASS paired t -1.45 +0.30 +2.55 +0.58 +0.10 -1.26, integral t -1.33 +0.47, Hotelling p 0.370
    sum|w| forward A: generation ratio 0.9929 (956 generations fitted), peak/first 1.31, generations/batch 717 -> ok
  meshes A vs B (12 detectors' delta d and dF/F0): PASS max |paired t| 1.59, integral -0.08 +0.06, Hotelling p 0.947, pair correlation 0.20; dF/F0 A -4.4567e-02+6.7831e-03j B -4.4532e-02+6.7761e-03j
    sum|w| forward B: generation ratio 0.9932 (966 generations fitted), peak/first 1.31, generations/batch 725 -> ok
  logged: dF/F0 -4.4567e-02+6.7831e-03j against G0 drho_N5 -4.4732e-02+6.6911e-03j (ratio - 1 -0.003, -0.15 deg)
    det0: dd/d0 -4.4213e-02+7.3934e-03j (sigma dd 0.007, d0 0.043); against G0 drho_N5 -0.009, -0.99 deg
    det1: dd/d0 -4.1553e-02+6.8652e-03j (sigma dd 0.008, d0 0.061); against G0 drho_N5 -0.069, -0.87 deg
    det2: dd/d0 -3.9673e-02+6.5673e-03j (sigma dd 0.013, d0 0.130); against G0 drho_N5 -0.111, -0.89 deg
    det3: dd/d0 -3.2457e-02+5.4335e-03j (sigma dd 0.022, d0 0.257); against G0 drho_N5 -0.272, -1.00 deg
    det4: dd/d0 -5.0363e-02+8.7862e-03j (sigma dd 0.037, d0 0.449); against G0 drho_N5 +0.130, -1.39 deg
    det5: dd/d0 -6.8319e-02+1.1199e-02j (sigma dd 0.047, d0 0.727); against G0 drho_N5 +0.531, -0.80 deg
    arc0: dd/d0 -4.4804e-02+7.5205e-03j (sigma dd 0.007, d0 0.014); against G0 drho_N5 +0.004, -1.02 deg
    arc1: dd/d0 -4.2879e-02+7.1096e-03j (sigma dd 0.006, d0 0.027); against G0 drho_N5 -0.039, -0.91 deg
    arc2: dd/d0 -4.3487e-02+7.1891e-03j (sigma dd 0.007, d0 0.050); against G0 drho_N5 -0.025, -0.88 deg
    arc3: dd/d0 -4.1504e-02+6.8051e-03j (sigma dd 0.011, d0 0.076); against G0 drho_N5 -0.070, -0.80 deg
    arc4: dd/d0 -4.0606e-02+6.6082e-03j (sigma dd 0.018, d0 0.116); against G0 drho_N5 -0.090, -0.74 deg
    arc5: dd/d0 -3.5310e-02+5.7248e-03j (sigma dd 0.017, d0 0.173); against G0 drho_N5 -0.209, -0.70 deg
    static k (active static generations, replica means): 1.00146 +- 0.00020; against noise.keff +6 pcm

## 10 Hz (eta 1)
  arc0: forward -4.1333e-04+2.0706e-04j (sigma 0.009), contraction -4.1308e-04+2.0698e-04j (sigma 0.014; P1 share 5.9e-04; 2 cm and 4 cm voxels change it by 7.3e-04, 3.8e-03); |fwd/contr| - 1 +0.0006, phase diff +0.01 deg; T fwd 54869s adj 742304s; FOM adj/fwd 0.03
    drho estimate -0.4 +- 12.9 pcm
    sum|w| adjoint arc0: generation ratio 0.9942 (617 generations fitted), peak/first 1.00, generations/batch 368 -> ok
  arc3: forward -1.2515e-05+6.0483e-06j (sigma 0.011), contraction -1.2459e-05+6.5809e-06j (sigma 0.034; P1 share 5.9e-04; 2 cm and 4 cm voxels change it by 7.4e-04, 3.8e-03); |fwd/contr| - 1 -0.0135, phase diff +2.05 deg; T fwd 54869s adj 290826s; FOM adj/fwd 0.02
    drho estimate +20.8 +- 27.2 pcm
    sum|w| adjoint arc3: generation ratio 0.9941 (208 generations fitted), peak/first 4.93, generations/batch 93 -> ok
  arc5: forward -2.2293e-06+1.0753e-06j (sigma 0.020), contraction -2.1962e-06+1.2024e-06j (sigma 0.070; P1 share 5.7e-04; 2 cm and 4 cm voxels change it by 7.6e-04, 3.8e-03); |fwd/contr| - 1 -0.0115, phase diff +2.95 deg; T fwd 54869s adj 301283s; FOM adj/fwd 0.01
    drho estimate +24.5 +- 56.1 pcm
    sum|w| adjoint arc5: generation ratio 0.9936 (54 generations fitted), peak/first 71.25, generations/batch 27 -> ok
  reciprocity: PASS paired t -0.05 -0.17 -0.30 +0.02 -1.44 -0.98, integral t -0.07 -0.13, Hotelling p 0.620
    sum|w| forward A: generation ratio 0.9933 (979 generations fitted), peak/first 1.30, generations/batch 729 -> ok
  meshes A vs B (12 detectors' delta d and dF/F0): FAIL max |paired t| 3.71, integral +2.07 -1.86, Hotelling p 0.951, pair correlation 0.06; dF/F0 A -3.7857e-02+1.6597e-02j B -3.8673e-02+1.7011e-02j
    sum|w| forward B: generation ratio 0.9935 (1027 generations fitted), peak/first 1.31, generations/batch 758 -> ok
  logged: dF/F0 -3.7857e-02+1.6597e-02j against G0 drho_N5 -3.8708e-02+1.6397e-02j (ratio - 1 -0.017, -0.72 deg)
    det0: dd/d0 -3.5804e-02+1.7824e-02j (sigma dd 0.009, d0 0.041); against G0 drho_N5 -0.049, -3.51 deg
    det1: dd/d0 -3.9615e-02+1.9267e-02j (sigma dd 0.010, d0 0.068); against G0 drho_N5 +0.048, -2.98 deg
    det2: dd/d0 -4.0476e-02+2.0018e-02j (sigma dd 0.016, d0 0.105); against G0 drho_N5 +0.074, -3.36 deg
    det3: dd/d0 -3.0287e-02+1.5038e-02j (sigma dd 0.026, d0 0.170); against G0 drho_N5 -0.196, -3.45 deg
    det4: dd/d0 -4.6436e-02+2.1820e-02j (sigma dd 0.045, d0 0.369); against G0 drho_N5 +0.220, -2.21 deg
    det5: dd/d0 -6.5518e-02+3.1604e-02j (sigma dd 0.058, d0 0.458); against G0 drho_N5 +0.730, -2.79 deg
    arc0: dd/d0 -3.5875e-02+1.7971e-02j (sigma dd 0.009, d0 0.013); against G0 drho_N5 -0.046, -3.65 deg
    arc1: dd/d0 -3.6847e-02+1.8001e-02j (sigma dd 0.009, d0 0.028); against G0 drho_N5 -0.024, -3.08 deg
    arc2: dd/d0 -3.9946e-02+1.9448e-02j (sigma dd 0.007, d0 0.039); against G0 drho_N5 +0.057, -3.00 deg
    arc3: dd/d0 -4.1680e-02+2.0144e-02j (sigma dd 0.011, d0 0.094); against G0 drho_N5 +0.101, -2.84 deg
    arc4: dd/d0 -4.3609e-02+2.1222e-02j (sigma dd 0.011, d0 0.129); against G0 drho_N5 +0.154, -2.99 deg
    arc5: dd/d0 -4.3151e-02+2.0814e-02j (sigma dd 0.020, d0 0.179); against G0 drho_N5 +0.140, -2.79 deg
    static k (active static generations, replica means): 1.00132 +- 0.00020; against noise.keff -7 pcm

## 30 Hz (eta 1)
  arc0: forward -1.5164e-04+2.6597e-04j (sigma 0.007), contraction -1.6170e-04+2.7143e-04j (sigma 0.011; P1 share 5.9e-04; 2 cm and 4 cm voxels change it by 7.3e-04, 3.8e-03); |fwd/contr| - 1 -0.0309, phase diff -1.09 deg; T fwd 55192s adj 1284055s; FOM adj/fwd 0.02
    drho estimate +5.7 +- 15.0 pcm
    sum|w| adjoint arc0: generation ratio 0.9967 (918 generations fitted), peak/first 1.00, generations/batch 516 -> ok
  arc3: forward -4.8807e-06+7.8346e-06j (sigma 0.015), contraction -5.1955e-06+8.1465e-06j (sigma 0.035; P1 share 5.8e-04; 2 cm and 4 cm voxels change it by 7.4e-04, 3.9e-03); |fwd/contr| - 1 -0.0447, phase diff -0.61 deg; T fwd 55192s adj 450652s; FOM adj/fwd 0.02
    drho estimate +22.9 +- 41.3 pcm
    sum|w| adjoint arc3: generation ratio 0.9966 (257 generations fitted), peak/first 15.85, generations/batch 111 -> ok
  arc5: forward -9.2489e-07+1.3957e-06j (sigma 0.031), contraction -9.1388e-07+1.3391e-06j (sigma 0.090; P1 share 6.0e-04; 2 cm and 4 cm voxels change it by 7.4e-04, 3.8e-03); |fwd/contr| - 1 +0.0328, phase diff -0.78 deg; T fwd 55192s adj 458171s; FOM adj/fwd 0.01
    drho estimate -36.0 +- 113.0 pcm
    sum|w| adjoint arc5: generation ratio 0.9966 (60 generations fitted), peak/first 32.01, generations/batch 31 -> ok
  reciprocity: FAIL paired t +2.99 +1.38 -0.09 -2.11 -1.20 +0.46, integral t +3.18 -2.14, Hotelling p 0.032
    sum|w| forward A: generation ratio 0.9937 (1042 generations fitted), peak/first 1.31, generations/batch 758 -> ok
  meshes A vs B (12 detectors' delta d and dF/F0): PASS max |paired t| 1.83, integral +0.33 -1.52, Hotelling p 0.992, pair correlation 0.05; dF/F0 A -1.7165e-02+2.1767e-02j B -1.7226e-02+2.2123e-02j
    sum|w| forward B: generation ratio 0.9943 (1134 generations fitted), peak/first 1.32, generations/batch 824 -> ok
  logged: dF/F0 -1.7165e-02+2.1767e-02j against G0 drho_N5 -1.7799e-02+2.2264e-02j (ratio - 1 -0.027, -0.38 deg)
    det0: dd/d0 -1.4693e-02+2.5040e-02j (sigma dd 0.009, d0 0.045); against G0 drho_N5 +0.019, -8.24 deg
    det1: dd/d0 -1.4206e-02+2.3250e-02j (sigma dd 0.013, d0 0.057); against G0 drho_N5 -0.044, -7.22 deg
    det2: dd/d0 -1.4909e-02+2.3771e-02j (sigma dd 0.021, d0 0.173); against G0 drho_N5 -0.016, -6.54 deg
    det3: dd/d0 -1.0960e-02+1.6747e-02j (sigma dd 0.030, d0 0.232); against G0 drho_N5 -0.298, -5.44 deg
    det4: dd/d0 -2.7143e-02+4.2827e-02j (sigma dd 0.061, d0 0.575); against G0 drho_N5 +0.779, -6.27 deg
    det5: dd/d0 -1.5497e-02+2.3907e-02j (sigma dd 0.111, d0 0.589); against G0 drho_N5 -0.000, -5.69 deg
    arc0: dd/d0 -1.3678e-02+2.3991e-02j (sigma dd 0.007, d0 0.013); against G0 drho_N5 -0.031, -8.95 deg
    arc1: dd/d0 -1.4226e-02+2.3533e-02j (sigma dd 0.007, d0 0.031); against G0 drho_N5 -0.035, -7.49 deg
    arc2: dd/d0 -1.4944e-02+2.3676e-02j (sigma dd 0.010, d0 0.050); against G0 drho_N5 -0.018, -6.38 deg
    arc3: dd/d0 -1.5176e-02+2.4360e-02j (sigma dd 0.015, d0 0.077); against G0 drho_N5 +0.007, -6.72 deg
    arc4: dd/d0 -1.4241e-02+2.2165e-02j (sigma dd 0.020, d0 0.221); against G0 drho_N5 -0.076, -5.92 deg
    arc5: dd/d0 -1.7984e-02+2.7140e-02j (sigma dd 0.031, d0 0.164); against G0 drho_N5 +0.142, -5.11 deg
    static k (active static generations, replica means): 1.00141 +- 0.00028; against noise.keff +2 pcm

## 100 Hz (eta 3)
  arc0: forward 2.2602e-05+1.0274e-04j (sigma 0.012), contraction 2.2310e-05+1.0362e-04j (sigma 0.021; P1 share 5.5e-04; 2 cm and 4 cm voxels change it by 8.0e-04, 3.8e-03); |fwd/contr| - 1 -0.0076, phase diff -0.26 deg; T fwd 45850s adj 1949574s; FOM adj/fwd 0.01
    drho estimate -7.8 +- 75.1 pcm
    sum|w| adjoint arc0: generation ratio 0.9978 (1230 generations fitted), peak/first 1.94, generations/batch 654 -> ok
  arc3: forward 3.1037e-07+3.3480e-06j (sigma 0.033), contraction 3.3489e-07+3.4681e-06j (sigma 0.059; P1 share 5.7e-04; 2 cm and 4 cm voxels change it by 7.9e-04, 3.8e-03); |fwd/contr| - 1 -0.0350, phase diff +0.22 deg; T fwd 45850s adj 687947s; FOM adj/fwd 0.02
    drho estimate +36.0 +- 200.7 pcm
    sum|w| adjoint arc3: generation ratio 0.9979 (304 generations fitted), peak/first 31.56, generations/batch 130 -> ok
  arc5: forward 3.0000e-08+6.0867e-07j (sigma 0.075), contraction 6.5507e-08+4.9392e-07j (sigma 0.133; P1 share 6.7e-04; 2 cm and 4 cm voxels change it by 7.7e-04, 3.7e-03); |fwd/contr| - 1 +0.2231, phase diff +4.73 deg; T fwd 45850s adj 660258s; FOM adj/fwd 0.02
    drho estimate +143.8 +- 573.2 pcm
    sum|w| adjoint arc5: generation ratio 0.9969 (61 generations fitted), peak/first 72.90, generations/batch 34 -> ok
  reciprocity: PASS paired t +0.16 -0.14 -0.72 -0.48 -0.62 +2.08, integral t +0.13 -0.48, Hotelling p 0.703
    sum|w| forward A: generation ratio 0.9924 (868 generations fitted), peak/first 1.30, generations/batch 637 -> ok
  meshes A vs B (12 detectors' delta d and dF/F0): PASS max |paired t| 1.36, integral -0.57 -0.11, Hotelling p 0.998, pair correlation -0.05; dF/F0 A -2.5462e-03+1.0258e-02j B -2.5013e-03+1.0269e-02j
    sum|w| forward B: generation ratio 0.9951 (1182 generations fitted), peak/first 1.32, generations/batch 809 -> ok
  logged: dF/F0 -2.5462e-03+1.0258e-02j against G0 drho_N5 -2.4913e-03+1.0369e-02j (ratio - 1 -0.009, +0.43 deg)
    det0: dd/d0 1.8140e-03+9.1996e-03j (sigma dd 0.020, d0 0.048); against G0 drho_N5 -0.121, -24.67 deg
    det1: dd/d0 1.6075e-03+1.0906e-02j (sigma dd 0.023, d0 0.070); against G0 drho_N5 +0.034, -21.90 deg
    det2: dd/d0 1.1338e-03+9.4682e-03j (sigma dd 0.051, d0 0.128); against G0 drho_N5 -0.106, -20.34 deg
    det3: dd/d0 9.7889e-04+1.2695e-02j (sigma dd 0.077, d0 0.187); against G0 drho_N5 +0.194, -17.92 deg
    det4: dd/d0 5.3690e-04+1.4888e-02j (sigma dd 0.166, d0 0.411); against G0 drho_N5 +0.397, -15.58 deg
    det5: dd/d0 6.5425e-03+5.8105e-02j (sigma dd 0.223, d0 0.985); against G0 drho_N5 +4.483, -19.93 deg
    arc0: dd/d0 2.0007e-03+9.0942e-03j (sigma dd 0.012, d0 0.016); against G0 drho_N5 -0.127, -25.92 deg
    arc1: dd/d0 1.3484e-03+9.3584e-03j (sigma dd 0.014, d0 0.029); against G0 drho_N5 -0.113, -21.71 deg
    arc2: dd/d0 1.3090e-03+9.5733e-03j (sigma dd 0.020, d0 0.052); against G0 drho_N5 -0.094, -21.30 deg
    arc3: dd/d0 7.7872e-04+8.4002e-03j (sigma dd 0.033, d0 0.084); against G0 drho_N5 -0.209, -18.81 deg
    arc4: dd/d0 8.7528e-04+1.0291e-02j (sigma dd 0.059, d0 0.125); against G0 drho_N5 -0.031, -18.37 deg
    arc5: dd/d0 7.1086e-04+1.4423e-02j (sigma dd 0.075, d0 0.215); against G0 drho_N5 +0.354, -16.33 deg
    static k (active static generations, replica means): 1.00166 +- 0.00032; against noise.keff +27 pcm

Logged (amendment 2026-11-28): reciprocity offset as a reactivity gap of the transposed game, fitted over 21 frequency-detector points: drho +3.8 +- 3.6 pcm, chi2 13.2 / 20 (like-for-like eigenvalue gap: -16 +- 8 pcm)

Stage 9b: 46/49 gate checks passed
  FAIL meshes 1 Hz
  FAIL meshes 10 Hz
  FAIL reciprocity 30 Hz
