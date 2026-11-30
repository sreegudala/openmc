# Stage 9b: TRIGA dry run
EPS 0.1, noise.keff 1.00137, detectors det0, det1, det2, det3, det4, det5, arc0, arc1, arc2, arc3, arc4, arc5; reciprocity detectors arc0, arc3, arc5

## 0.1 Hz (eta 1)
  arc0: forward -5.9718e-04+2.3773e-04j (sigma 0.010), contraction -5.8674e-04+2.2680e-04j (sigma 0.011; P1 share 6.0e-04; 2 cm and 4 cm voxels change it by 7.1e-04, 3.6e-03); |fwd/contr| - 1 +0.0218, phase diff -0.57 deg; T fwd 73916s adj 843019s; FOM adj/fwd 0.07
    drho estimate -13.8 +- 8.7 pcm
    sum|w| adjoint arc0: generation ratio 0.9950 (692 generations fitted), peak/first 1.00, generations/batch 403 -> ok
  arc3: forward -1.8266e-05+7.1354e-06j (sigma 0.013), contraction -1.7338e-05+7.1852e-06j (sigma 0.042; P1 share 5.9e-04; 2 cm and 4 cm voxels change it by 7.2e-04, 3.5e-03); |fwd/contr| - 1 +0.0449, phase diff +1.17 deg; T fwd 73916s adj 350243s; FOM adj/fwd 0.02
    drho estimate -19.7 +- 26.6 pcm
    sum|w| adjoint arc3: generation ratio 0.9954 (223 generations fitted), peak/first 7.04, generations/batch 98 -> ok
  arc5: forward -3.1837e-06+1.2378e-06j (sigma 0.016), contraction -3.4336e-06+1.5742e-06j (sigma 0.090; P1 share 5.9e-04; 2 cm and 4 cm voxels change it by 6.9e-04, 3.5e-03); |fwd/contr| - 1 -0.0957, phase diff +3.38 deg; T fwd 73916s adj 423048s; FOM adj/fwd 0.01
    drho estimate +63.4 +- 47.6 pcm
    sum|w| adjoint arc5: generation ratio 0.9974 (58 generations fitted), peak/first 49.35, generations/batch 30 -> ok
  reciprocity: PASS paired t -1.47 -1.43 +0.91 +2.61 -0.10 -1.49, integral t -1.52 +2.46, Hotelling p 0.218
    sum|w| forward A: generation ratio 0.9950 (1247 generations fitted), peak/first 1.32, generations/batch 918 -> ok
  meshes A vs B (12 detectors' delta d and dF/F0): PASS max |paired t| 2.51, integral -0.03 -0.35, Hotelling p 0.667, pair correlation -0.18; dF/F0 A -5.3143e-02+2.0766e-02j B -5.3124e-02+2.0959e-02j
    sum|w| forward B: generation ratio 0.9951 (1294 generations fitted), peak/first 1.32, generations/batch 942 -> ok
  logged: dF/F0 -5.3143e-02+2.0766e-02j against G0 drho_N5 -5.2846e-02+2.0068e-02j (ratio - 1 +0.009, -0.55 deg)
    det0: dd/d0 -4.9381e-02+1.9577e-02j (sigma dd 0.010, d0 0.026); against G0 drho_N5 -0.060, -0.83 deg
    det1: dd/d0 -6.0008e-02+2.3772e-02j (sigma dd 0.011, d0 0.085); against G0 drho_N5 +0.142, -0.82 deg
    det2: dd/d0 -5.9865e-02+2.3600e-02j (sigma dd 0.011, d0 0.092); against G0 drho_N5 +0.138, -0.72 deg
    det3: dd/d0 -5.9550e-02+2.3582e-02j (sigma dd 0.021, d0 0.222); against G0 drho_N5 +0.133, -0.81 deg
    det4: dd/d0 -8.7310e-02+3.4118e-02j (sigma dd 0.035, d0 0.579); against G0 drho_N5 +0.658, -0.55 deg
    det5: dd/d0 -1.8597e-01+7.2633e-02j (sigma dd 0.063, d0 0.959); against G0 drho_N5 +2.532, -0.54 deg
    arc0: dd/d0 -5.2724e-02+2.0989e-02j (sigma dd 0.010, d0 0.014); against G0 drho_N5 +0.004, -0.91 deg
    arc1: dd/d0 -5.2775e-02+2.1027e-02j (sigma dd 0.010, d0 0.025); against G0 drho_N5 +0.005, -0.93 deg
    arc2: dd/d0 -5.0469e-02+2.0075e-02j (sigma dd 0.010, d0 0.038); against G0 drho_N5 -0.039, -0.90 deg
    arc3: dd/d0 -4.7740e-02+1.8649e-02j (sigma dd 0.013, d0 0.079); against G0 drho_N5 -0.093, -0.54 deg
    arc4: dd/d0 -6.2346e-02+2.4529e-02j (sigma dd 0.014, d0 0.142); against G0 drho_N5 +0.185, -0.68 deg
    arc5: dd/d0 -7.4106e-02+2.8813e-02j (sigma dd 0.016, d0 0.231); against G0 drho_N5 +0.407, -0.45 deg
    static k (active static generations, replica means): 1.00168 +- 0.00017; against noise.keff +31 pcm

## 0.3 Hz (eta 1)
  arc0: forward -5.4272e-04+1.0946e-04j (sigma 0.008), contraction -5.3703e-04+1.0898e-04j (sigma 0.010; P1 share 5.7e-04; 2 cm and 4 cm voxels change it by 7.9e-04, 3.7e-03); |fwd/contr| - 1 +0.0104, phase diff +0.07 deg; T fwd 61352s adj 702671s; FOM adj/fwd 0.06
    drho estimate -6.6 +- 8.9 pcm
    sum|w| adjoint arc0: generation ratio 0.9938 (600 generations fitted), peak/first 1.14, generations/batch 355 -> ok
  arc3: forward -1.6600e-05+3.3101e-06j (sigma 0.012), contraction -1.6817e-05+3.3084e-06j (sigma 0.035; P1 share 5.7e-04; 2 cm and 4 cm voxels change it by 7.9e-04, 3.7e-03); |fwd/contr| - 1 -0.0124, phase diff -0.15 deg; T fwd 61352s adj 290464s; FOM adj/fwd 0.02
    drho estimate +7.8 +- 24.1 pcm
    sum|w| adjoint arc3: generation ratio 0.9945 (206 generations fitted), peak/first 9.88, generations/batch 91 -> ok
  arc5: forward -2.8130e-06+5.8408e-07j (sigma 0.016), contraction -2.9742e-06+5.6907e-07j (sigma 0.070; P1 share 5.4e-04; 2 cm and 4 cm voxels change it by 7.7e-04, 3.7e-03); |fwd/contr| - 1 -0.0513, phase diff -0.90 deg; T fwd 61352s adj 302907s; FOM adj/fwd 0.01
    drho estimate +31.8 +- 45.9 pcm
    sum|w| adjoint arc5: generation ratio 0.9954 (53 generations fitted), peak/first 19.20, generations/batch 27 -> ok
  reciprocity: PASS paired t -1.07 +0.37 +0.81 +0.19 +0.01 +0.20, integral t -0.96 +0.19, Hotelling p 0.720
    sum|w| forward A: generation ratio 0.9937 (1023 generations fitted), peak/first 1.31, generations/batch 777 -> ok
  meshes A vs B (12 detectors' delta d and dF/F0): FAIL max |paired t| 3.23, integral -1.12 +0.86, Hotelling p 0.827, pair correlation 0.05; dF/F0 A -4.8379e-02+9.5127e-03j B -4.7752e-02+9.3610e-03j
    sum|w| forward B: generation ratio 0.9937 (1028 generations fitted), peak/first 1.32, generations/batch 783 -> ok
  logged: dF/F0 -4.8379e-02+9.5127e-03j against G0 drho_N5 -4.7981e-02+9.2675e-03j (ratio - 1 +0.009, -0.19 deg)
    det0: dd/d0 -4.6826e-02+9.4321e-03j (sigma dd 0.008, d0 0.026); against G0 drho_N5 -0.023, -0.46 deg
    det1: dd/d0 -4.7560e-02+9.5256e-03j (sigma dd 0.010, d0 0.051); against G0 drho_N5 -0.007, -0.39 deg
    det2: dd/d0 -4.2386e-02+8.5237e-03j (sigma dd 0.016, d0 0.195); against G0 drho_N5 -0.115, -0.44 deg
    det3: dd/d0 -4.9155e-02+9.9222e-03j (sigma dd 0.019, d0 0.229); against G0 drho_N5 +0.026, -0.48 deg
    det4: dd/d0 -3.9525e-02+8.0610e-03j (sigma dd 0.038, d0 0.349); against G0 drho_N5 -0.175, -0.60 deg
    det5: dd/d0 -1.3282e-01+2.8364e-02j (sigma dd 0.060, d0 0.691); against G0 drho_N5 +1.779, -1.12 deg
    arc0: dd/d0 -4.7766e-02+9.6333e-03j (sigma dd 0.008, d0 0.017); against G0 drho_N5 -0.003, -0.47 deg
    arc1: dd/d0 -4.6452e-02+9.3660e-03j (sigma dd 0.009, d0 0.030); against G0 drho_N5 -0.030, -0.47 deg
    arc2: dd/d0 -4.9805e-02+1.0013e-02j (sigma dd 0.010, d0 0.052); against G0 drho_N5 +0.040, -0.44 deg
    arc3: dd/d0 -5.3032e-02+1.0575e-02j (sigma dd 0.012, d0 0.094); against G0 drho_N5 +0.107, -0.34 deg
    arc4: dd/d0 -6.0648e-02+1.2102e-02j (sigma dd 0.011, d0 0.102); against G0 drho_N5 +0.266, -0.35 deg
    arc5: dd/d0 -5.5809e-02+1.1588e-02j (sigma dd 0.016, d0 0.176); against G0 drho_N5 +0.166, -0.80 deg
    static k (active static generations, replica means): 1.00193 +- 0.00022; against noise.keff +56 pcm

## 1 Hz (eta 1)
  arc0: forward -5.1505e-04+6.2314e-05j (sigma 0.009), contraction -5.1066e-04+6.1333e-05j (sigma 0.011; P1 share 6.2e-04; 2 cm and 4 cm voxels change it by 7.3e-04, 3.8e-03); |fwd/contr| - 1 +0.0087, phase diff -0.05 deg; T fwd 56599s adj 638568s; FOM adj/fwd 0.07
    drho estimate -6.2 +- 10.2 pcm
    sum|w| adjoint arc0: generation ratio 0.9933 (552 generations fitted), peak/first 1.00, generations/batch 334 -> ok
  arc3: forward -1.5868e-05+1.9206e-06j (sigma 0.011), contraction -1.5117e-05+1.6483e-06j (sigma 0.035; P1 share 6.4e-04; 2 cm and 4 cm voxels change it by 7.0e-04, 3.7e-03); |fwd/contr| - 1 +0.0511, phase diff -0.68 deg; T fwd 56599s adj 251191s; FOM adj/fwd 0.02
    drho estimate -36.9 +- 27.3 pcm
    sum|w| adjoint arc3: generation ratio 0.9932 (190 generations fitted), peak/first 10.30, generations/batch 85 -> ok
  arc5: forward -2.8002e-06+3.3639e-07j (sigma 0.021), contraction -2.7703e-06+2.8068e-07j (sigma 0.068; P1 share 6.2e-04; 2 cm and 4 cm voxels change it by 7.3e-04, 3.7e-03); |fwd/contr| - 1 +0.0129, phase diff -1.06 deg; T fwd 56599s adj 268670s; FOM adj/fwd 0.02
    drho estimate -10.4 +- 51.1 pcm
    sum|w| adjoint arc5: generation ratio 0.9928 (50 generations fitted), peak/first 18.80, generations/batch 26 -> ok
  reciprocity: PASS paired t -0.68 -1.49 -0.17 +0.62 +1.70 +1.10, integral t -0.79 +0.83, Hotelling p 0.659
    sum|w| forward A: generation ratio 0.9930 (966 generations fitted), peak/first 1.31, generations/batch 732 -> ok
  meshes A vs B (12 detectors' delta d and dF/F0): PASS max |paired t| 1.35, integral -0.91 +0.30, Hotelling p 0.849, pair correlation 0.16; dF/F0 A -4.6011e-02+5.2772e-03j B -4.5578e-02+5.2394e-03j
    sum|w| forward B: generation ratio 0.9932 (973 generations fitted), peak/first 1.31, generations/batch 725 -> ok
  logged: dF/F0 -4.6011e-02+5.2772e-03j against G0 drho_N5 -4.5766e-02+5.1214e-03j (ratio - 1 +0.006, -0.16 deg)
    det0: dd/d0 -4.5457e-02+5.4905e-03j (sigma dd 0.009, d0 0.044); against G0 drho_N5 -0.006, -0.50 deg
    det1: dd/d0 -4.1727e-02+4.9992e-03j (sigma dd 0.011, d0 0.071); against G0 drho_N5 -0.087, -0.45 deg
    det2: dd/d0 -4.8522e-02+5.7043e-03j (sigma dd 0.013, d0 0.161); against G0 drho_N5 +0.061, -0.32 deg
    det3: dd/d0 -6.0750e-02+7.2444e-03j (sigma dd 0.021, d0 0.268); against G0 drho_N5 +0.329, -0.42 deg
    det4: dd/d0 -6.6653e-02+7.9720e-03j (sigma dd 0.032, d0 0.457); against G0 drho_N5 +0.458, -0.44 deg
    det5: dd/d0 -5.1516e-02+6.1487e-03j (sigma dd 0.038, d0 0.583); against G0 drho_N5 +0.127, -0.42 deg
    arc0: dd/d0 -4.4914e-02+5.4339e-03j (sigma dd 0.009, d0 0.017); against G0 drho_N5 -0.018, -0.51 deg
    arc1: dd/d0 -4.4372e-02+5.3287e-03j (sigma dd 0.010, d0 0.020); against G0 drho_N5 -0.030, -0.46 deg
    arc2: dd/d0 -4.1119e-02+4.9318e-03j (sigma dd 0.009, d0 0.047); against G0 drho_N5 -0.101, -0.45 deg
    arc3: dd/d0 -4.4248e-02+5.3559e-03j (sigma dd 0.011, d0 0.080); against G0 drho_N5 -0.032, -0.52 deg
    arc4: dd/d0 -4.2514e-02+5.1097e-03j (sigma dd 0.016, d0 0.111); against G0 drho_N5 -0.070, -0.47 deg
    arc5: dd/d0 -4.7466e-02+5.7021e-03j (sigma dd 0.021, d0 0.205); against G0 drho_N5 +0.038, -0.47 deg
    static k (active static generations, replica means): 1.00149 +- 0.00026; against noise.keff +12 pcm

## 3 Hz (eta 1)
  arc0: forward -5.0139e-04+8.6022e-05j (sigma 0.007), contraction -4.9398e-04+8.1805e-05j (sigma 0.008; P1 share 6.1e-04; 2 cm and 4 cm voxels change it by 7.0e-04, 3.8e-03); |fwd/contr| - 1 +0.0160, phase diff -0.33 deg; T fwd 55699s adj 635569s; FOM adj/fwd 0.07
    drho estimate -12.0 +- 7.9 pcm
    sum|w| adjoint arc0: generation ratio 0.9931 (545 generations fitted), peak/first 1.00, generations/batch 330 -> ok
  arc3: forward -1.5143e-05+2.5437e-06j (sigma 0.011), contraction -1.4154e-05+2.2459e-06j (sigma 0.027; P1 share 6.2e-04; 2 cm and 4 cm voxels change it by 7.0e-04, 3.8e-03); |fwd/contr| - 1 +0.0715, phase diff -0.52 deg; T fwd 55699s adj 245390s; FOM adj/fwd 0.04
    drho estimate -52.0 +- 22.5 pcm
    sum|w| adjoint arc3: generation ratio 0.9927 (186 generations fitted), peak/first 4.21, generations/batch 85 -> ok
  arc5: forward -2.6910e-06+4.4868e-07j (sigma 0.017), contraction -2.8650e-06+5.8505e-07j (sigma 0.082; P1 share 6.1e-04; 2 cm and 4 cm voxels change it by 7.1e-04, 3.8e-03); |fwd/contr| - 1 -0.0670, phase diff +2.08 deg; T fwd 55699s adj 289367s; FOM adj/fwd 0.01
    drho estimate +51.9 +- 56.7 pcm
    sum|w| adjoint arc5: generation ratio 0.9928 (52 generations fitted), peak/first 37.44, generations/batch 26 -> ok
  reciprocity: FAIL paired t -1.56 -2.76 +0.85 +2.92 +2.04 -1.38, integral t -1.71 +3.05, Hotelling p 0.015
    sum|w| forward A: generation ratio 0.9929 (949 generations fitted), peak/first 1.31, generations/batch 717 -> ok
  meshes A vs B (12 detectors' delta d and dF/F0): PASS max |paired t| 1.21, integral +0.39 -0.91, Hotelling p 0.974, pair correlation 0.06; dF/F0 A -4.4866e-02+6.9606e-03j B -4.5047e-02+7.1154e-03j
    sum|w| forward B: generation ratio 0.9932 (992 generations fitted), peak/first 1.31, generations/batch 741 -> ok
  logged: dF/F0 -4.4866e-02+6.9606e-03j against G0 drho_N5 -4.4732e-02+6.6911e-03j (ratio - 1 +0.004, -0.31 deg)
    det0: dd/d0 -4.2740e-02+7.2750e-03j (sigma dd 0.007, d0 0.031); against G0 drho_N5 -0.041, -1.15 deg
    det1: dd/d0 -4.2052e-02+7.0709e-03j (sigma dd 0.009, d0 0.054); against G0 drho_N5 -0.057, -1.04 deg
    det2: dd/d0 -4.0733e-02+6.8220e-03j (sigma dd 0.016, d0 0.134); against G0 drho_N5 -0.087, -1.00 deg
    det3: dd/d0 -3.1119e-02+5.1085e-03j (sigma dd 0.019, d0 0.193); against G0 drho_N5 -0.303, -0.82 deg
    det4: dd/d0 -1.0856e-01+1.8882e-02j (sigma dd 0.032, d0 0.474); against G0 drho_N5 +1.436, -1.36 deg
    det5: dd/d0 -5.4731e-01+8.9664e-02j (sigma dd 0.045, d0 0.998); against G0 drho_N5 +11.262, -0.80 deg
    arc0: dd/d0 -4.4179e-02+7.5795e-03j (sigma dd 0.007, d0 0.015); against G0 drho_N5 -0.009, -1.23 deg
    arc1: dd/d0 -4.5442e-02+7.6533e-03j (sigma dd 0.008, d0 0.036); against G0 drho_N5 +0.019, -1.05 deg
    arc2: dd/d0 -4.5925e-02+7.6828e-03j (sigma dd 0.009, d0 0.066); against G0 drho_N5 +0.029, -0.99 deg
    arc3: dd/d0 -4.2419e-02+7.1253e-03j (sigma dd 0.011, d0 0.076); against G0 drho_N5 -0.049, -1.03 deg
    arc4: dd/d0 -5.5642e-02+9.1847e-03j (sigma dd 0.015, d0 0.178); against G0 drho_N5 +0.247, -0.87 deg
    arc5: dd/d0 -4.5556e-02+7.5956e-03j (sigma dd 0.017, d0 0.178); against G0 drho_N5 +0.021, -0.96 deg
    static k (active static generations, replica means): 1.00140 +- 0.00029; against noise.keff +3 pcm

## 10 Hz (eta 1)
  arc0: forward -4.2049e-04+2.1421e-04j (sigma 0.010), contraction -4.1895e-04+2.0781e-04j (sigma 0.010; P1 share 5.9e-04; 2 cm and 4 cm voxels change it by 7.8e-04, 3.7e-03); |fwd/contr| - 1 +0.0091, phase diff -0.61 deg; T fwd 56821s adj 662876s; FOM adj/fwd 0.10
    drho estimate -9.7 +- 11.0 pcm
    sum|w| adjoint arc0: generation ratio 0.9935 (573 generations fitted), peak/first 1.00, generations/batch 343 -> ok
  arc3: forward -1.2774e-05+6.3437e-06j (sigma 0.012), contraction -1.2737e-05+5.6698e-06j (sigma 0.034; P1 share 6.0e-04; 2 cm and 4 cm voxels change it by 7.7e-04, 3.7e-03); |fwd/contr| - 1 +0.0230, phase diff -2.41 deg; T fwd 56821s adj 271969s; FOM adj/fwd 0.03
    drho estimate -28.9 +- 29.0 pcm
    sum|w| adjoint arc3: generation ratio 0.9938 (196 generations fitted), peak/first 4.56, generations/batch 88 -> ok
  arc5: forward -2.2139e-06+1.0753e-06j (sigma 0.026), contraction -2.2069e-06+1.0895e-06j (sigma 0.093; P1 share 6.0e-04; 2 cm and 4 cm voxels change it by 8.0e-04, 3.7e-03); |fwd/contr| - 1 +0.0000, phase diff +0.37 deg; T fwd 56821s adj 285498s; FOM adj/fwd 0.02
    drho estimate +1.9 +- 74.7 pcm
    sum|w| adjoint arc5: generation ratio 0.9937 (54 generations fitted), peak/first 19.64, generations/batch 27 -> ok
  reciprocity: PASS paired t -0.38 -0.09 -0.04 +2.27 +2.59 -0.09, integral t -0.38 +2.46, Hotelling p 0.075
    sum|w| forward A: generation ratio 0.9934 (992 generations fitted), peak/first 1.30, generations/batch 746 -> ok
  meshes A vs B (12 detectors' delta d and dF/F0): PASS max |paired t| 2.86, integral -0.24 +1.51, Hotelling p 0.653, pair correlation -0.22; dF/F0 A -3.8533e-02+1.7227e-02j B -3.8406e-02+1.6744e-02j
    sum|w| forward B: generation ratio 0.9936 (1032 generations fitted), peak/first 1.31, generations/batch 760 -> ok
  logged: dF/F0 -3.8533e-02+1.7227e-02j against G0 drho_N5 -3.8708e-02+1.6397e-02j (ratio - 1 +0.004, -1.13 deg)
    det0: dd/d0 -3.6283e-02+1.8399e-02j (sigma dd 0.009, d0 0.037); against G0 drho_N5 -0.032, -3.93 deg
    det1: dd/d0 -3.8955e-02+1.9385e-02j (sigma dd 0.009, d0 0.056); against G0 drho_N5 +0.035, -3.50 deg
    det2: dd/d0 -3.2761e-02+1.6109e-02j (sigma dd 0.016, d0 0.151); against G0 drho_N5 -0.132, -3.23 deg
    det3: dd/d0 -3.4886e-02+1.7699e-02j (sigma dd 0.021, d0 0.181); against G0 drho_N5 -0.069, -3.94 deg
    det4: dd/d0 -4.8030e-02+2.5386e-02j (sigma dd 0.037, d0 0.572); against G0 drho_N5 +0.292, -4.90 deg
    det5: dd/d0 -2.0903e-02+1.0089e-02j (sigma dd 0.071, d0 0.547); against G0 drho_N5 -0.448, -2.81 deg
    arc0: dd/d0 -3.7102e-02+1.8901e-02j (sigma dd 0.010, d0 0.015); against G0 drho_N5 -0.010, -4.04 deg
    arc1: dd/d0 -3.7768e-02+1.8897e-02j (sigma dd 0.011, d0 0.026); against G0 drho_N5 +0.005, -3.62 deg
    arc2: dd/d0 -3.6112e-02+1.7923e-02j (sigma dd 0.010, d0 0.042); against G0 drho_N5 -0.041, -3.44 deg
    arc3: dd/d0 -3.4136e-02+1.6952e-02j (sigma dd 0.012, d0 0.090); against G0 drho_N5 -0.093, -3.45 deg
    arc4: dd/d0 -4.1579e-02+2.0086e-02j (sigma dd 0.016, d0 0.137); against G0 drho_N5 +0.098, -2.83 deg
    arc5: dd/d0 -3.0348e-02+1.4741e-02j (sigma dd 0.026, d0 0.180); against G0 drho_N5 -0.197, -2.95 deg
    static k (active static generations, replica means): 1.00109 +- 0.00029; against noise.keff -28 pcm

## 30 Hz (eta 1)
  arc0: forward -1.4974e-04+2.7145e-04j (sigma 0.009), contraction -1.5480e-04+2.6473e-04j (sigma 0.010; P1 share 6.2e-04; 2 cm and 4 cm voxels change it by 8.1e-04, 3.7e-03); |fwd/contr| - 1 +0.0109, phase diff -1.43 deg; T fwd 56374s adj 747991s; FOM adj/fwd 0.06
    drho estimate -30.2 +- 15.9 pcm
    sum|w| adjoint arc0: generation ratio 0.9942 (642 generations fitted), peak/first 1.00, generations/batch 380 -> ok
  arc3: forward -4.9193e-06+7.9999e-06j (sigma 0.014), contraction -5.2460e-06+7.9606e-06j (sigma 0.041; P1 share 6.1e-04; 2 cm and 4 cm voxels change it by 8.3e-04, 3.7e-03); |fwd/contr| - 1 -0.0149, phase diff -1.80 deg; T fwd 56374s adj 398912s; FOM adj/fwd 0.02
    drho estimate -16.6 +- 48.2 pcm
    sum|w| adjoint arc3: generation ratio 0.9958 (247 generations fitted), peak/first 6.56, generations/batch 108 -> ok
  arc5: forward -9.3598e-07+1.3910e-06j (sigma 0.024), contraction -7.0151e-07+1.4202e-06j (sigma 0.101; P1 share 6.1e-04; 2 cm and 4 cm voxels change it by 7.9e-04, 3.7e-03); |fwd/contr| - 1 +0.0584, phase diff +7.65 deg; T fwd 56374s adj 398885s; FOM adj/fwd 0.01
    drho estimate +91.0 +- 125.9 pcm
    sum|w| adjoint arc5: generation ratio 0.9971 (56 generations fitted), peak/first 27.56, generations/batch 30 -> ok
  reciprocity: FAIL paired t +2.74 +1.16 -2.38 +2.08 +0.15 -0.24, integral t +2.77 +2.08, Hotelling p 0.003
    sum|w| forward A: generation ratio 0.9935 (1015 generations fitted), peak/first 1.30, generations/batch 748 -> ok
  meshes A vs B (12 detectors' delta d and dF/F0): PASS max |paired t| 2.85, integral +1.97 +0.01, Hotelling p 0.898, pair correlation 0.03; dF/F0 A -1.7008e-02+2.2255e-02j B -1.7372e-02+2.2251e-02j
    sum|w| forward B: generation ratio 0.9946 (1133 generations fitted), peak/first 1.32, generations/batch 842 -> ok
  logged: dF/F0 -1.7008e-02+2.2255e-02j against G0 drho_N5 -1.7799e-02+2.2264e-02j (ratio - 1 -0.017, -1.25 deg)
    det0: dd/d0 -1.3643e-02+2.4616e-02j (sigma dd 0.009, d0 0.030); against G0 drho_N5 -0.013, -9.64 deg
    det1: dd/d0 -1.6479e-02+2.7959e-02j (sigma dd 0.014, d0 0.074); against G0 drho_N5 +0.139, -8.13 deg
    det2: dd/d0 -1.7844e-02+3.0457e-02j (sigma dd 0.023, d0 0.103); against G0 drho_N5 +0.238, -8.28 deg
    det3: dd/d0 -1.2339e-02+1.9638e-02j (sigma dd 0.038, d0 0.201); against G0 drho_N5 -0.186, -6.50 deg
    det4: dd/d0 -2.2135e-02+3.2242e-02j (sigma dd 0.059, d0 0.356); against G0 drho_N5 +0.372, -4.17 deg
    det5: dd/d0 -2.1196e-02+3.0144e-02j (sigma dd 0.082, d0 0.673); against G0 drho_N5 +0.293, -3.53 deg
    arc0: dd/d0 -1.3110e-02+2.3765e-02j (sigma dd 0.009, d0 0.015); against G0 drho_N5 -0.048, -9.76 deg
    arc1: dd/d0 -1.3292e-02+2.2853e-02j (sigma dd 0.008, d0 0.020); against G0 drho_N5 -0.072, -8.46 deg
    arc2: dd/d0 -1.3183e-02+2.2468e-02j (sigma dd 0.012, d0 0.047); against G0 drho_N5 -0.086, -8.24 deg
    arc3: dd/d0 -1.4758e-02+2.3999e-02j (sigma dd 0.014, d0 0.105); against G0 drho_N5 -0.012, -7.05 deg
    arc4: dd/d0 -1.3471e-02+2.0757e-02j (sigma dd 0.016, d0 0.113); against G0 drho_N5 -0.132, -5.66 deg
    arc5: dd/d0 -1.4026e-02+2.0845e-02j (sigma dd 0.024, d0 0.195); against G0 drho_N5 -0.119, -4.70 deg
    static k (active static generations, replica means): 1.00173 +- 0.00027; against noise.keff +36 pcm

## 100 Hz (eta 3)
  arc0: forward 2.3175e-05+1.0277e-04j (sigma 0.011), contraction 2.4347e-05+1.0227e-04j (sigma 0.010; P1 share 5.7e-04; 2 cm and 4 cm voxels change it by 7.3e-04, 3.9e-03); |fwd/contr| - 1 +0.0020, phase diff +0.68 deg; T fwd 46956s adj 688502s; FOM adj/fwd 0.08
    drho estimate +34.1 +- 46.7 pcm
    sum|w| adjoint arc0: generation ratio 0.9939 (611 generations fitted), peak/first 1.00, generations/batch 366 -> ok
  arc3: forward 2.4069e-07+3.4451e-06j (sigma 0.045), contraction 2.6826e-07+3.3559e-06j (sigma 0.048; P1 share 6.0e-04; 2 cm and 4 cm voxels change it by 7.5e-04, 4.0e-03); |fwd/contr| - 1 +0.0258, phase diff +0.57 deg; T fwd 46956s adj 448774s; FOM adj/fwd 0.09
    drho estimate +12.2 +- 206.5 pcm
    sum|w| adjoint arc3: generation ratio 0.9961 (273 generations fitted), peak/first 19.94, generations/batch 115 -> ok
  arc5: forward 5.2596e-08+5.6775e-07j (sigma 0.082), contraction 5.0422e-08+5.9600e-07j (sigma 0.099; P1 share 6.1e-04; 2 cm and 4 cm voxels change it by 7.5e-04, 3.9e-03); |fwd/contr| - 1 -0.0467, phase diff -0.46 deg; T fwd 46956s adj 449098s; FOM adj/fwd 0.07
    drho estimate +10.8 +- 375.1 pcm
    sum|w| adjoint arc5: generation ratio 0.9978 (65 generations fitted), peak/first 27.92, generations/batch 33 -> ok
  reciprocity: PASS paired t -1.31 -0.19 +0.05 +0.46 +0.60 -0.48, integral t -1.33 +0.50, Hotelling p 0.921
    sum|w| forward A: generation ratio 0.9927 (916 generations fitted), peak/first 1.30, generations/batch 650 -> ok
  meshes A vs B (12 detectors' delta d and dF/F0): PASS max |paired t| 1.93, integral +0.45 +1.84, Hotelling p 0.962, pair correlation -0.04; dF/F0 A -2.5599e-03+1.0332e-02j B -2.5881e-03+1.0170e-02j
    sum|w| forward B: generation ratio 0.9948 (1143 generations fitted), peak/first 1.32, generations/batch 796 -> ok
  logged: dF/F0 -2.5599e-03+1.0332e-02j against G0 drho_N5 -2.4913e-03+1.0369e-02j (ratio - 1 -0.002, +0.41 deg)
    det0: dd/d0 1.9064e-03+8.7354e-03j (sigma dd 0.013, d0 0.037); against G0 drho_N5 -0.162, -25.82 deg
    det1: dd/d0 1.7027e-03+9.7085e-03j (sigma dd 0.025, d0 0.075); against G0 drho_N5 -0.076, -23.46 deg
    det2: dd/d0 7.3812e-04+8.5974e-03j (sigma dd 0.055, d0 0.108); against G0 drho_N5 -0.191, -18.42 deg
    det3: dd/d0 9.4262e-04+8.2853e-03j (sigma dd 0.104, d0 0.208); against G0 drho_N5 -0.218, -20.00 deg
    det4: dd/d0 -1.5635e-04+1.1466e-02j (sigma dd 0.181, d0 0.406); against G0 drho_N5 +0.075, -12.73 deg
    det5: dd/d0 -8.6021e-03+2.8052e-02j (sigma dd 0.232, d0 1.000); against G0 drho_N5 +1.751, +3.54 deg
    arc0: dd/d0 2.0249e-03+8.9791e-03j (sigma dd 0.011, d0 0.015); against G0 drho_N5 -0.137, -26.22 deg
    arc1: dd/d0 1.3800e-03+9.3470e-03j (sigma dd 0.016, d0 0.022); against G0 drho_N5 -0.114, -21.91 deg
    arc2: dd/d0 1.0594e-03+8.7511e-03j (sigma dd 0.025, d0 0.049); against G0 drho_N5 -0.173, -20.41 deg
    arc3: dd/d0 6.4285e-04+9.2014e-03j (sigma dd 0.045, d0 0.087); against G0 drho_N5 -0.135, -17.51 deg
    arc4: dd/d0 3.3135e-04+1.0879e-02j (sigma dd 0.053, d0 0.135); against G0 drho_N5 +0.021, -15.26 deg
    arc5: dd/d0 8.2906e-04+8.9494e-03j (sigma dd 0.082, d0 0.176); against G0 drho_N5 -0.157, -18.80 deg
    static k (active static generations, replica means): 1.00130 +- 0.00020; against noise.keff -7 pcm

Logged (amendment 2026-11-28): reciprocity offset as a reactivity gap of the transposed game, fitted over 21 frequency-detector points: drho -11.5 +- 3.7 pcm, chi2 13.5 / 20 (like-for-like eigenvalue gap: -16 +- 8 pcm)

Stage 9b: 46/49 gate checks passed
  FAIL meshes 0.3 Hz
  FAIL reciprocity 3 Hz
  FAIL reciprocity 30 Hz
