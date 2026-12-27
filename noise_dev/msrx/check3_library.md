# Check 3: multigroup library for msrnoise's TRIGA deck

CASMO-70, hist32, per material, from 1000000 x 400 active CE histories; the same number for the other runs. Host c318-014.ls6.tacc.utexas.edu, 64 threads per rank, launcher 'ibrun'. openmc-dev 77d4ea7c2, ce_mg_triga 1e32451, msrnoise 365de00, data endfb-vii.1-hdf5.

- geometry.xml sha256 b849d8b85592740b
- materials.xml sha256 ede8507b2400dbd7
- casmo70_hist32_kin.h5 sha256 e407c8722aaf2633
- casmo70_hist32_kin_cm.h5 sha256 2707cd637d23cceb

| quantity | CE | MG | MG - CE |
|---|---|---|---|
| k | 0.99481+/-0.00005 | 0.99559+/-0.00004 | +78 ± 6 pcm |
| 1 - k_p/k | 7.2887e-03 ± 6.7e-05 | 7.1671e-03 ± 5.9e-05 | -1.67 ± 1.22 % |
| physical delayed fraction | 6.4638e-03 | 6.4638e-03 | -0.00 % |
| production in z [-40, -10) | 0.21777 | 0.21775 | -0.01 % |

CE IFP: beta_eff (7.1603+/-0.0162)e-03, Lambda_eff (5.1339+/-0.0027)e-05 s (published 7.166e-3 ± 0.24 %, 5.1335e-5 s ± 0.07 %; k 0.99473). Lambda_eff in MG is not measured here: OpenMC has no IFP in multigroup mode.

Axial production by 6 cm layer from z = -40 (share, MG/CE - 1):
  0.03 % -0.57 %; 0.08 % -0.20 %; 0.21 % -0.04 %; 6.13 % -0.08 %; 15.33 % +0.02 %; 19.22 % +0.05 %; 19.64 % +0.06 %; 18.44 % -0.03 %; 13.32 % -0.06 %; 7.61 % -0.07 %
R1 bins above 1e-3 of the peak (623): production-weighted rms of MG/CE - 1 0.24 %, of its statistical error 0.21 %; largest difference 3.0 %.

Library quality:
- fuel (114): largest relative error of a group total, median 0.010; worst fuel_10816_5046 0.02, fuel_2979_5050 0.02, fuel_2969_5048 0.02, fuel_10817_5047 0.02
- other (69): largest relative error of a group total, median 0.020; worst Stainless_Steel_4728 1.41, Stainless_Steel_4720 1.41, Stainless_Steel_4706 1.41, Stainless_Steel_4684 1.41
- 4 materials with an empty group, replaced whole by a donor of the same name: Aluminum_4662 (1 groups), Stainless_Steel_4684 (5 groups), Stainless_Steel_4706 (3 groups), Stainless_Steel_4728 (2 groups)
- 1/v: 757 entries above 5 % error replaced by the pooled group value
- prompt + delayed against nu-fission of the same run: largest relative difference 6.9e-05
- fission data OpenMC reads: vector, tallied split
