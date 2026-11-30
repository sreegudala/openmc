# Stage 8c log

```
Stage 8c n=1
  Abeille batches [146, 147, 148, 150, 144, 148, 147, 146, 150, 149, 149, 149, 144, 148, 145, 148, 148, 149, 149, 145]
  c=170 fast vs Abeille: PASS n=38074 bad=0 max|t|=2.14; integral t Re=+0.29 Im=-1.15; Hotelling k=2 p=0.466; modulus OpenMC/Abeille - 1 median -0.905
  c=170 thermal vs Abeille: PASS n=38020 bad=2 max|t|=3.80; integral t Re=+0.29 Im=-1.15; Hotelling k=5 p=0.900; modulus OpenMC/Abeille - 1 median -0.904
  c=340 fast vs Abeille: PASS n=38074 bad=0 max|t|=1.96; integral t Re=+0.10 Im=-0.96; Hotelling k=2 p=0.613; modulus OpenMC/Abeille - 1 median -0.922
  c=340 thermal vs Abeille: PASS n=38020 bad=1 max|t|=3.61; integral t Re=+0.09 Im=-0.97; Hotelling k=5 p=0.954; modulus OpenMC/Abeille - 1 median -0.923
  fast cancellation 170 vs 340: PASS integral t Re=+1.28 Im=-0.87; Hotelling p=0.193
  thermal cancellation 170 vs 340: PASS integral t Re=+1.31 Im=-0.90; Hotelling p=0.178
  pin_top c=170 forward vs contraction: PASS paired t Re=+0.61 Im=-1.12; P0 +6.13168e-04+6.88477e-01j, P1 +2.21490e-04+3.87509e-02j, fission +5.88745e-04+9.98361e-03j
    pin_top (thermal, normalised), forward map sum: +1.85891e-02+5.85415e-01j +- 1.37e-01
    pin_top (thermal, normalised), contraction: +1.42340e-03+7.37211e-01j +- 2.66e-03
    pin_top (thermal, normalised), Abeille map sum: -7.50627e-02+3.50836e+00j +- 1.27e+00
  pin_top c=340 forward vs contraction: PASS paired t Re=-1.21 Im=+0.23; P0 +6.69704e-04+6.90377e-01j, P1 +2.25233e-04+3.86372e-02j, fission +5.53606e-04+8.93078e-03j
    pin_top (thermal, normalised), forward map sum: -3.90851e-02+7.85481e-01j +- 2.10e-01
    pin_top (thermal, normalised), contraction: +1.44854e-03+7.37945e-01j +- 2.20e-03
    pin_top (thermal, normalised), Abeille map sum: -7.50627e-02+3.50836e+00j +- 1.27e+00
  pin_bottom c=170 forward vs contraction: PASS paired t Re=+0.60 Im=-1.13; P0 +5.22029e-04-6.56663e-01j, P1 +1.90687e-04-1.77219e-02j, fission +1.23471e-03+3.70536e-02j
    pin_bottom (thermal, normalised), forward map sum: +1.89811e-02-7.93010e-01j +- 1.40e-01
    pin_bottom (thermal, normalised), contraction: +1.94742e-03-6.37331e-01j +- 2.23e-03
    pin_bottom (thermal, normalised), Abeille map sum: -7.17607e-02-5.83912e-01j +- 1.28e+00
  pin_bottom c=340 forward vs contraction: PASS paired t Re=-1.23 Im=+0.33; P0 +6.10890e-04-6.55445e-01j, P1 +1.87854e-04-1.78459e-02j, fission +1.14716e-03+3.59616e-02j
    pin_bottom (thermal, normalised), forward map sum: -3.86035e-02-5.67450e-01j +- 2.12e-01
    pin_bottom (thermal, normalised), contraction: +1.94591e-03-6.37330e-01j +- 2.54e-03
    pin_bottom (thermal, normalised), Abeille map sum: -7.17607e-02-5.83912e-01j +- 1.28e+00

Stage 8c: 10/10 gate checks passed
```
