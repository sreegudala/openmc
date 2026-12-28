# Check 3: Lambda_eff and beta_eff of the multigroup library

1000000 x 400 active histories per run; host c318-017.ls6.tacc.utexas.edu; openmc-dev 7ee490a17.

| run | k |
|---|---|
| mg | 0.99559 ± 0.00004 |
| mg_prompt | 0.98845 ± 0.00004 |
| mg_a400 | 0.97668 ± 0.00004 |
| mg_a800 | 0.95978 ± 0.00004 |
| mg_b2 | 1.00975 ± 0.00005 |

| quantity | CE (IFP) | MG | MG/CE - 1 |
|---|---|---|---|
| Lambda_eff (s) | 5.1339e-05 ± 2.7e-08 | 5.0376e-05 ± 2.9e-07 | -1.88 ± 0.56 % |
| beta_eff | 7.1603e-03 ± 1.6e-05 | 7.1488e-03 ± 3.6e-05 | -0.16 ± 0.55 % |

Secants 1/k: alpha 400: (4.8611+/-0.0156)e-05 s, alpha 800: (4.6846+/-0.0080)e-05 s
