# Check 3: the added absorption alpha/v in CE and in MG

1000000 x 400 active histories per run; host c318-016.ls6.tacc.utexas.edu; openmc-dev 515f4db69. CE: alpha/v from B10.

| alpha (1/s) | k CE | k MG | (1/k - 1/k0)/alpha CE (s) | MG (s) | MG/CE - 1 |
|---|---|---|---|---|---|
| 0 | 0.99481 | 0.99559 | | | |
| 400 | 0.97577 | 0.97668 | 4.9020e-05 ± 1.7e-07 | 4.8611e-05 ± 1.6e-07 | -0.83 ± 0.46 % |
| 800 | 0.95876 | 0.95978 | 4.7242e-05 ± 8.5e-08 | 4.6846e-05 ± 8.0e-08 | -0.84 ± 0.25 % |

Parabola in CE: 5.0798e-05 ± 3.0e-07 s, against IFP 5.1339e-05 s: -1.06 ± 0.59 % (the method's bias).
Parabola, MG/CE - 1: -0.83 ± 0.81 %.
