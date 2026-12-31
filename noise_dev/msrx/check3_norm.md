# Check 3: normalisation of the noise cases

noise.keff 2, 1 rad/s, k 0.99559; 16 replicas; host c318-016.ls6.tacc.utexas.edu, openmc-dev 515f4db69.

| case | expected | result | z (Re, Im) |
|---|---|---|---|
| src | 0.98535-0.00172j | 0.98299-0.00169j ± 0.00098 ± 0.00004j | -2.40, +0.81 |
| nu | 1.97942-0.00341j | 1.97817-0.00333j ± 0.00123 ± 0.00007j | -1.02, +1.09 |
| nu_lower + nu_upper | 1.97942-0.00341j | 1.98179-0.00326j ± 0.00223 ± 0.00006j | +1.06, +2.55 |

Normalisation: PASS
