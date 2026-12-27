# Check 3: normalisation of the noise cases

noise.keff 2, 1 rad/s, k 0.99540; 14 replicas; host NETL-A94395-KC, openmc-dev 7ee490a17.

| case | expected | result | z (Re, Im) |
|---|---|---|---|
| src | 0.98498-0.00172j | 0.98961-0.00162j ± 0.00301 ± 0.00014j | +1.54, +0.73 |
| nu | 1.97906-0.00340j | 1.98078-0.00343j ± 0.00326 ± 0.00017j | +0.53, -0.14 |
| nu_lower + nu_upper | 1.97906-0.00340j | 1.98446-0.00342j ± 0.00598 ± 0.00009j | +0.90, -0.22 |

Normalisation: PASS
