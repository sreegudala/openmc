# Check 3, static step (continuous energy)

Deck TRIGA-OpenMC_v0, msrnoise 365de00; 20000 x (150 - 50) histories, seed 1, IFP over 10 generations; endfb-vii.1-hdf5; host NETL-A94395-KC, 12 threads, 158 s; OpenMC Commit hash: ced4ecefd460798944d3c14579149e5dafa5bac4
- geometry.xml sha256 b849d8b85592740b
- materials.xml sha256 ede8507b2400dbd7
- settings.xml sha256 76682ec07efc349e

| quantity | this branch | published | difference | z |
|---|---|---|---|---|
| k | 9.94637e-01 ± 6.8e-04 | 9.94730e-01 | -9 pcm | -0.14 |
| beta | 6.97605e-03 ± 2.3e-04 | 7.16600e-03 | -2.65 % | -0.82 |
| Lambda | 5.14888e-05 ± 4.2e-07 | 5.13350e-05 | +0.30 % | +0.37 |

z uses the published standard errors for beta and Lambda; none is quoted with k, so its z counts only this run's.
Production inside mesh R1: 1.000000 of the total; lower half z in [-40, -10) 0.2170, upper half [-10, 20) 0.7830; physical delayed fraction 6.4637e-03
