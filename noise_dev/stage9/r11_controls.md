# R11 controls: fission-free static rows (2026-12-18)

Plan: `r11_plan.md`. These runs check that the R11 rows, built with the
N5 transposed library and OpenMC's noise game, reproduce ce_mg_triga's
static G rows when fission is removed. Each R11 noise row is then compared
with ce_mg_triga's row, and the angle between them is physics only if this
control agrees.

Runs (local, 20 replicas × 100 batches × 10⁴ histories, 1 Hz, η = 3,
windows on, no cancellation, `--nofission`, base seed 23001):

    python stage9/run_r11.py adjoint --detector <det> --freq 1 \
        --nofission --batches 100 --base-seed 23001

Analysis: `python stage9/r11_analyze.py` (rows G = S/V Σ_g χ_g T, with χ
and V from ce_mg_triga's `adjoint.json`). Angles are in degrees, in the
prior metric of ce_mg_triga's identifiability analysis, with the plain
angle over segments in brackets. The ± is the bootstrap sd over replicas
(1000 resamples). The floor is the angle noise alone gives (split-half
angle / 2).

| Detector | Run time | Σ_j G_j, ours / ce_mg_triga | Angle | Floor | Plain |
|---|---|---|---|---|---|
| det0 | 1472 s | 1.0037 | 0.09 ± 0.03 | 0.09 | 0.47 |
| az90 | 5022 s | 0.9989 | 0.06 ± 0.02 | 0.05 | 0.35 |
| bp240_61 | 1271 s | 1.0037 | 0.06 ± 0.02 | 0.06 | 0.34 |
| det3 | 1508 s | 1.0018 | 0.31 ± 0.10 | 0.23 | 2.08 |

Result: the four rows agree with ce_mg_triga's within 0.4 % in sum, and
their angles are within 1σ of the noise floor. The library, the response
functions, the χ order and the normalization match. Angles between R11
noise rows and the static row that are well above these values come from
the noise physics.

Run times are wall time on the local machine shared with other jobs
(az90 ran alongside them), not a cost measurement.

The outputs `r11_<det>_1Hz_nofis.npz` are not in git.
