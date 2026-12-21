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

## Addendum 2026-12-18: the installed channels and E-11

R11 was redirected to the installed channels (`r11_plan.md`, amendments
2026-12-18 and 2026-12-18b). The same control, same size and seed, for the
two new pool channels and the in-core counter (E-11: ce_mg_triga's canister
model and stored He-3 response; its static row from
`results/incore/adjoint/E-11/`):

| Detector | Run time | Σ_j G_j, ours / ce_mg_triga | Angle | Floor | Plain |
|---|---|---|---|---|---|
| az130 | 1305 s | 0.9988 | 0.08 ± 0.03 | 0.04 | 0.43 |
| az270 | 1393 s | 0.9990 | 0.09 ± 0.02 | 0.05 | 0.37 |
| E-11 | 1119 s | 0.9986 | 0.03 ± 0.01 | 0.04 | 0.21 |

The sums agree within 0.15 %. E-11's angle is at the floor. az130 and
az270 sit 1.3σ and 2σ above their floors (0.04° and 0.04° above). Two
explanations fit: a small real difference in shape from the two codes'
libraries (ours and ce_mg_triga's 1/v responses differ by about 1 %), or
the scatter of the floor estimate itself. Either way it is under 0.1°, and
it is the level below which an angle between a noise row and the static
row is not read as physics for these two channels.

## Addendum 2026-12-21: η = 10 against η = 3

The criterion was fixed in the 2026-12-20 amendment of `r11_plan.md`,
before the run. az90 at 100 Hz, LS6 3699367 task 4
(`r11_eta_control.py`):

| | η = 3 | η = 10 |
|---|---|---|
| \|G q0\| | 0.03327 ± 0.00061 | 0.03346 ± 0.00044 |
| Time per replica | 7.41 h | 3.02 h |

- Angle between the rows 0.20 ± 0.11°, limit 0.53°: pass.
- Response ratio 1.006 ± 0.023 (0.2σ): pass.

The 300 Hz rows are used in item 4. The control bounds an η effect on the
amplitude at 100 Hz to about 5 % (2σ); at 300 Hz it cannot be tested
against η = 3, which diverges there.
