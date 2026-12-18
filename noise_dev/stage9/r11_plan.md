# R11 plan: identifiability pilot (2026-12-18, before the runs)

Brief `noise_next_brief.md`, R11; started on the user's go-ahead.

## What is computed

- **Rows.** For det0, az90, bp240_61 and det3 at 1, 30 and 100 Hz, the
  adjoint noise row over ce_mg_triga's 570 fuel segments, with its G
  definition (`step3a_adjoint.py`): G_dj(ω) = S_d / V_j Σ_g χ_g T_dgj, the
  response of detector d per neutron born in segment j at frequency ω.
  Driver `run_r11.py`, analysis `r11_analyze.py`.
- **Game.** Stage 9b's adjoint on ce_mg_triga's layout model (the zoned
  model plus virtual detectors in their host materials, so the N5 library
  applies unchanged): η = 3, CADIS windows from the random-ray map with
  constants in `r11_ww.json`, no cancellation, `noise.keff` 1.001392.
- **Static rows.** ce_mg_triga's G rows (CASMO-70 histogram adjoint,
  fission off), and a control on this library and game: the same run on a
  fission-free copy of the transposed library at 1 Hz. The control already
  reproduces ce_mg_triga's det0 row sum to 0.998 (local check, 4 replicas).

## Metric

The brief asks for the angle in the noise-weighted metric. A detector's
noise variance scales its whole row, so for one row that angle is the angle
in the prior-preconditioned space of ce_mg_triga's identifiability Hessian
H = Gp^½ Gᵀ Gn⁻¹ G Gp^½. Gp is its prior on the segment sources (sd 0.15,
correlation lengths 10 cm and 20 cm, global scale 0.05). The angle is
phase-insensitive (complex inner product). The plain angle over segments is
logged beside it. Errors are bootstrapped over replicas, and the noise floor
comes from split halves.

## Sizing, from R6

Windows, no cancellation, η = 3 (`stage9/cost_model.md`):
- **det0, az90, bp240_61 (55.8–60.8 cm, like arc0):** 100 batches. arc0 took
  2.3 h per replica at 1 Hz and about 2.6 h at 30 Hz, giving 1.4 % on the
  absorber contraction; at 100 Hz about 7 h.
- **det3 (70.8 cm, like arc3):** 200 batches. arc3 took 0.9 h per 100
  batches at 10 Hz, with σ about 4 times arc0's.
- **In all,** about 45 node-hours (12 LS6 tasks, `r11_tasks.txt`). The 4
  fission-free controls cost minutes and run locally.

## Expected outcome

- **At 1 Hz** the row should follow the point-kinetic (fundamental-mode)
  pattern: core-wide and nearly the same for every detector. That is far
  from the static fission-free row, which falls off steeply with distance
  from the detector. So the angle to the static row should be large.
- **Above the break (about 24 Hz)** the point-kinetic part falls as 1/ω and
  the local part stays. The angle to the static row should then shrink,
  and the angle to the 1 Hz row should grow.
- **If 30 and 100 Hz give the same angles as 1 Hz within the noise,** the
  spectra above the break add no spatial information in this metric.

This is a pilot: there is no pass or fail. The report gives the angles,
their errors and floors, and which of the outcomes above occurred.
