# Stage 9b gate record: TRIGA dry run

Gate (design doc Stage 9; amendments 2026-11-26c, 2026-11-27, 2026-11-28):
- **Model.** ce_mg_triga's zoned TRIGA, N5 CASMO-70 vector library,
  `noise.keff` 1.00137. Absorber: absorption of the central thimble water
  +10 % (cell 3789).
- **Detectors.** Twelve pool detectors forward (det0–5, arc0–5, 1/v
  response). Adjoints for arc0, arc3 and arc5 with the N1 + N2 transposed
  library, random-ray CADIS windows and cancellation mesh A.
- **Checks per F7 frequency.**
  - Reciprocity: `paired_correlated` on arc0, arc3 and arc5, forward δd
    against the P0 + P1 contraction.
  - Σ|w| bounded, for forward A, forward B and the three adjoints.
  - Meshes A and B: `paired_correlated` on the twelve δd and δF/F₀.
  - That gives 49 checks. `paired_correlated` fails on any bin with |t| ≥ 3
    (1 % of 6 or 26 bins allows none), an integral with |t| ≥ 3, or
    Hotelling p ≤ 0.0027.

## Runs

All on LS6, commit 518841cc7, 20 replicas each, one node per run, wall
time per replica.

| Run | Size | Wall time per replica |
|---|---|---|
| Forward A, B (1 Hz from the pilot, commit 6a358d348 and 2be697f7b) | 25 batches × 10⁴ | 39 min (100 Hz) to 62 min (0.1 Hz) |
| Adjoint arc0, seed 5001 | 400 batches × 10⁴ | 8.8–11.7 h |
| Adjoint arc3, seed 5001 | 400 batches × 10⁴ | 3.4–6.2 h |
| Adjoint arc5, seed 5001 | 400 batches × 10⁴ | 3.7–6.2 h |

The total is about 140 node-hours. Analysis: `run_stage9b.py analyze
--adj-suffix _s5001` → `stage9b_log.md`.

## Result: 46/49

| f (Hz) | reciprocity | meshes A/B | Σ\|w\| (5) | arc0 \|f/c\| − 1, phase | arc3 | arc5 |
|---|---|---|---|---|---|---|
| 0.1 | pass (p 0.22) | pass (p 0.67) | pass | +2.2 %, −0.57° | +4.5 %, +1.2° | −9.6 %, +3.4° |
| 0.3 | pass (p 0.72) | **fail**: det5 Im t 3.23 (p 0.83) | pass | +1.0 %, +0.07° | −1.2 %, −0.15° | −5.1 %, −0.9° |
| 1 | pass (p 0.66) | pass (p 0.85) | pass | +0.9 %, −0.05° | +5.1 %, −0.7° | +1.3 %, −1.1° |
| 3 | **fail**: Im integral t 3.05 (p 0.015) | pass (p 0.97) | pass | +1.6 %, −0.33° | +7.2 %, −0.5° | −6.7 %, +2.1° |
| 10 | pass (p 0.075) | pass (p 0.65) | pass | +0.9 %, −0.61° | +2.3 %, −2.4° | 0.0 %, +0.4° |
| 30 | **fail**: Hotelling p 0.0026 | pass (p 0.90) | pass | +1.1 %, −1.43° | −1.5 %, −1.8° | +5.8 %, +7.7° |
| 100 | pass (p 0.92) | pass (p 0.96) | pass | +0.2 %, +0.68° | +2.6 %, +0.6° | −4.7 %, −0.5° |

The contraction's σ is 0.8–1.1 % at arc0, 2.7–4.8 % at arc3 and
6.8–10 % at arc5. The forward δd's σ is 0.7–1.1 %, 1.1–4.5 % and
1.6–8.2 %. All Σ|w| generation ratios are 0.9927–0.9978.

## The failures

**Meshes, 0.3 Hz: statistical.** One bin, det5 Im, has t = 3.23.
- det5 is the farthest point detector (σ 4–5 %), and its neighbour arc5 Im
  is next at 1.98.
- The integral (−1.12, +0.86) and Hotelling (p 0.83) show nothing.
- With 26 bins and 19 degrees of freedom, the chance that at least one
  reaches 3.23 is about 11 %.
- At the other six frequencies the largest bin is 1.2–2.9, also at far
  detectors.

**Reciprocity, 3 Hz and 30 Hz: a systematic offset in the adjoint.**
- **What drives them.** Both failures come from arc0, the most precise
  detector.
  - At 3 Hz, arc0's Im has paired t 2.92, which carries the integral to
    3.05.
  - At 30 Hz, arc0's Re (+2.74) and arc5's Re (−2.38) together give
    Hotelling p 0.0026.
- **The diagnostic fit.** It was pre-registered in amendment 2026-11-28
  before the runs.
  - It treats the offset as a reactivity gap Δρ of the transposed game,
    forward/contraction = 1 − Δρ G₀(ω), over all 21 frequency–detector
    points.
  - Result: **Δρ = −11.5 ± 3.7 pcm, χ² 13.5 / 20.**
  - Δρ = 0 gives χ² 23.2 / 21, so the mean is 3.1σ from zero.
- **Independent support.** In like-for-like eigenvalue runs, the transposed
  vector library's k is 16 ± 8 pcm below the forward
  (`prep9b/n5_log_kadj.md`, seed 1001). Combined with the fit: −12.3 ± 3.4
  pcm.
- **With the fitted gap,** contraction × (1 − Δρ G₀) passes reciprocity at
  all seven frequencies:
  - 3 Hz: max |t| 2.12, Hotelling p 0.094.
  - 30 Hz: max |t| 2.44, p 0.009.

  This is post hoc: one parameter fitted to the same data.
- **Size.** The offset is 1–2 % on the plateau (arc0 +0.9 to +2.2 % from
  0.1 to 30 Hz) and 0.2 % at 100 Hz, as a gap predicts. A pure statistical
  offset would show no frequency pattern.
- **What it is not** (pilot, `stage9b_log_pilot.md`):
  - cancellation smoothing (mesh B against A);
  - the cell-average product (rings change it by −0.18 %);
  - the perturbation amplitude, the thimble geometry, or the arc source
    geometry (all checked);
  - heavy-tail skew: σ·√batches is constant from 25 to 400 batches, and the
    kurtosis is negative.
- **Mechanism: not found.** The transposition is exact deterministically
  (4e-15 in infinite medium, k∞ to 2.3e-5). The material-level Monte Carlo
  test cannot resolve 20 pcm: the transposed game's per-run σ is 20 times
  the forward's. The bias is therefore in the transposed Monte Carlo game
  on the full core, not in the library data.

## Logged

- **δF/F₀ against G₀ δρ_N5:** within 1.7 % and 1.25° at every frequency
  (0.4–0.9 % on the plateau).
- **Detector δd/d₀ against G₀ δρ_N5** (arc0; det0 is similar):

  | f (Hz) | 0.1 | 0.3 | 1 | 3 | 10 | 30 | 100 |
  |---|---|---|---|---|---|---|---|
  | amplitude | +0.4 % | −0.3 % | −1.8 % | −0.9 % | −1.0 % | −4.8 % | −13.7 % |
  | phase | −0.9° | −0.5° | −0.5° | −1.2° | −4.0° | −9.8° | −26.2° |

  - On the plateau the pool response is point-kinetic within 2 %, inside
    the design's expected 10 %.
  - Above 10 Hz the detectors lag the core: about 0.8–1 ms at every
    frequency (tan φ / ω). This is a spatial effect consistent with neutron
    storage in the reflector and pool.
  - The far detectors' d₀ is too poorly sampled for this ratio (σ up to
    58 %).
- **Static k** per frequency, replica means: 1.00109–1.00193 (± 17–29
  pcm). The mean is 1.00152, consistent with the like-for-like forward
  1.00148 and 11–15 pcm above `noise.keff`.
- **Voxel convergence:** the P1 share is 6e-4, and 2 cm and 4 cm voxels
  change the result by 7e-4 and 4e-3 at every frequency.
- **FOM adjoint/forward:** 0.06–0.10 at arc0, 0.02–0.09 at arc3, 0.01–0.07
  at arc5.
- **Memory high-water mark:** not collected (`sacct` MaxRSS for the gate
  jobs is still to be read).

## Disposition (2026-11-29)

**Stage 9b passes, 46/49 with disposition**, as decided on 2026-11-29.
- **Meshes, 0.3 Hz: statistical.** It is a single far-detector bin, the
  integral and Hotelling tests are clean, and the look-elsewhere chance is
  about 11 %.
- **Reciprocity, 3 Hz and 30 Hz: a known limitation, not a solver defect.**
  - The forward solver passes every check, and its δF/F₀ follows G₀.
  - The failures are the adjoint's 1–2 % offset on the plateau, a
    transposed-game gap of about −12 pcm. The pre-registered fit and an
    independent eigenvalue comparison both measure it.
  - Adjoint noise results on the TRIGA core carry this offset until its
    mechanism is found (STATUS open items).
