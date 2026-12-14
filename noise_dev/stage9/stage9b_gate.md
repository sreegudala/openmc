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

All on LS6, commit 518841cc7. Each run is one job on one node, with 20
replicas running at once. The 1 Hz forwards are the pilot's jobs 3617424
(A, commit 6a358d348) and 3618274 (B, commit 2be697f7b).

| Run | Jobs | Size | Mean replica time | Job wall time | MaxRSS (node) |
|---|---|---|---|---|---|
| Forward A | 3620328, -30, -32, -34, -36, -38; 3617424 | 25 batches × 10⁴ | 39–62 min | 0.77–1.20 h | 13.59–13.68 GB |
| Forward B | 3620329, -31, -33, -35, -37, -39; 3618274 | 25 batches × 10⁴ | 47–65 min | 0.90–1.23 h | 13.83–13.99 GB |
| Adjoint arc0, seed 5001 | 3620340, -43, -47, -50, -53, -56, -59 | 400 batches × 10⁴ | 8.8–11.7 h | 9.5–12.5 h | 13.77–13.92 GB |
| Adjoint arc3, seed 5001 | 3620341, -44, -48, -51, -54, -57, -60 | 400 batches × 10⁴ | 3.4–6.2 h | 4.1–8.0 h | 13.54–13.68 GB |
| Adjoint arc5, seed 5001 | 3620342, -46, -49, -52, -55, -58, -61 | 400 batches × 10⁴ | 3.7–6.2 h | 5.5–10.2 h | 13.54–13.67 GB |

- **Total: 184 node-hours.** That is 14 for the forwards and 170 for the
  adjoints, against the 140 estimated in amendment 2026-11-28.
- **The job time is set by the slowest replica.** For the far adjoints it
  runs up to 1.6× the mean, because a few replicas carry long chains.
- **Analysis:** `run_stage9b.py analyze --adj-suffix _s5001` →
  `stage9b_log.md`.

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
- **Memory high-water mark** (`sacct` MaxRSS of the batch step, which
  covers all 20 replica processes): 13.5–14.0 GB per node in every gate
  job, about 0.7 GB per replica.
  - Forward B runs 0.2–0.4 GB above A at each frequency, from the halved
    cancellation mesh.
  - The adjoint arc0 runs are about 0.2 GB above arc3 and arc5.
  - Memory is not a constraint; it does not vary with frequency.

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

## Follow-up: diagnosing the adjoint gap (planned 2026-11-29)

These checks are not part of the gate. The predictions are written down
before the runs.

**Already excluded, locally.** OpenMC is given an exactly transposed
operator.
- Transposed against the transpose of the forward, as OpenMC samples them
  (`effective_operator`, all 185 materials):
  - Scattering agrees to ≤ 1e-6. The 13 fuels with the histogram balance
    gap (up to 5e-4) are absorbed by N1's absorption′; water and graphite
    agree to 1e-13.
  - Prompt and delayed fission matrices, Σt, 1/v and λ_k agree exactly in
    all 114 fissile materials.
- Angular data: each (g, g′) μ histogram moves with its transfer
  (`transpose_library`), which is the correct adjoint kernel.

**J1: population-control bias of the eigenvalue comparison.**
- **Runs:** transposed vector k at 5·10⁴ particles per generation (1600
  active, seed 1002) and at 8·10⁵ (400 active, seed 1003); the forward at
  5·10⁴ (seed 1002).
- **Why:** eigenvalue mode resamples the bank to N sites per generation.
  The transposed game's per-generation variance is 50× the forward's, so
  its population bias is larger.
- **Prediction:** if the −16 ± 8 pcm at 2·10⁵ is population bias, it
  scales as 1/N, to about −64 pcm at 5·10⁴ and −4 pcm at 8·10⁵. A bias of
  the game itself stays at about −16 pcm at both.

**J2: reciprocity without the static phase or the contraction.**
- **Runs:** at every F7 frequency, a forward run (20 × 150 × 10⁴) with a
  prescribed source in the central cell, s = −EPS·Σa·F̄₀. F̄₀ is the mean
  static flux of forward A per 1 cm voxel and group; the source is uniform
  in r and isotropic.
- **Exact partner:** ⟨s, φ†⟩ from the existing adjoint runs (P0, voxel
  averages).
- **What each comparison tests:**
  - **Prescribed against ⟨s, φ†⟩:** the adjoint game alone. A gap in the
    game predicts the same 1–2 % on the plateau and about 0 at 100 Hz, so
    the fitted Δρ ≈ −12 pcm.
  - **Prescribed against forward A (sampled):** the static phase, sampled
    source and normalisation alone. They should agree within the known
    0.2 % (radial shape and P1). If the gap sits there instead, this
    comparison shows the 1–2 % and the first one shows none.
- **Expected σ:** about 1.1 % per frequency for the first comparison
  (σ(Δρ) about 4 pcm over F7), and about 1 % for the second (0.4 % over
  F7).

### Results (2026-11-30)

**J1: inconclusive, and the eigenvalue gap does not settle the question.**

| particles per generation | active | transposed − forward |
|---|---|---|
| 5·10⁴ (seed 1002, own forward) | 1600 | −19.6 ± 15.3 pcm |
| 2·10⁵ (seed 1001, own forward) | 1600 | −16.1 ± 8.3 pcm |
| 8·10⁵ (seed 1003, against the 2·10⁵ forward) | 400 | −1.3 ± 7.5 pcm |

- The prediction above, that a population bias of −16 pcm at 2·10⁵ would
  be −64 pcm at 5·10⁴, is rejected at 2.9σ.
- A weaker 1/N bias still fits: −6.8 pcm at 2·10⁵, χ² 1.5 / 2. So does a
  constant gap: −9.3 ± 5.2 pcm, χ² 2.3 / 2.
- The eigenvalue comparison cannot separate the two, and its
  least-population-biased point is consistent with zero.

**J2: the gap is in the adjoint game, not in the static phase.**
(`stage9b_log_gap.md`; prescribed forward 20 × 150 × 10⁴, σ 0.2–0.5 % at
arc0.)
- **Prescribed against sampled forward** (arc0, all F7): −0.26 ± 0.36 %,
  χ² 0.4 / 6. The static phase, the sampled noise source, the static flux
  F and the normalisation are consistent.
- **Prescribed against ⟨s, φ†⟩:** Δρ = −9.9 ± 2.4 pcm over 27
  frequency–detector–run points, χ² 26.1 / 26.
  - arc0: −11.4, −5.7, −7.0 (s5001) and −15.9 (s3001), −7.5, −4.0, −21.0
    and +29.1 pcm at 0.1–100 Hz.
  - That is 1–2 % on the plateau and 0.0 % at 100 Hz. The adjoint result is
    low and the forward is right.
- **Excluded locally:** an infinite-medium eigenvalue test of the
  transposed fuel with group-importance windows is no more precise than
  with the flat window (σ about 500 pcm per 100 active generations).

### Round 3: adjoint cancellation smoothing (planned 2026-11-30)

- **Hypothesis.** Mesh-averaged cancellation gives every site in a bin the
  bin's mean weight, which is unbiased only where the game's importance is
  flat within the bin.
  - The forward game's importance, the response at a far pool detector, is
    smooth over a half element, and forward A against B agrees.
  - The adjoint game's importance, the response in the central thimble, is
    steep in the bins next to it.
  - A per-generation weight shift acts as a reactivity deficit, so the
    offset scales with G₀, as measured. The eigenvalue game has no
    cancellation.
  - The second-round pilot hinted at it: the arc0 adjoint with mesh B gave
    +0.4 % (σ 3.4 %), against +6.6 % with mesh A.
- **Runs:** arc0 adjoint, 20 × 400 × 10⁴, seed 5001.
  - Cancellation mesh C, which is A with every second edge dropped (7 × 12
    × 6 cells), at 1 and 3 Hz.
  - Mesh B at 1 and 3 Hz.
  - No cancellation (CADIS windows only) at 1 Hz.
  - Each is compared with the prescribed forward (`analyze-gap`, which fits
    Δρ per mesh).
- **Prediction if smoothing causes the gap:**
  - mesh C: Δρ 2–4× mesh A's, about −20 to −40 pcm (3–6 % at 1 Hz);
  - mesh B: ½–¼ of A's;
  - no cancellation: 0, if that game stays bounded.
- **Prediction otherwise:** about −10 pcm for every mesh.

### Round 3 results (2026-12-01): the gap is adjoint cancellation smoothing

These are LS6 jobs 3626787–3626791, arc0 adjoint, 20 × 400 × 10⁴, seed
5001. Each is compared with the prescribed forward (σ 0.2–0.3 %).

| adjoint cancellation | bins | 1 Hz | 3 Hz | Δρ (all points) |
|---|---|---|---|---|
| none (CADIS windows only) | | +0.56 ± 0.88 % | | −4.2 ± 6.3 pcm |
| B (A halved) | 26 × 48 × 22 | +2.2 ± 0.9 % | +1.0 ± 0.8 % | −11.0 ± 4.2 pcm (3 points) |
| A (gate) | 13 × 24 × 11 | +1.0 ± 1.0 %, +2.3 ± 1.0 % | +1.0 ± 0.8 % | −9.9 ± 2.4 pcm (27 points) |
| C (A doubled) | 7 × 12 × 6 | +4.1 ± 0.9 % | +4.2 ± 0.8 % | −29.7 ± 4.2 pcm |

The percentages are |prescribed / ⟨s, φ†⟩| − 1, so positive means the
adjoint is low.

- **The gap grows with the cancellation bin size**, as predicted for mesh
  C (−20 to −40 pcm).
  - Δρ = c₀ + c₁(h/h_A)² fits with c₁ = −5.9 ± 1.4 pcm and c₀ = −5.5 ± 2.6
    pcm, χ² 1.4 / 2.
  - A linear fit gives c₁ = −12.8 ± 3.2 and c₀ = −0.4 ± 3.7 pcm, χ² 4.0 / 2.
  - Without cancellation the adjoint agrees with the forward (−4.2 ± 6.3
    pcm).
- **Mesh B did not fall to ½–¼ of A** as predicted. It is 1.4σ from the
  quadratic fit's −6.9 pcm.
- **A mesh-independent remainder** of up to about 5 pcm cannot be excluded
  (c₀ is 2.1σ from zero in the quadratic fit).
- **Mechanism.** Mesh-averaged cancellation moves weight within a bin. It
  is unbiased only where the game's importance is flat over the bin.
  - The adjoint game's importance (the response in the central thimble)
    is steep in the bins near the thimble.
  - The per-generation loss acts as a reactivity deficit, so the offset
    scales with G₀.
  - The forward game's importance (a far pool detector) is smooth, so the
    forward is unaffected: A against B passes, and the sampled forward
    equals the prescribed one.
  - This is the bias scale Stage 5b measured for mesh averaging in 1-D,
    seen here in a game whose importance is peaked.
- **Cost.** Without cancellation the adjoint costs the same at 1 Hz (T
  674 344 s, σ 0.8 %, against 638 568 s and σ 0.9 % with A), with the same
  chain lengths. Only 1 Hz has been tested this way.
- **The eigenvalue gap is a separate question.** The eigenvalue game has
  no cancellation, and the population scan (J1) is inconclusive.

**Disposition updated** (corrected 2026-12-02, see round 4). The 9b
reciprocity failures at 3 and 30 Hz come partly from the gate's adjoint
cancellation mesh A. The rest is a mesh-independent adjoint gap that
round 4 found.
- With mesh A, TRIGA adjoint noise results are about 1–1.5 % low on the
  plateau.
- Adjoint runs on this core should use no cancellation, with the
  random-ray CADIS windows, or a mesh refined near the adjoint detector.

### Round 4 (2026-12-02): uncancelled adjoints across F7, a correction

These are LS6 jobs 3629766–3629771, arc0 adjoint without cancellation, 20
× 400 × 10⁴, seed 5001. The 100 Hz job (η = 3) hit the 24 h limit.

| f (Hz) | none: \|presc/adj\| − 1 | Δρ none | Δρ A (same seed) | time per replica, none / A |
|---|---|---|---|---|
| 0.1 | +1.06 ± 0.75 % | −6.3 ± 4.3 pcm | −11.4 ± 5.8 pcm | 14.0 / 11.7 h |
| 0.3 | +0.91 ± 0.94 % | −6.0 ± 6.2 pcm | −5.7 ± 6.1 pcm | 10.6 / 9.8 h |
| 1 | +0.56 ± 0.88 % | −4.2 ± 6.3 pcm | −7.0 ± 6.7 pcm | 9.4 / 8.9 h |
| 3 | +1.69 ± 0.88 % | −11.9 ± 6.4 pcm | −7.5 ± 5.9 pcm | 9.2 / 8.8 h |
| 10 | +0.12 ± 0.86 % | −3.5 ± 6.7 pcm | −4.0 ± 6.4 pcm | 10.4 / 9.2 h |
| 30 | +1.68 ± 1.46 % | −13.7 ± 16.7 pcm | −21.0 ± 12.3 pcm | 18.0 / 10.4 h |
| 100 | did not finish in 24 h | | +29 ± 29 pcm | > 24 / 9.6 h |

- **Without cancellation the gap does not vanish:** Δρ = −6.6 ± 2.5 pcm
  (χ² 1.3 / 5). With the same seed, mesh A gives −7.9 ± 2.7 pcm at the
  same six frequencies. The round 3 single-frequency point (−4.2 ± 6.3) was
  too imprecise to show this.
- **Two components.** With all four meshes, Δρ = c₀ + c₁(h/h_A)² gives:
  - c₀ = −6.2 ± 1.9 pcm (3.3σ), a mesh-independent adjoint gap;
  - c₁ = −5.6 ± 1.2 pcm, cancellation smoothing (about −6 pcm at mesh A
    and −22 pcm at mesh C);
  - χ² 1.4 / 2.
- **Round 3's conclusion, that the gap is cancellation smoothing, holds
  only for the mesh-dependent part.**
- **The mesh-independent part matches the eigenvalue gap**, which has no
  cancellation either (−9.3 ± 5.2 pcm pooled over N). Combined, −7.1 ±
  2.3 pcm: about 1 % of the adjoint response on the plateau.
  - Every biased run uses weight windows: CADIS in the noise adjoints,
    flat in the eigenvalue runs.
  - No forward run with a measured reference uses windows.
  - Windows are therefore the leading untested common factor.
- **The cost of no cancellation grows with frequency:** the same as mesh A
  up to 10 Hz, 1.7× at 30 Hz (513 against 380 generations per batch), and
  more than 24 h per replica at 100 Hz with η = 3.
  - At 30–100 Hz, mesh A's smoothing costs little, because G₀ is small:
    about 0.5 % at 30 Hz and 0.1 % at 100 Hz.
  - Rerunning 100 Hz uncancelled would add nothing to the gap question,
    whose 100 Hz sensitivity is ±30 pcm.

### Round 5: weight windows (planned 2026-12-02)

- **Question.** Every run with a gap uses weight windows: CADIS in the
  noise adjoints, flat in the transposed eigenvalue runs. No reference
  forward run uses them. Do noise-mode windows bias the game?
- **Runs.** At 1, 3 and 10 Hz, the prescribed-source forward is rerun with
  forward-game CADIS windows (`prescribed --ww gmap`, 20 × 300 × 10⁴).
  - lower = C/|φ†|(r, G), from the uncancelled arc0 adjoint's G(ω) map at
    the same frequency, on the window mesh × CASMO-8, ratio 5.
  - C puts a source particle at its window centre. Lower bounds are capped
    at 100, so unscored far cells cannot return extreme weights.
  - The runs are compared with the unwindowed prescribed runs at arc0. In
    a local smoke test the windows gave 4.6× the FOM at arc0, so σ is
    expected near 0.2 % (0.36 % on the ratio).
- **Prediction.** If windows bias the game, the windowed forward is low at
  arc0, by an amount of the order of the adjoint's residual, about 1 % on
  the plateau. If they do not, windowed/unwindowed − 1 is 0 within about
  0.4 % per frequency, about 0.2 % over the three.

### Round 5 results (2026-12-03): noise-mode windows bias the game

These are LS6 jobs 3633588–3633591: prescribed forward with forward-game
CADIS windows and cancellation mesh A, 20 × 300 × 10⁴.

| f (Hz) | arc0 windowed / unwindowed − 1 | phase | all 12 detectors | Σ\\|w\\| generation ratio, windowed / unwindowed |
|---|---|---|---|---|
| 1 | +47.9 ± 0.5 % | −2.0° | +39 to +66 % | 0.9944 / 0.9931 |
| 3 | +46.7 ± 0.4 % | −2.7° | +35 to +49 % | 0.9943 / 0.9930 |
| 10 | +43.2 ± 0.5 % | −6.7° | +22 to +51 % | 0.9943 / 0.9932 |

- **The windowed forward is far too high everywhere.** The phase lag grows
  with frequency like G₀'s, so the bias acts like a reactivity of about
  +200 pcm, a game-level effect rather than a normalisation error.
- **The prediction was 0 or −1 %.** The result is a gross positive bias.
  Noise-mode windows had never run with the fission-generation loop in a
  heterogeneous problem: N3c-a was fission-free, and N3c-b used an
  infinite medium with flat importance.
- **Normalisation is excluded.** Fixed-source tallies are normalised by
  n_particles × total source strength, not by `total_weight`. Splitting a
  source particle at birth (21 % of them here) conserves weight.
- **Particle-level window operations preserve expectation:** split
  divides both parts, roulette is norm-based, and a killed particle has its
  weight zeroed (`weight_windows.cpp`, `physics_common.cpp`).
- **Hypothesis: windows combined with cancellation.**
  - CADIS makes a site's weight roughly ∝ 1/importance. Cancellation gives
    every site in a bin the bin's mean weight. Where importance varies
    within a bin, Σ wᵢIᵢ becomes w̄ Σ Iᵢ ≥ Σ wᵢIᵢ (AM–HM), a positive
    bias in every generation.
  - The 5 cm window cells cut through the 3.8 × 2.2 cm cancellation bins,
    and the forward importance to arc0 is steep across the core.
  - The bias needs several sites per bin, so it should grow with the
    particles per batch.
- **Local check, 1 Hz, 10 replicas × 2000 particles, inconclusive:**
  windowed without cancellation +18 ± 8 %, mesh A +8 ± 10 %. Both are
  well below the +48 % at 10⁴ particles. Mesh A is 3.8σ lower, which hints
  at an occupancy dependence.
- **Consequence for the 9b adjoints.** They used windows and mesh A; the
  uncancelled ones used windows alone. Their residual of about −7 pcm may
  come from windows interacting with the generation game, not from the
  transposition.

### Round 6: separating windows from cancellation (planned 2026-12-03)

Windowed prescribed forward at 1 Hz, against the unwindowed one (σ 0.3 %):
- (a) no cancellation, 20 × 300 × 10⁴;
- (b) mesh A at 2000 particles per batch, 20 × 1500 × 2000 (the same
  histories, a fifth of the sites per bin);
- (c) mesh B, 20 × 300 × 10⁴.

**If the bias is windows × cancellation:** (a) is 0, and (b) and (c) are
below +48 %. **If windows alone:** all three are about +48 %.

### Review of 2026-12-04 and round 7 (planned)

**Item 2: OpenMC's multiplicity double count is the leading candidate for
the mesh-independent gap.** Confirmed in the source.
- **What OpenMC does.** `XsData` passes the stored ν-scatter matrix to
  `ScattDataHistogram::init`, which normalises each row into `energy`.
  `ScattData::sample_energy` draws the outgoing group from that ν-scatter
  row, and `sample` then multiplies the weight by `mult`. Where M varies
  along a row, it is counted twice.
- **Why the earlier checks missed it.** `effective_operator` modelled the
  intended sampling (outgoing group from ν-scatter/M). Every "exact
  transposition" check compared against that, not against OpenMC.
  - It now takes `sampling="openmc"`.
  - New `constant_multiplicity_library` sets each row to the constant c_g
    = Σν-scatter / Σ(ν-scatter/M). OpenMC then samples exactly the
    intended operator, the balance is unchanged, and N1's transposed
    library is identical (unit test).
- **Where it matters.**
  - The forward N5 library has row-varying M in 142 rows (fast rows with
    (n,2n)). Its game over-multiplies there.
  - N1's transposed library has constant rows and is exact.
  - Per fuel, k∞ with OpenMC's sampling exceeds the intended k∞ by +0.25
    to +10.5 pcm (median +1.7). The sign is right for a transposed game
    that looks "less critical" (gap −7.1 ± 2.3 pcm).
- **Round 7 (J7):** the forward vector k with the constant-multiplicity
  library, like for like with the plain forward run (seed 1001, flat
  window, 2·10⁵ × (100 + 1600), σ about 1 pcm).
  - **Prediction:** it falls below 1.00148 by a few pcm, toward the
    pooled transposed k.
  - **If it falls by about 7 pcm:** the mesh-independent gap is OpenMC's
    double count in the forward game, and the transposed game is right.

**Item 1: a cancellation that keeps windowed weights unbiased** (to try
if round 6 confirms windows × cancellation).
- **The estimator.** Within a bin, average wᵢ/cᵢ, with cᵢ the window centre
  at site i, and give each site m·cᵢ.
- **Why it helps.** With CADIS (cᵢ ∝ 1/Iᵢ), this preserves Σ wᵢIᵢ
  exactly, where plain averaging inflates it. Without windows (cᵢ
  constant) it reduces to plain cancellation.
- **What it may also explain.** The adjoint's −5.6 (h/h_A)² pcm
  "smoothing" may be a milder form of the same effect, since those runs
  used windows.

**Item 3: pin `noise.keff` from a dedicated run.**
- Today's `noise.keff` (1.00137) is 11–15 pcm below this library's
  measured forward k (1.00148–1.00152), which accounts for N5's G₀ tilt.
- J7 gives the k of the corrected forward library to about 1 pcm (9a
  required σ ≤ 3 pcm).
- Once the forward library is corrected, both games share one k.
- Changing `noise.keff` for 9b needs an amendment.
- The reviewer reports, from ce_mg_triga, that the vector and matrix
  files are about 4 pcm apart at that precision. That is consistent with
  N5's transposed vector − matrix −48 ± 23 pcm being statistics.

### J7 and round 6 results (2026-12-05)

**J7: OpenMC's multiplicity double count is the mesh-independent gap.**
- Forward vector k with the constant-multiplicity library: 1.001392 ±
  0.000010 (seed 1001, job 3642561), against the plain forward 1.001484 ±
  0.000010 on the same seeds.
- Paired difference −9.2 ± 1.0 pcm. Transposed (pooled) minus the corrected
  forward: +1.3 ± 5.6 pcm, so the eigenvalue gap closes.
- The noise game's mesh-independent gap was −6.6 ± 2.5 pcm (fit −6.2 ±
  1.9). The double count predicts −9.2 ± 1.0, consistent.
- **So the adjoint (transposed) game was right.** The forward game
  over-multiplies by about 9 pcm through OpenMC's sampling of the 142
  row-varying-M rows. Forward noise results with the plain library are
  about 1.3 % high on the plateau.
- **`noise.keff` for this library, pinned:** 1.001392 ± 0.000010 (σ ≤ 3
  pcm, as 9a). It is 2 pcm from ce_mg_triga's 1.00137. With the corrected
  library both games share it.

**Round 6: windows × cancellation is confirmed** (jobs 3642359–3642361,
windowed prescribed forward, 1 Hz, arc0).

| cancellation | particles per batch | windowed / unwindowed − 1 |
|---|---|---|
| none | 10⁴ | −0.4 ± 0.5 % |
| B | 10⁴ | +2.4 ± 0.5 % |
| A | 2000 | +14.9 ± 0.5 % |
| A | 10⁴ | +47.9 ± 0.5 % |

- Windows alone are unbiased. Plain averaging of windowed weights is
  biased, and the bias grows with bin size and occupancy.
- The 9b adjoints (windows plus mesh A or B) carry this effect. It is the
  likely origin of their mesh-dependent −5.6 (h/h_A)² pcm, with the sign
  set by how far their rr-based windows are from the adjoint game's own
  importance.

**Review item 1, the window-relative estimator: not safe as a default.**
- It is implemented as the opt-in noise setting `cancellation_windowed`:
  average w/c in each bin, give each site c·mean. A position-based window
  lookup supports it (`WeightWindows::get_weight_window(r, E, type)`).
- It preserves Σ wᵢIᵢ only if c ∝ 1/I for the game's own importance.
  Otherwise it creates weight.
- In a reflective box (flat importance) with two-valued windows it grew
  Σ|w| ×10⁴ and diverged, while plain averaging converged (unit test
  `test_noise_cancellation_windowed_needs_cadis`).
- **The structural fix** is a cancellation mesh nested in the window mesh,
  so that a bin never mixes windows. Run option: `--fwd-cancel W` /
  `--adj-cancel W`, the 5 cm window mesh, 2.9·10⁶ bins with the 70 groups;
  about 2.3× the cost of mesh A per generation.

### Round 8 (planned): nested cancellation, 1 Hz, prescribed forward

1. Windowed, cancellation W, 20 × 300 × 10⁴. **Prediction:** unbiased
   within its own unwindowed smoothing (run 2).
2. Unwindowed, cancellation W, 20 × 150 × 10⁴: W's plain smoothing against
   mesh A.
3. Windowed, mesh A, `--cancel-windowed`, 20 × 300 × 10⁴. The forward
   windows are CADIS for arc0, so this tests the estimator where its
   condition roughly holds. It may diverge.

**Then:** rerun 9b reciprocity with the corrected forward library,
`noise.keff` 1.001392, and adjoints with windows plus mesh W or no
cancellation. This needs an amendment.

### Round 8 results (2026-12-07): nesting does not remove the bias

These are LS6 jobs 3646927–3646928, prescribed forward at 1 Hz, arc0.

| run | against | ratio − 1 |
|---|---|---|
| windows, cancellation W (nested in the windows) | no windows, W | **+37.8 ± 0.6 %** |
| no windows, W | no windows, A | +0.6 ± 0.4 % |
| windows, no cancellation | no windows, A | −0.4 ± 0.5 % |

The same holds at arc1–arc3 and det0, within 1 %.

- **The prediction failed.** Bins nested in window cells (every site in a
  bin shares one window) still give +38 %. So round 6's mechanism, plain
  averaging mixing different windows, is wrong or incomplete.
- **Established:**
  - windows alone are unbiased;
  - cancellation alone is unbiased on A, B and W;
  - windows together with cancellation over-multiply, on every mesh tried.
- **Excluded:**
  - split copies reaching the fission bank: `Particle::split` pushes to
    the particle's local secondary bank, transported in the same history;
  - the post-cancellation bank roulette: in a flat-importance box, every
    variant gives the exact total flux (10.0) within 0.5 %, roulette on
    or off.
- **A one-group slab does not reproduce it.** The slab is fissile, with
  νΣf/Σt = 0.49, exponential windows toward a detector, and cancellation on
  the 2 cm window cells. At 24 replicas × 20 × 8000 the windowed run with
  cancellation gives 0.3549 ± 0.0095. The windowed run without cancellation
  gives 0.3587 ± 0.0071, and cancellation without windows 0.3586 ± 0.0069.
  So the difference is −1.1 ± 3.3 %, and an earlier +16 ± 11 % was noise.
  - A within-cell mechanism is therefore unconfirmed. In it, surface-
    crossing window checks would correlate weight with position inside a
    window cell, and averaging would then move weight toward the
    important face.
  - The TRIGA bias needs something the slab lacks: energy groups (70
    cancellation groups, 8 window groups, fission into fast groups from
    thermal parents), delayed neutrons, or 3-D heterogeneity.
- **FOM at arc0, 1 Hz:**

  | run | FOM |
  |---|---|
  | no windows, A | 0.34 |
  | windows, no cancellation | 0.25 |
  | no windows, W | 0.25 |
  | windows, A (biased) | 0.16 |
  | windows, W (biased) | 0.09 |

  Windows bring no gain for this forward detector; the prescribed source
  is already close to it.
- **Operational rule until the mechanism is found:** do not combine noise
  weight windows with cancellation. The 9b adjoints need windows (heavy
  tails without them). Without cancellation they cost the same as mesh A
  up to 10 Hz and are free of this bias (round 4: −6.6 ± 2.5 pcm, which J7
  attributes to the forward double count).
- The opt-in window-relative estimator run (job 3646929) has not reported.

## Gate rerun (amendment 2026-12-07, planned)

Both biases found in the follow-ups are removed:
- the forward uses the constant-multiplicity library;
- the adjoints use the random-ray CADIS windows without cancellation;
- `noise.keff` is 1.001392 in both games.

The 49 checks are unchanged. Sizes, with fresh seeds:
- forward A and B: 20 × 25 × 10⁴, `--tag _g2`;
- adjoints: 20 × 400 × 10⁴, seed 7001, `--tag _g2`.

All 35 runs go in one throttled job array with at most two nodes at once
(`tacc/noise_array.slurm`, `stage9/g2_tasks.txt`, 96 h per task). They run
longest first, the 100 Hz adjoints first. At about 220 node-hours, the
wall time is about 4–5 days.

**Predictions:**
- reciprocity passes at every frequency;
- the logged Δρ fit is 0 within about 3 pcm (round 4's uncancelled
  −6.6 ± 2.5 minus J7's −9.2 ± 1.0);
- δF/F₀ against G₀ δρ_N5 keeps its 1–2 % agreement, now with a matched
  `noise.keff`.

### Two-group slab (2026-12-07): no bias

This is a local reproducer attempt.
- **Setup.** Two groups, with fission born fast mostly from thermal parents
  and k∞ 0.98, in a 40 cm slab with vacuum ends. The source is fast at
  x = −10 and the detector is thermal at x = 14–20 cm.
- **Windows** sit on 2 cm cells × 2 groups: lower ∝ exp(−(x+10)/8)/3, with
  the thermal bound half the fast. They split about 30× toward the
  detector. Cancellation runs on the same cells × groups (nested).
- **Runs:** 16 replicas × 20 × 8000, 1 Hz.

| run | thermal detector flux | against cancellation without windows |
|---|---|---|
| windows + cancellation | 3.4608 ± 0.0110 | −0.3 ± 0.6 % |
| windows, no cancellation | 3.4234 ± 0.0121 | −1.4 ± 0.6 % |
| cancellation, no windows | 3.4708 ± 0.0160 | reference |

- **No bias of the TRIGA kind** (+38–48 %). Neither this nor the one-group
  slab reproduces it. Energy dependence and fission across groups are
  therefore not enough.
- **TRIGA-specific features not yet in a reproducer:**
  - delayed neutrons. At 1 Hz the slow families' sites carry λ/(λ+iω),
    tiny and rotated by up to −90°.
  - 70 groups against 8 window groups;
  - the (n,2n) multiplicity;
  - 3-D heterogeneity;
  - lower bounds capped at 100;
  - windows built from the modulus of a complex G(ω) map.
- **Next in the reproducer: delayed neutrons**, because they set the 1 Hz
  plateau.

### Delayed two-group slab (2026-12-07): no bias

- **Setup.** This is the two-group slab above, with two changes:
  - it has the six TRIGA delayed families (TRIGA β, Keepin λ, born fast);
  - `noise.keff` is the slab's own k, 0.92725 ± 0.00023.

  The 1 Hz game therefore sits on the near-critical plateau. Chains run
  about 800 fission generations per batch, against TRIGA's ~700. Windows
  and cancellation are as above (2 cm cells × 2 groups, nested).
- **Runs:** 16 replicas × 10 × 8000, 1 Hz.

| run | thermal detector flux | against cancellation without windows |
|---|---|---|
| windows + cancellation | 73.02 − 7.47i ± 1.10 | +0.4 ± 2.1 % |
| windows, no cancellation | 72.98 − 7.36i ± 1.07 | +0.4 ± 2.1 % |
| cancellation, no windows | 72.71 − 7.47i ± 1.09 | reference |

- **No bias.** The TRIGA bias (+38–48 %) is excluded here at more than
  15σ. Delayed neutrons and near-critical amplification, together with two
  groups, do not reproduce it.
- **Not yet in a reproducer:**
  - many groups (70 cancellation groups against 8 window groups);
  - the (n,2n) multiplicity;
  - 3-D heterogeneity;
  - lower bounds capped at 100;
  - windows built from |G(ω)|.
- **Next:** a homogenized slab with the real 70-group N5 material, with
  windows and cancellation set up as in TRIGA. This brings in the group
  structure and the multiplicity together. If it reproduces the bias,
  bisect within it. If not, the cause is 3-D or in the window map.

### Round 9 (2026-12-07): a 70-group slab reproduces the bias

`stage9/slab70_repro.py`, local.
- **Setup.**
  - Real N5 materials: fuel `fuel_10146_2337` and water `Water_2295`. That
    brings in 70 groups, histogram angular scatter, the kinetic data, and
    row-varying multiplicity (fuel up to 1.18).
  - Geometry: 1-D layers of 3.6 cm fuel and 0.8 cm water around a 1 cm
    central water gap, out to |x| = 24, then water to ±60 (vacuum). y and
    z are reflective.
  - Slab k 1.40640 ± 0.00047, so `noise.keff` 1.4064 puts the game on the
    plateau (about 650 generations/batch).
  - Prescribed thermal source in the gap, phase π, 1 Hz. The detector is
    water at x = 30–35.
- **Windows:** 5 cm cells × CASMO-8, the same lower bound in every group,
  imp = exp(−|x − 32.5|/15). Lower = imp(0)/(3 imp), from 1/3 at the
  source to 0.04 at the detector, never reaching the cap.
- **Cancellation:** the same 5 cm cells (nested), 70 groups.
- **Runs:** 16 replicas × 10 × 2000. The first window gradient, L = 6 cm
  (about 200× splitting), cost 10× more and was abandoned.

| run | detector, against analog | fission, against analog |
|---|---|---|
| windows + cancellation | **+25.5 ± 4.1 %** | **+26.1 ± 4.2 %** |
| windows, no cancellation | +0.7 ± 3.6 % | +0.9 ± 3.6 % |
| cancellation, no windows | +5.4 ± 3.9 % | +5.6 ± 3.9 % |
| analog (neither) | reference | reference |

- **Reproduced, at about 6σ**, with the TRIGA pattern:
  - windows alone are unbiased, cancellation alone is unbiased;
  - together they over-multiply, by the same factor in the detector and
    in fission.
- **Excluded by this slab:**
  - 8 window groups against 70 (the windows here do not depend on energy);
  - the cap at 100 (not reached);
  - 3-D geometry;
  - windows from |G(ω)|.
- **Left to bisect:**
  - row-varying multiplicity;
  - histogram angular scatter;
  - 70 cancellation groups;
  - the fuel/water heterogeneity;
  - the real delayed data;
  - the fuel's spectrum.

  The delayed two-group slab had none of these and was clean.
- **First step:** the constant-multiplicity copy of the library. It has
  the same slab k (1.40647 ± 0.00050) and gets its own analog reference.

### Round 9 bisection (2026-12-07): the bias is set by the cancellation bin size

Each variant is windows + cancellation against an analog run with the same
library and `noise.keff`; 16 replicas × 10 × 2000, 1 Hz. The window cells
are 5 cm.

| variant | gens/batch | bias | ε per generation |
|---|---|---|---|
| plain library, 5 cm bins | 650 | +25.5 ± 4.1 % | 3.1e-4 |
| constant multiplicity, 5 cm | 650 | +17.7 ± 4.6 % | 2.3e-4 |
| isotropic scatter, 5 cm | 650 | +15.5 ± 3.6 % | 2.1e-4 |
| no delayed, 5 cm (`noise.keff` 1.4101) | 1524 | +112 ± 13 % | 3.5e-4 |
| plain library, **1 cm bins** | 570 | **+1.7 ± 3.3 %** | ~0 |
| plain library, **10 cm bins** | — | **diverged** (Σ\|w\| ×100 at generation 2204) | — |

ε comes from the analog gens/batch N: a game with 1 − r = 1/N whose
response is multiplied by R has ε = (1 − 1/R)/N.

- **Multiplicity, angular scatter and delayed neutrons are ruled out.**
  Each still shows the bias. The per-generation error is about 2–3.5e-4
  in all of them. The totals differ only through the amplification: the
  no-delayed game runs 2.3× more generations and shows 2× the bias.
- **The bin size controls it.**
  - With 5 cm windows, 1 cm cancellation bins remove the bias.
  - 10 cm bins make it large enough that the game runs away.
  - TRIGA showed the same thing: mesh B, with A's intervals halved, gave
    +2.4 %, against mesh A's +48 %.
- **Mechanism (consistent with every run so far):** within a cancellation
  bin, weight is correlated with importance.
  - A window check sets a particle's weight from the window cell it
    crossed from. Particles entering from the source side carry the
    upstream, higher weights and collide near that face, which has the
    lower importance.
  - Plain averaging keeps Σw in the bin. It does not keep Σw·I, and it
    moves weight toward the important face.
  - The error is second order in the bin size: the weight gradient times
    the importance gradient across the bin. It is about 3e-4 per
    generation at 5 cm, and near-critical chains amplify it about 650×.
  - Without windows, weight does not depend on the path taken (no
    correlation). Without cancellation, nothing is averaged. Either alone
    is unbiased, as observed.
  - The delayed two-group slab gives ε < 5e-5 (2σ: 4 % over 800
    generations). It had 2 cm bins and a 1.28× window step per cell. Why
    its ε is so much smaller is not established; bin size against mean
    free path is the likely factor.
- **Why the window-relative estimator cannot fix it.** It divides by the
  window centre, which is constant within a window cell. With nested bins
  it reduces to plain averaging, and the correlation lies inside the cell.
- **Rule (replaces the round 8 rule):** with noise weight windows, the
  cancellation bins must be much smaller than the distance over which the
  windows change the weight. Here 1 cm against 5 cm windows with L = 15 cm
  is clean. Without that, do not combine the two. The 9b gate rerun does
  not combine them and is unaffected.

### Round 9 scaling (2026-12-08): 2.5 cm bins

The setup is the same as the bisection: the plain library, 5 cm windows,
and bins nested two per window cell.

| bins | bias | ε per generation | quadratic, from 5 cm | linear, from 5 cm |
|---|---|---|---|---|
| 1 cm | +1.7 ± 3.3 % | (2.6 ± 5) e-5 | 1.2e-5 | 6.2e-5 |
| 2.5 cm | +6.2 ± 3.8 % | (9.0 ± 5.5) e-5 | 7.8e-5 | 1.55e-4 |
| 5 cm | +25.5 ± 4.1 % | (3.1 ± 0.5) e-4 | reference | reference |

- The data fit ε ∝ h² (χ² ≈ 0.1) slightly better than ε ∝ h (χ² ≈ 1.8).
  This is weak evidence (about 1.2σ at 2.5 cm). Both agree that halving
  the bins cuts the bias at least 2×.
- **Working rule:** keep the amplified bias below the gate's resolution.
  - The bias is ε × N, with N the gens/batch of the game. With ε ≈ 1.2e-5
    h² (h in cm, this slab's windows: weight ×1.4 per 5 cm cell), ε × N
    < 1 % needs h < 1.1 cm at N = 650.
  - The constant depends on the window gradient and the mean free path.
    It must be checked in each new configuration by a windows-alone run
    against windows + cancellation.

## Gate rerun result (2026-12-10): 46/49, adjoint gap closed

LS6 array 3648954 ran 35 tasks, two nodes at a time, and all exited 0.
- Analysis: `run_stage9b.py analyze --fwd-suffix _g2 --adj-suffix
  _cnone_s7001_g2 --keff 1.001392` → `stage9b_log_g2.md`.
- Forward: constant-multiplicity library. Adjoints: CADIS windows, no
  cancellation. `noise.keff` 1.001392 in both.

| f (Hz) | reciprocity | meshes A/B | Σ\|w\| (5) | arc0 \|f/c\| − 1, phase | arc3 | arc5 |
|---|---|---|---|---|---|---|
| 0.1 | pass (p 0.39) | pass (p 0.998) | pass | −1.1 %, −0.37° | −3.1 %, +0.35° | +2.0 %, −1.12° |
| 0.3 | pass (p 0.53) | pass (p 0.85) | pass | −0.3 %, −0.01° | +0.3 %, −0.10° | −3.5 %, −3.26° |
| 1 | pass (p 0.30) | **fail**: arc5 Re t −3.44 (p 0.71) | pass | −0.3 %, +0.13° | −2.5 %, −0.66° | −11.7 %, +0.81° |
| 3 | pass (p 0.37) | pass (p 0.95) | pass | +1.0 %, +0.01° | −0.8 %, −0.14° | −12.5 %, +1.50° |
| 10 | pass (p 0.62) | **fail**: arc2 Re t +3.71 (p 0.95) | pass | +0.1 %, +0.01° | −1.4 %, +2.05° | −1.1 %, +2.95° |
| 30 | **fail**: Re integral t +3.18 (p 0.032) | pass (p 0.99) | pass | −3.1 %, −1.09° | −4.5 %, −0.61° | +3.3 %, −0.78° |
| 100 | pass (p 0.70) | pass (p 0.998) | pass | −0.8 %, −0.26° | −3.5 %, +0.22° | +22.3 %, +4.73° |

**Both predictions hold:**
- **The adjoint gap is closed.** The pre-registered Δρ fit gives **+3.8 ±
  3.6 pcm**, χ² 13.2 / 20 (prediction: 0 within about 3 pcm). The first
  gate gave −11.5 ± 3.7.
- **`noise.keff` now matches.** Static k per frequency is 1.00131–1.00166.
  The mean, 1.00141, is +2 pcm from `noise.keff`; the first gate was 11–15
  pcm above.
- **δF/F₀ against G₀ δρ_N5:** within 2.7 % and 0.72° at every frequency
  (0.1 % on the plateau, 0.3–1 Hz).

**The failures:**
- **Meshes, 1 Hz and 10 Hz: consistent with chance.**
  - 1 Hz: the largest bin is arc5 Re (−3.44), the farthest arc. The
    neighbouring det5 Re goes the other way (+2.94).
  - 10 Hz: arc2 Re (+3.71), with arc3 Re next (+2.92).
  - In both, the integral and Hotelling tests are clean (p 0.71, 0.95).
    No bin repeats across frequencies or against the first gate.
- **Reciprocity, 30 Hz: arc0 Re +2.99 and the Re integral +3.18; Hotelling
  p 0.032.**
  - The first gate failed at 30 Hz in the same component: arc0 Re +2.74,
    Hotelling p 0.0026, and still p 0.009 with its fitted gap removed.
  - In both gates the forward lags the contraction at arc0 by about 1.1–
    1.4°, which moves the Re part. Pooled, that is −1.26 ± 0.53°, 2.4σ.
  - A constant time lag would scale with f, but 10 Hz and 100 Hz show
    none. Something specific to 30 Hz is therefore possible, though
    unproven.
  - One candidate: 30 Hz is the highest frequency at η = 1. The uncancelled
    adjoints there run at about half the collision scheme's cut-off
    (58 Hz at η = 1). The arc3 adjoint's Σ\|w\| peak/first is 16, against
    4–7 below 30 Hz. A heavy tail would make the replica σ unreliable.
- **False-alarm rate of the gate as written.** The "1 % of bins" allowance
  floors to zero below 100 bins.
  - Under the null, by Monte Carlo with 20 replicas and the same test, a
    mesh check (26 t values) fails 17.7 % of the time and a reciprocity
    check (6 t values) 5.4 %.
  - Over the 14 statistical checks, ≥ 3 failures has probability 0.21.
    The expected number is 1.6.
  - This applies to the first gate as well. Changing it would need a dated
    amendment.

## Disposition of the rerun (2026-12-10)

**Stage 9b passes, 46/49 with disposition** (decided 2026-12-10). This
replaces the 2026-11-29 disposition's "known limitation": the adjoint gap
is closed.
- **Meshes, 1 Hz and 10 Hz: statistical.** Each is a single bin. The
  integral and Hotelling tests are clean, and nothing repeats. A mesh check
  fails 17.7 % of the time under the null.
- **Reciprocity, 30 Hz: open, under a targeted check.** It recurs in the
  same component in both gates. The check is not a gate change, and its
  predictions are written down before the runs.
  - **Runs** (`stage9/h30_tasks.txt`, fresh seeds 9001): forward A at
    30 Hz, and adjoints arc0, arc3 and arc5 at η = 1 and at η = 3 (`--eta`,
    tags `_h30e1`, `_h30e3`). Sizes as in the gate.
  - **Analysis:** `analyze --fwd-suffix _h30 --adj-suffix
    _cnone_s9001_h30e1`, and again with `_h30e3`. Only the 30 Hz
    reciprocity line is read; the other frequencies are absent.
  - **Reading:**
    - *Both η pass, with the arc0 phase difference within 1σ of 0:* the
      two failures were chance (pooled 2.4σ). Close.
    - *η = 1 fails, η = 3 passes:* the uncancelled η = 1 game is too
      heavy-tailed at half its cut-off frequency for the replica σ.
      Run adjoints at η ≥ 3 from 30 Hz up.
    - *Both fail, same sign:* a 30 Hz-specific difference between the
      forward and adjoint games. Investigate before any adjoint noise
      production at 30 Hz.

## 30 Hz check result (2026-12-13): passes at both η; a small phase lag is not excluded

LS6 arrays 3661879 (tasks 1-3) and 3674746 (tasks 4-7, resubmitted after a
reservation); all seven exited 0. Logs: `stage9b_log_h30e1.md`,
`stage9b_log_h30e3.md`. The "FAIL meshes" line in both only means that no
mesh B forward was run.

| adjoint | reciprocity | max \|t\| | integral t | Hotelling p |
|---|---|---|---|---|
| gate rerun, η = 1 | fail | 2.99 | +3.18 −2.14 | 0.032 |
| fresh, η = 1 | **pass** | 2.04 | +0.05 +2.21 | 0.048 |
| fresh, η = 3 | **pass** | 2.09 | +1.93 −0.69 | 0.295 |

arc0, forward against contraction (errors of the two means combined; both
fresh rows share one forward):

| adjoint | amplitude | phase |
|---|---|---|
| gate rerun, η = 1 | −3.1 ± 1.0 % | −1.09 ± 0.53° |
| fresh, η = 1 | +1.4 ± 1.1 % | −0.43 ± 0.54° |
| fresh, η = 3 | −1.4 ± 1.0 % | −0.63 ± 0.44° |
| fresh, combined | −0.2 ± 0.8 % | −0.56 ± 0.40° (1.4σ) |

**Against the reading written before the runs:** the outcome is between the
cases.
- "Both η pass" holds. "arc0 phase within 1σ of 0" holds at η = 1 (0.8σ)
  and not at η = 3 (1.4σ). So this is not the clean close defined there.
- "η = 1 fails, η = 3 passes" and "both fail" did not happen.

**What it shows:**
- The gate failure does not repeat. The amplitude offset is gone
  (−0.2 ± 0.8 %).
- The phase is unresolved. The fresh value is consistent with zero and also
  with the −1.26 ± 0.53° that prompted the check. At 95 % the lag is
  between about −1.4° and +0.2°. The gate rerun and the fresh runs together
  give −0.76 ± 0.32° (2.4σ), but that includes the data that raised the
  question.
- The heavy-tail explanation is neither confirmed nor excluded. η = 1
  passed. Its Hotelling p is low in both corrected runs, however (0.032,
  0.048; Fisher 0.011, post hoc), and the fresh arc3 phase at η = 1 is
  −4.4 ± 1.3°, which neither the gate rerun (−0.6 ± 1.6°) nor η = 3
  (+0.5 ± 1.5°) shows.
- Static k in the fresh forward is 1.00177 ± 0.00020, +38 pcm (1.9σ) from
  `noise.keff`.

**η = 3 is cheaper at 30 Hz.** The adjoint runs take 1.5-1.7× less time, and
the FOM is 2.6× (arc0), 2.2× (arc3) and 2.4× (arc5) that of η = 1. Use
`--eta 3` for uncancelled adjoints at 30 Hz. The driver's default is
unchanged, so earlier commands still reproduce.

The 9b disposition stands.

## 30 Hz phase measurement (planned 2026-12-13)

This measures the arc0 phase of forward / contraction at 30 Hz. It is not a
gate check. Everything below is fixed before the runs.
- **Runs** (`stage9/p30_tasks.txt`, 6 tasks, gate sizes): two arc0 adjoints
  at η = 3 (seeds 9101, 9201) and four forwards on mesh A (seeds 9101,
  9201, 9301, 9401).
- **Analysis:** `python stage9/phase30.py`. Replicas are pooled with equal
  weight; a forward replica enters through δd and F₀ together.
- **Primary result:** all fresh η = 3 data (the 30 Hz check's forward and
  η = 3 adjoint plus the new runs). The expected error is ±0.23°. The gate
  rerun is left out because it raised the question, and η = 1 because it is
  the noisier game.
- **Secondary:** the new runs alone, expected ±0.27°. They have not been
  seen in any form.
- **Reading of the primary phase:**
  - *below 2σ:* no lag detected. Quote the 95 % interval and close.
  - *2–3σ:* unresolved. Quote the value and stop; no further extension.
  - *3σ or more, and the new runs alone have the same sign:* the lag is
    real. Investigate the 30 Hz forward (cancellation, η) before using
    30 Hz phases to better than 1°.

## 30 Hz phase result (2026-12-14): no lag, closed

LS6 array 3676490, six tasks, all exited 0. From `stage9/phase30.py`:

| data | replicas (forward, adjoint) | phase | amplitude |
|---|---|---|---|
| **primary: all fresh, η = 3** | 100, 60 | **+0.03 ± 0.23°** (0.1σ) | −1.06 ± 0.48 % |
| new runs only | 80, 40 | +0.24 ± 0.28° (0.9σ) | −0.82 ± 0.60 % |
| gate rerun, η = 1 (raised the question) | 20, 20 | −1.11 ± 0.52° | −3.19 ± 1.08 % |

- **By the rule fixed before the runs (below 2σ), no lag is detected.** The
  95 % interval is −0.4° to +0.5°. This closes the 30 Hz question. The
  earlier lag came mostly from the gate rerun's adjoint (contraction phase
  120.80 ± 0.47°; the four fresh adjoints give 119.5–119.9°).
- **Amplitude, not covered by the rule:** −1.06 ± 0.48 % at η = 3, 2.2σ.
  With the fresh η = 1 adjoint included it is −0.51 ± 0.47 % (post hoc).
  An offset of up to about 2 % at 30 Hz is therefore not excluded. No
  further runs are planned for it.

## Pool-detector lag relative to the core (2026-12-14, brief R2)

`stage9/pool_lag.py`, log `stage9/stage9b_log_pool_lag.md`, figure
`figures/fig2_triga_pool_lag`. No new runs: the corrected rerun's forwards on
meshes A and B (40 replicas per frequency), plus the five fresh 30 Hz
forwards (140 in all). Here the reference is the noise itself, δd relative to
δF, not G₀ δρ. The amplitude is |δd/δF| over its own 0.1–3 Hz mean, which
avoids the poorly sampled d₀ of the far detectors.

- **The lag is still there in the corrected rerun.** Every detector lags the
  core at 30 Hz (3.9σ or more). At 100 Hz all do, but det4 and det5 only at
  2.5σ and 2.0σ.
- **It does not grow with distance. It shrinks.** The arc phase changes by
  +0.195 ± 0.006 °/cm at 30 Hz and +0.50 ± 0.03 °/cm at 100 Hz; the point
  detectors give +0.200 ± 0.016 and +0.58 ± 0.08. A travel delay through the
  pool would have the opposite sign. The errors treat the detectors as
  independent, and a straight line is only a summary (χ² 74 / 4 for the arcs
  at 30 Hz): about 40 % of the change is in the first 5 cm.

  | detector | r (cm) | phase 10 Hz (°) | 30 Hz | 100 Hz | delay 10 Hz (ms) | 30 Hz | 100 Hz | amplitude 100 Hz |
  |---|---|---|---|---|---|---|---|---|
  | det0 | 55.8 | −2.83 ± 0.05 | −8.35 ± 0.07 | −25.50 ± 0.41 | 0.79 ± 0.01 | 0.77 ± 0.01 | 0.71 ± 0.01 | 0.887 ± 0.006 |
  | det1 | 60.8 | −2.27 ± 0.08 | −6.80 ± 0.13 | −22.38 ± 0.76 | 0.63 ± 0.02 | 0.63 ± 0.01 | 0.62 ± 0.02 | 0.923 ± 0.010 |
  | det2 | 65.8 | −2.28 ± 0.17 | −6.61 ± 0.25 | −20.66 ± 1.49 | 0.63 ± 0.05 | 0.61 ± 0.02 | 0.57 ± 0.04 | 0.967 ± 0.021 |
  | det3 | 70.8 | −2.06 ± 0.33 | −5.91 ± 0.48 | −16.93 ± 1.68 | 0.57 ± 0.09 | 0.55 ± 0.04 | 0.47 ± 0.05 | 0.989 ± 0.041 |
  | det4 | 75.8 | −0.87 ± 0.71 | −4.62 ± 0.79 | −10.74 ± 4.24 | 0.24 ± 0.20 | 0.43 ± 0.07 | 0.30 ± 0.12 | 1.036 ± 0.072 |
  | det5 | 80.8 | −2.61 ± 0.77 | −5.13 ± 1.31 | −11.37 ± 5.67 | 0.73 ± 0.21 | 0.48 ± 0.12 | 0.32 ± 0.16 | 1.040 ± 0.103 |
  | arc0 | 55.8 | −2.90 ± 0.02 | −8.57 ± 0.03 | −26.21 ± 0.16 | 0.81 ± 0.01 | 0.79 ± 0.00 | 0.73 ± 0.00 | 0.888 ± 0.003 |
  | arc1 | 60.8 | −2.40 ± 0.03 | −7.23 ± 0.05 | −22.15 ± 0.30 | 0.67 ± 0.01 | 0.67 ± 0.00 | 0.62 ± 0.01 | 0.920 ± 0.003 |
  | arc2 | 65.8 | −2.29 ± 0.05 | −6.48 ± 0.09 | −21.26 ± 0.39 | 0.64 ± 0.01 | 0.60 ± 0.01 | 0.59 ± 0.01 | 0.950 ± 0.008 |
  | arc3 | 70.8 | −2.01 ± 0.10 | −5.99 ± 0.17 | −19.76 ± 0.82 | 0.56 ± 0.03 | 0.55 ± 0.02 | 0.55 ± 0.02 | 0.945 ± 0.018 |
  | arc4 | 75.8 | −2.06 ± 0.18 | −5.23 ± 0.27 | −17.41 ± 1.27 | 0.57 ± 0.05 | 0.48 ± 0.03 | 0.48 ± 0.04 | 0.961 ± 0.028 |
  | arc5 | 80.8 | −1.77 ± 0.27 | −5.22 ± 0.37 | −16.34 ± 2.47 | 0.49 ± 0.08 | 0.48 ± 0.03 | 0.45 ± 0.07 | 1.004 ± 0.037 |

- **Delay.** About 0.8 ms at 55.8 cm, falling to about 0.5 ms at 80.8 cm. It
  is nearly the same at 10 and 30 Hz and up to 10 % shorter at 100 Hz near
  the core, where the amplitude also falls by 11 %. One storage pole fits
  better than a pure delay there, but neither is adequate for the inner
  detectors (arc0: χ² 1062 and 2864 for 12). So the delays are descriptions
  at each frequency, not a fitted model.
- **Cause, inferred, not tested:** thermal neutrons held up in the reflector
  and near pool, with the far detectors fed more by fast neutrons that
  thermalise locally. A tally of the phase by group would test it.
- **Azimuth.** There are only two: points at 210°, arcs at 140–165°. At equal
  radius the points lag less, by 0.24 ± 0.06° at 30 Hz and 0.65 ± 0.36° at
  100 Hz. The two sets also differ in size and height, so this is not
  evidence of an azimuthal trend, and these runs cannot give one.
- **Low frequency, unexplained.** From 0.1 to 1 Hz the two inner radii sit
  between −0.2° and −0.4° (σ 0.01–0.07°), with no clear trend, where a 0.8 ms delay would give −0.03° at
  0.1 Hz. It is well inside every tolerance used here.
- **Corrects the first gate's note above** ("about 0.8–1 ms at every
  frequency"). That was arc0 and det0 only, and against G₀ δρ. Against δF it
  is 0.7–0.8 ms there, and less farther out.
