# Status

Updated: 2026-12-26.
Stage definitions and gates: design doc §5. Overview: [`README.md`](README.md).

## Stages

| Stage | What it adds | Status | Record |
|---|---|---|---|
| 0 | Preflight: reference scripts, Abeille build, library check | **Passed** (with notes below) | `stage0/stage0_log.md` |
| 1 | Complex weights, complex tallies, Re–Im covariance | **Passed** (35/35, exact; 1d MPI 1 vs 4 ranks 6/6, ≤ 9e-13, 2026-11-30) | `stage1/stage1_log.md`, `stage1/stage1_log_mpi.md` |
| 2 | $i\omega/v$ copy reaction, no fission | **Passed** (43/43) | `stage2/stage2_log_2a_2b_f7.md` |
| 3 | Fission with $1/k$, delayed neutrons, generation loop, growth guard | **Passed** | `stage3/stage3_gate.md` |
| 4 | Space dependence (slabs vs $S_N$) | **Passed** (9/9); STD-C criterion introduced | `stage4/stage4_gate.md` |
| 5 | Weight cancellation | **Passed**; 5d gated on Im FOM (amendment) | `stage5/stage5_gate.md` |
| 6 | Sampled noise source from $\delta\Sigma$ perturbations | **Passed**: 6a/6b 22/22, 6c 6/6 vs Abeille (global amplitude resolved to about ±5 %, shape to 0.3 %) | `stage6/stage6_gate.md` |
| 7 prep | Brief N1–N3: copied TRIGA transposition, noise extension, audits | **Done**: N1/N2 unit tests pass; N3a/N3b 6/6, and N3b at 4× particles plus the N3f forward control 6/6 (job 3599802; adjoint FOM 4–11 % of forward on this material). N3c (weight windows) moved to 9b prep | `stage7/stage7_prep_log.md` |
| 7 | Adjoint noise and reciprocity (amended 2026-11-20, 2026-11-20b) | **Passed** (30/30 after the 1 Hz rerun; 7c scattering checked against S_N, see gate) | `stage7/stage7_gate.md` |
| 9b prep | N3c: weight windows with complex weights; N5: shared TRIGA library (amendment 2026-11-22, runs before Stage 8) | **N3c passed** (unit tests; deep penetration 6/6, FOM ×240 and ×8600; infinite-medium adjoint 6/6, unbiased, no gain). **N5 done**: library audited and transposed (k∞ forward = transposed to 2.3e-5, vector = matrix per material); full-core transposed k = forward (vector −33 ± 17 pcm, matrix 0 ± 19 pcm, flat weight window); low-ω response follows G₀ with the IFP β_eff to within 2 % and 0.8° over 0.1–100 Hz and rejects the physical β (6 %, 2°) | `prep9b/n3c_gate.md`, `prep9b/n5_log.md` |
| 8 | Vibrating component (amendments 2026-11-22b, 2026-11-23) | **Passed**: 8a 6/6, 8b 4/4, 8c 16/18 (the two n = 1 thermal misses against Abeille dispositioned as an error in the reference: the adjoint contraction agrees with OpenMC and is 7.6σ and 5.5σ from Abeille) | `stage8/stage8_gate.md` |
| 9 | Many-group benchmark (C5G7) and TRIGA dry run | **9a passed** (12/15 with disposition: 3 single reflector cells at 3.6–3.8σ; relative noise within about 1 % and 0.1° of FEMFFUSION SP3, whose default noise operator had to be replaced by its full one). **9b passed** (46/49 with disposition; corrected rerun 2026-12-10, also 46/49). The adjoint gap is closed: Δρ fit +3.8 ± 3.6 pcm (first gate −11.5 ± 3.7). Static k is within 2 pcm of `noise.keff`, and δF/F₀ follows G₀ within 2.7 % and 0.72°. The two mesh failures are statistical. The 30 Hz reciprocity failure did not repeat with fresh seeds at η = 1 or η = 3 (2026-12-13); the arc0 phase lag is excluded beyond about 0.5° (+0.03 ± 0.23°, 2026-12-14) | `stage9/stage9a_gate.md`, `stage9/stage9b_gate.md` |

## Next

- Current brief: `briefs/noise_brief_12_18_26.md` (amended 2026-12-18; the
  earlier text, cited in older records as `noise_next_brief.md`, is kept as
  `briefs/noise_brief_12_17_26.md`). R1–R4 are due January 6, R5–R10
  January 31; R11's report February 19.
  - R1 (high-frequency limit): no existing result covers it with fission.
    **Gate not passed, 5/6** (2026-12-14). The one-group slab at 10 kHz
    misses |z| < 3 in the gate run and in its one rerun (3.37σ; 0.22 % and
    0.16° at most). A bin-size test then found the bias at 1 and 0.5 cm
    bins, and none at 0.25 or 0.1 cm with 240 replicas, so the misses are
    most likely chance (`stage4/stage4_gate.md`). Done.
  - R2, R3, R8 and R9: done 2026-12-14.
  - R6: done 2026-12-18 (`stage9/cost_model.md`). The LS6 gaps (array
    3690531): η = 3 costs the same as η = 1 at 1 and 10 Hz, so use it
    throughout. Adjoints without windows recover under 0.1 % of the
    response in 10⁷ histories, so they have no usable cost.
  - R7: `stage9/windows_x_cancellation.md`; the mechanism stays inferred.
  - R10: `upstream/PR_PLAN.md`. Drafts: `upstream/femffusion_report.md`,
    `upstream/abeille_report.md`. Nothing is posted.
  - R5: `paper/paper_numbers.md`.
  - R11: done 2026-12-20, see the R11 section below
    (`results/installed_channels.md`).
  - R1–R11 are done, R11 with 300 Hz (2026-12-21). Open: R11 on the v2
    geometry when its library exists.
  - R4: done 2026-12-14 (`make_figures.py`; PDFs in git, PNGs ignored by
    the repository's `.gitignore` and made by the same script). Figure 1
    Bode, 2 pool lag, 3 Σ|w| TRIGA, 4 z histograms, 5 Σ|w| stages 3 and 5.
    Not drawn: z for stages 3 and 5 (references not stored with the values)
    and 9a (SP3 reference, whose own error is comparable).
- All design stages are passed, and the follow-ups to 9b have reported:
  - the corrected gate rerun closed the adjoint gap (2026-12-10);
  - the windows × cancellation bias is set by the cancellation bin size
    (2026-12-07); the within-bin mechanism is inferred, not tested directly;
  - reciprocity at 30 Hz passes with fresh seeds (2026-12-13).
- Closed: the arc0 phase at 30 Hz is +0.03 ± 0.23° (2026-12-14), no lag.
  The amplitude there is −1.06 ± 0.48 % at η = 3.
- The OpenMC MG multiplicity double count stays a draft in `upstream/`. It
  is not to be submitted to another repository.

## R11: the installed channels as noise detectors (v1, 2026-12-21)

Brief amendment 2026-12-18 (task 4.3b). Record: `results/installed_channels.md`
(tables `results/installed_channels_data.md`, figures `figures/r11_*`).
Plan and amendments: `stage9/r11_plan.md`.
- **Runs:** az130 (NM-1000), az90 (NPP-1000), az270 (NP-1000) and the extra
  channel E-11 (in-core, chosen from the static rows,
  `stage9/r11_channel_choice.md`) at 1, 10, 30, 100 Hz; η = 3, windows, no
  cancellation, `noise.keff` 1.001392; 20 × 100 × 10⁴. LS6 3692270 (1–6),
  3692726, 3692846: 19 tasks, exit 0, about 70 node-hours with det0. The
  pilot's det3 and bp240_61 tasks were cancelled. Controls: all seven
  static rows reproduced (`stage9/r11_controls.md`).
- **Rows:** dominated by the core-wide mode up to 100 Hz (response to the
  core-wide source 35–38 times the fission-free one there). Each stays
  41–48° from its static row and moves 5.5–6.6° from its 1 Hz row by
  100 Hz. At 300 Hz: 8–9 times, 38–43° and 16–19°. Between channels: 1–3°
  apart at 1 Hz, 4.5–13° at 100 Hz, 14–36° at 300 Hz (static 28–71°).
- **Localized source:** opposite channels separate a single-element source
  from a core-wide one by amplitude (beyond 2 %) in 94–103 of 114 elements
  at every frequency, and by phase (beyond 3°) in 0, about 30, 77, 100 and
  107 elements at 1, 10, 30, 100, 300 Hz.
- **Distributed source** (step4d prior, 2 % and 1° or 3°): one direction
  (the scale) up to 100 Hz against three static, and a second at 300 Hz
  at 1° (eigenvalue 2.0 ± 0.6; 6.3 with converged rows). At 3° it appears
  only with converged rows (1.7 against 0.76). One fewer with the source
  amplitude and phase free. E-11 adds one at 100 Hz at 1° with converged
  rows, only just (1.10 ± 0.02).
- **Upgrade:** sample at ≥ 600 Hz (twice the highest frequency computed
  that adds a direction) with phase models good to about 1°; ≥ 200 Hz is
  enough for a localized source.
- Not done: item 3 (shim rod 2 vibration; needs rod gradients the layout
  model lacks).
- **300 Hz (2026-12-21):** η = 10, since η = 3 and 5 diverge there with
  windows and no cancellation. LS6 3699367, 4 tasks, exit 0, about 27
  node-hours. Control passed: az90 at 100 Hz agrees between η = 10 and 3
  (`stage9/r11_controls.md`).

## msrnoise cross-check (brief `briefs/msrnoise_crosscheck_brief.md`, 2026-12-26)

msrnoise 0.4.1, commit `365de00`, in its own venv (`~/msrnoise`; not
modified). Records: `msrx/check1_log.md`, `msrx/check2_log.md`.
- **Smoke test** (WSL): both workflows exit 0, 108 tests pass.
- **Conventions:** all confirmed in the code. Same harmonic sign
  (exp(+iωt)) and group order. Scatter storage is transposed and frequency
  units differ (Hz against rad/s); both are converted in the check script,
  and leaving either out changes the response by 17 % or more. No code
  change.
- **Check 1** (infinite medium, 2 groups, 6 families, thermal δΣa):
  **passed.** Closed form, `ref_inf` and msrnoise `uzero` agree on k to 12
  digits and on δφ/φ0 to 4e-11 from 0.001 Hz to 10 kHz. The branch passes
  6/6 from 0.1 Hz to 10 kHz (20 replicas, within 0.8 % and 0.2°, joint
  p 0.81). η = 5 needs cancellation from 1 kHz.
- **Check 2** (two-group slab, local absorber, 1 Hz to 1 kHz):
  msrnoise against S_N **passed 4/4**. In the diffusion limit the
  difference falls at second order, to 0.1 % or less. At fixed cross
  sections it falls with width only where the response is large. Branch
  against S_N **passed 4/4**, within 0.8 % and 0.2°. 1000 Hz failed first
  on one entry (|z| 3.29) and passed the 60-replica rerun, under a rule
  added after that failure (amendment 2).
- **Check 3** (TRIGA against the TFM): no noise result; waits for the TFM
  exports from O. Chvala (draft request `upstream/msrnoise_request.md`,
  not sent). Static CE run of the shipped deck agrees with the published
  k, β_eff and Λ_eff to 8 pcm, 0.1 % and 0.01 % (4e8 histories, LS6).
  Multigroup library done: k +78 ± 6 pcm against CE, production shape
  within 0.1 %. In multigroup β_eff agrees with CE (−0.2 ± 0.6 %); Λ_eff
  comes out −1.9 ± 0.6 %, but the fit's own bias could explain that, so a
  direct CE comparison is set up (`tacc/check3_alpha_ce.slurm`). Split deck
  and the four case inputs are ready and tested on a small library
  (`msrx/check3_deck.py`). Run sizes: first estimates, 1 to 3 node hours
  per case and frequency for 0.5 % from 1 rad/s up; to be measured by
  `tacc/check3_sizing.slurm` and `tacc/check3_kstat.slurm` (not run).
  Then the gate. Record: `msrx/check3_log.md`.

## Open items and known limitations

- **Variance of transposed libraries.** A multiplicity above 1 can make the
  second moment infinite (`adjoint_noise_lib.second_moment_radius` ≥ 1; N3x
  has 2.05). Check this for every adjoint test material; the TRIGA library
  needs windows (N3c, implemented 2026-11-22). Checked for all 185 N5
  materials 2026-12-14: 181 transposed ones are ≥ 1, all but the control-rod
  absorbers (`prep9b/n5_log.md`).
- **OpenMC MG multiplicity (found in ce_mg_triga 540ab07; confirmed in
  this source 2026-12-04, `scattdata.cpp`).** MGMC samples
  the outgoing group from the nu-scatter row and then multiplies by M,
  so a multiplicity that varies along a row is counted twice
  (`ce_mg_triga/openmc_issues/ISSUE_mg_multiplicity_row.md`, not posted).
  N1 makes M constant along every row, so the adjoint libraries here are
  not affected, and `effective_operator` models the same sampling. Check
  any forward library with (n,2n), such as the N5 library above 6 MeV.
- **Negative real weights in ordinary runs: fixed 2026-12-14.** The
  norm-based roulette applied outside noise mode too, where OpenMC kills a
  negative weight. It is now conditional on noise mode
  (`src/physics_common.cpp`). Noise runs are unchanged: a 10 kHz replica
  rerun with the new build differs from its stored result by 1.8e-15,
  less than two runs of the same build differ (3.4e-15, thread summation
  order). Checked: 39 noise unit tests, regression test
  `mg_survival_biasing`. Not tested: an ordinary run with negative
  weights, and the continuous-energy regression tests (no NNDC data here).
- **N5, shared TRIGA library.** Regenerate the CASMO-70 library once in
  ce_mg_triga (`step1d_mgxs.py`) with inverse velocity, delayed
  nu-fission and χ_d per family, β and tallied λ_k. Both projects then use
  it, transposed by N1 + N2. Done 2026-11-26 (`prep9b/n5_log.md`).
  Remaining: the IFP G₀ fit leaves a 3–4 % amplitude tilt across 0.1–100
  Hz (χ² 72 / 13). It is best explained by a 17 ± 2 pcm offset between
  `noise.keff` and the model's k (χ² 22 / 12), or less well by β_eff/Λ
  2.7 % lower in multigroup.
  Refitted 2026-12-14 with the pinned k (brief R3): the tilt remains,
  −0.57 ± 0.18 % per decade, χ² 97.7 / 13. A k offset is not the whole
  explanation (+10 ± 1.4 pcm is still fitted where 0 is expected).
- **Pool-detector lag (brief R2, 2026-12-14).** The detectors lag the core
  by about 0.8 ms at r = 55.8 cm, falling to about 0.5 ms at 80.8 cm. The
  cause (thermal storage in reflector and pool) is inferred, not tested.
  The detectors cover only two azimuths, so no azimuthal trend is available.

- **TRIGA adjoint gap (Stage 9b).** The adjoint noise results are low by
  a reactivity-like gap, so the offset scales with G₀. It has two parts
  (`stage9/stage9b_gate.md`, rounds 3–4):
  - **Cancellation × windows:** Δρ ≈ −5.6 (h/h_A)² pcm. It is about −6
    pcm with gate mesh A and −22 pcm with mesh C. Round 6 showed that
    plain averaging of windowed weights is biased, so this is most likely
    the adjoint's windows mixed within cancellation bins.
  - **A mesh-independent gap** of −6.2 ± 1.9 pcm in the adjoint game. It
    persists without cancellation (−6.6 ± 2.5 over six frequencies) and
    matches the eigenvalue gap; combined, −7.1 ± 2.3 pcm, about 1 % on the
    plateau.
    - **Resolved (J7, 2026-12-05): OpenMC's multiplicity double count in
      the forward game.** The constant-multiplicity forward k is 9.2 ±
      1.0 pcm lower (1.001392), and the transposed k then matches (+1.3 ±
      5.6 pcm). The adjoint was right; forward results with the plain
      library are about 1.3 % high on the plateau.
  - Excluded so far: the transposed data, the angular transposition, the
    static phase and sampled source, the contraction, radial averaging,
    and heavy tails.
  - Weight windows were used in every biased run and in no reference
    forward run. Round 5 showed they bias the generation game (next item),
    so both parts of the gap may come from windows rather than the
    adjoint.
  - No cancellation costs the same as mesh A up to 10 Hz, 1.7× at 30 Hz,
    and more than 24 h at 100 Hz.
- **Noise-mode weight windows × cancellation (Stage 9b rounds 5–6,
  confirmed 2026-12-05).** Windows alone are unbiased (−0.4 ± 0.5 %).
  - Plain averaging of windowed weights in a bin that mixes windows is
    biased: the windowed prescribed forward at 1 Hz is +2.4 % with mesh B,
    +14.9 % with A at 2000 particles per batch, and +47.9 % with A at 10⁴.
  - **Round 8 (2026-12-07): nesting does not fix it.** With cancellation
    mesh W nested in the window cells, the windowed forward is still
    +37.8 ± 0.6 %; W without windows is +0.6 ± 0.4 %. Mechanism unknown.
  - Excluded: split copies (local secondary bank), and the bank roulette
    (exact in a flat box).
  - **Rule:** do not combine noise windows with cancellation. Windows
    without cancellation are unbiased.
  - The window-relative estimator (`noise.cancellation_windowed`) is
    opt-in only. It diverges unless the window centres are ∝ 1/importance
    of the game (unit test).
  - Neither a one-group fissile slab with a gradient (−1.1 ± 3.3 %) nor a
    two-group slab with fission born fast from thermal parents (−0.3 ±
    0.6 %) reproduces it. Nor does a near-critical delayed two-group slab
    (keff = slab k, ~800 generations/batch; +0.4 ± 2.1 %).
  - **Round 9: reproduced locally.** A 1-D layered slab of the real N5
    fuel and water (`stage9/slab70_repro.py`) gives +25.5 ± 4.1 % with
    windows + cancellation, against +0.7 % with windows alone and +5.4 ±
    3.9 % with cancellation alone.
  - **Gate rerun (2026-12-10): 46/49, adjoint gap closed.** Δρ fit +3.8 ±
    3.6 pcm (was −11.5 ± 3.7); static k +2 pcm from `noise.keff`. Fails:
    meshes 1 Hz and 10 Hz (single far/mid bins, integral and Hotelling
    clean), reciprocity 30 Hz (arc0 Re, the same component as the first
    gate). Under the null, ≥ 3 of the 14 statistical checks fail with
    probability 0.21. Accepted with disposition (2026-12-10).
  - **30 Hz check (2026-12-13): reciprocity passes at η = 1 and η = 3**
    with fresh seeds. The arc0 amplitude offset is gone (−0.2 ± 0.8 %). The
    suspected phase lag is not there (+0.03 ± 0.23°, 2026-12-14). Use η = 3 for
    uncancelled adjoints at 30 Hz (FOM 2.2–2.6×).
  - **Cause: cancellation bin size.** 1 cm bins under 5 cm windows: +1.7 ±
    3.3 %; 10 cm bins diverge. Multiplicity, angular scatter and delayed
    neutrons are ruled out (all ε ≈ 2–3.5e-4 per generation, amplified by
    the near-critical chain). Mechanism: averaging inside a bin where
    window history correlates weight with importance. Rule: bins ≪ window
    weight-change length, else do not combine. 2.5 cm bins: +6.2 ± 3.8 %,
    consistent with ε ∝ h² (weakly preferred over ∝ h).
    OpenMC now warns when noise windows and cancellation are both on, and
    the `cancel_and_roulette` comment gives the round 9 mechanism.
- **`noise.keff` against the TRIGA model's k.** The plain forward vector k
  is 1.00148 ± 0.00001, which includes OpenMC's 9 pcm double count. With
  the constant-multiplicity library it is 1.001392 ± 0.000010 (J7). That
  is the value to pin (σ ≤ 3 pcm, as 9a); it is 2 pcm from ce_mg_triga's
  1.00137. The 11–15 pcm offset that explained N5's G₀ tilt was the double
  count.

- **MPI.** The local build has no MPI.
  - Stage 1d's 1-vs-4-rank check passed 6/6 on LS6 (job 3624510,
    `stage1/stage1_log_mpi.md`). Everything agrees to ≤ 9e-13: tallies and
    per-generation Σ|w| through cancellation, bank roulette and weight
    windows. The sampled source refuses 4 ranks as documented.
  - The sampled noise source refuses more than one MPI process (fatal
    error).
  - Runs use threads plus concurrent replicas instead.
- **FEMFFUSION**: built locally (`~/dev/external/FEMFFUSION`, commit
  1611f90, Ubuntu deal.II 9.5.1 / PETSc 3.19; its 99 built-in tests pass,
  including the noise and vibration ones). The TACC build script is
  `tacc/build_femffusion.sh` (deal.II module). Its cross-checks in 4b, 6c
  and 9a are informational; 9a's gate depends on it.
  - On LS6 (`dealii/9.4.0-real`, Intel 19.1, PETSc/SLEPc 3.16) it
    passes its test suite after six build-time workarounds, listed in
    `tacc/README.md`. Two are real FEMFFUSION bugs that GCC hides: 26
    `void` PETSc callbacks, and integer cell indices computed through
    `log10`/`pow`. The ROM unit tests are skipped: that deal.II has no
    LAPACK.
- **Stage 8 geometry: resolved.** The paper's x-vibrating pin at
  (−2.52, −2.52) and Abeille's y-vibrating pin at (+2.52, −2.52) are related
  by a 90° rotation of a fully symmetric assembly, so the fields are
  rotations of each other. 8c uses Abeille's input. The Eq. 26 form is
  arccos, as in Abeille. Stage 8's gate adds the adjoint contraction
  ⟨χ, δS⟩ as a second estimator (amendment 2026-11-22b).
- **Abeille local patch.** The reference build carries one fix (kcol
  restored before `record_generation`); see `tacc/build_abeille.sh`.
- **Plots.** Produced 2026-12-14 (`make_figures.py`, brief R4). The z
  histograms cover stages 2, 4, 6b, 7a and 8a; the others are in the logs.
- **Heavy-tailed statistics.** Twice (3b, 5a), 20 small replicas
  understated the spread. Gate runs now use at least 20000 particles per
  replica, and misses are rerun with fresh seeds before being treated as
  bias.

## Design doc amendments

| Date | Stage | Change |
|---|---|---|
| 2026-11-18 | 4 | STD-C for correlated mesh tallies: integral z plus Hotelling $T^2$ on principal components replaces the z-histogram test |
| 2026-11-19 | 5 | 5d gates the Im FOM ratio; mesh averaging cannot reduce Re variance when weights are in phase |
| 2026-11-20 | 7 | Bilinear convention (transposed library at +ω, conjugation only in post-processing); adjoint = forward solver on the N1 + N2 transposed library (no code change); tests 7a–7f redefined per the brief |
| 2026-11-20b | 7 | 7e dropped (negative frequencies are rejected and not needed under the bilinear convention); 7c uses P0 + P1 for both perturbations (S_N: P0 alone is 25 % off for a scattering change) and a paired test; penetration statistics deferred to 9b |
| 2026-11-22 | 9b prep | Stage 9b preparation (N3c weight windows, N5) runs before Stage 8. Noise-mode windows: absolute (source weight scale), modulus comparisons, phase-preserving split, fission sites checked at birth, windows replace the noise roulette inside their mesh; tests N3c-u/a/b |
| 2026-11-22b | 8 | Pin orientation resolved by symmetry (Abeille's used); gate adds the adjoint contraction ⟨χ, δS⟩ (P0 + P1, from tallies) as a second estimator; statistics sized from a measured forward σ |
| 2026-11-23 | 8 | Vibration coefficient c_n derived; sampling rule (each side's own kernel and fission data, normalised by the collision material's Σt); `vibration` input |
| 2026-11-26b | 9b on | Per-entry STD amplitude/phase tolerances must be exceeded at 3σ to fail (`std_criterion(..., significance=3)`); evaluation thresholds and all other tests unchanged; not retroactive (9a logged: 14/14 under it) |
| 2026-12-14 | 4 | High-frequency limit with fission (brief R1): slabs 4a and 4b at 1, 3, 10 kHz, η = 5, cancellation on 0.25 cm bins, STD-C with 2 % and 1°; a case failing only the \|z\| < 3 clause is rerun once with 60 replicas |
| 2026-12-07 | 9b | Corrected gate rerun: constant-multiplicity forward library (OpenMC's double count of row-varying multiplicity, −9.2 pcm), adjoints with windows but no cancellation (windows × cancellation bias), `noise.keff` 1.001392 (σ 1 pcm); same 49 checks; the first gate is kept as recorded |
| 2026-11-28 | 9b | Gate sizes recorded: forward 20 × 25 × 10⁴, adjoints 20 × 400 × 10⁴ with a fresh seed (5001); logged diagnostic: reciprocity offset fitted as a transposed-game reactivity gap Δρ (forward/contraction = 1 − Δρ G₀), not gated |
| 2026-11-27 | 9b | Σ\|w\| generation ratio fitted over the generations ≥ 10 % of the batches reach (was: every batch); ended chains add zero, so the sum is unbiased; far adjoints (arc3, arc5) had no generations under the old window; threshold unchanged |
| 2026-11-26c | 9b | Configuration and gate: N5 library and absorber (ε = 0.1); 12 pool detectors forward, adjoints for arc0/arc3/arc5 (1/v response); contraction P0 + P1 on 1 cm voxels, paired with the forward; adjoint CADIS windows from ce_mg_triga's random-ray flux plus cancellation; meshes A (fuel-aligned) and B (halved); per frequency: reciprocity, Σ\|w\| bounded, A vs B paired; 49 checks; G₀ and static k logged |
| 2026-11-26 | 9a | Reference uses FEMFFUSION's full noise operator (`-matrixfree_type_A full_allocated`): the default non_diagonal SP_N noise operator omits the cross-moment Marshak terms at vacuum boundaries (δφ/φ₀ fell to 0.75 at the vacuum edge in SP3, 0.60 in SP5, not in SP1) |
| 2026-11-25 | 9a | Reference: FEMFFUSION `ref1_FE2` SP3 of examples/2D_C5G7_NN as shipped (UO2 kinetics on the perturbed MOX mix reproduced); relative noise per pin cell and group; outside the perturbed assembly, amplitude 5 % and phase 2° where OpenMC is precise enough, ≥ half the cells evaluated, both cancellation meshes (51, 102); OpenMC k from a separate eigenvalue run, σ_k ≤ 3 pcm |

## Log

- 2026-12-27: msrnoise Check 3 split deck and case inputs written and
  tested; MG kinetics job submitted on LS6.
- 2026-12-27: msrnoise Check 3 library back from LS6: good. Static method
  for Λ_eff and β_eff in multigroup written and tested with S_N.
- 2026-12-27: msrnoise Check 2 complete. The 1000 Hz rerun passes and the
  low bins of the first run do not come back.
- 2026-12-27: msrnoise Check 2 branch runs back: 3 of 4 pass, 1000 Hz
  fails on |z| < 3 only. Rerun with 60 replicas started on WSL.
- 2026-12-26: msrnoise Check 3 library job set up and smoke-tested; Check 2
  branch runs submitted on LS6.
- 2026-12-26: msrnoise Check 3 started: static step done, exports still
  missing, request drafted.
- 2026-12-26: msrnoise Check 2, deterministic half passed (msrnoise
  diffusion converges to S_N at second order in the diffusion limit). η
  table amended before the branch runs: 100 Hz diverged at η = 3.
- 2026-12-26: msrnoise Check 1 passed. The branch agrees with the closed
  form at all six frequencies, 0.1 Hz to 10 kHz (LS6, 0.5 node-hours).
- 2026-12-26: msrnoise cross-check started (Check 1 only). Conventions
  agree after two conversions (scatter transposed, Hz to rad/s). The
  deterministic routes agree to 4e-11; the branch runs go to LS6.
- 2026-12-21: R11 at 300 Hz (LS6 3699367, η = 10; the η control passed). The
  installed channels gain a second distributed-source direction at 1°.
  Corrects the 2026-12-20 report: the rows' Monte Carlo error had held the
  100 Hz eigenvalues down, and with converged rows E-11 does add a
  direction at 100 Hz.
- 2026-12-20: R11 300 Hz follow-up. The adjoint chain is supercritical at
  300 Hz with η = 3 and η = 5 (windows, no cancellation); η = 10 ends every
  batch. Amendment to `stage9/r11_plan.md`: 300 Hz at η = 10 with an
  az90 100 Hz η = 10 control; about 28 node-hours.
- 2026-12-20: R11 reported (`results/installed_channels.md`). Out-of-core
  noise rows stay core-wide to 100 Hz: a single localized source is
  separated by phase above the break, a distributed one is not resolved.
- 2026-12-18: brief amended: R11 redirected to the installed channels;
  sized at about 46 node-hours (110 with a 100 Hz top-up), under 150.
  Extra channel E-11, chosen from the static rows.
- 2026-12-18: R11 started. Fission-free controls reproduce ce_mg_triga's
  static rows for det0, az90, bp240_61 and det3 (sum within 0.4 %, angle
  at the noise floor); the noise rows are on LS6.
- 2026-12-18: R6 gaps run on LS6 (array 3690531; 3689353 was lost to node
  failures and a hung task). η = 3 is no costlier at 1 and 10 Hz; adjoints
  without windows miss the response (mean under 0.1 % of the windowed one).
- 2026-12-14: R2, R3 and the TRIGA figures (brief `noise_next_brief.md`).
  - R2: the pool-detector lag is still there in the corrected rerun and it
    shrinks with distance: at 100 Hz, −26.2 ± 0.2° at 55.8 cm and −16.3 ±
    2.5° at 80.8 cm (`stage9/stage9b_gate.md`).
  - R3: the G₀ tilt remains with the pinned k (`prep9b/n5_log.md`).
  - R4: figures 1–5 in `figures/`, from `make_figures.py`.
  - R8: second-moment radius of all 185 N5 materials: 181 transposed ones
    at or above 1 (fuel 1.8–1.9), no forward one.
  - R9: known limits recorded in `README.md`.
  - R6: at 1 Hz an adjoint to 1 % costs 5 (arc0), 24 (arc3) and 150 (arc5)
    node-hours with windows; the forward costs 0.7–2.7 for the same arcs and
    gives all detectors at once (`stage9/cost_model.md`).
  - R7, R10 and the FEMFFUSION and Abeille drafts written.
  - R5: numbers file written; R1 gate run 4/6, 10 kHz rerun started.
  - R1 rerun: hf2 passes, hf1 fails; the gate ends at 5/6.
  - Roulette of negative weights restricted to noise mode.
  - R1 bin-size test: bias at 1 and 0.5 cm, none at 0.25 or 0.1 cm.
  - R1 pilot: 1 cm cancellation bins bias the one-group slab at 10 kHz (up
    to 1.3°, 7.7σ); 0.25 cm bins pass.
- 2026-12-07: round 8. The windowed forward with cancellation nested in
  the window mesh (W) is still +37.8 %; W without windows is +0.6 %. The
  round-6 mechanism (averaging across windows) is wrong or incomplete.
  Rule until resolved: no cancellation with noise windows.
- 2026-12-05: J7 and round 6.
  - The adjoint gap's mesh-independent part is OpenMC's multiplicity
    double count in the forward game: constant-multiplicity forward k
    −9.2 ± 1.0 pcm, after which the transposed k matches.
  - The windows × cancellation bias is confirmed: none −0.4 %, B +2.4 %, A
    +14.9 % (2000 particles per batch) and +47.9 % (10⁴).
  - The review's window-relative estimator diverges with non-CADIS windows
    and is opt-in only. Added mesh W (nested in the windows) and the
    position-based window lookup.
- 2026-12-04: review items recorded (`stage9/stage9b_gate.md`).
  - OpenMC's double counting of row-varying multiplicity is confirmed in
    `scattdata.cpp`. It makes the forward game, not the transposed one,
    over-multiply: +0.25 to +10.5 pcm in k∞ per fuel.
  - Added `effective_operator(sampling="openmc")`,
    `constant_multiplicity_library` (unit test) and `kadj --const-mult`.
  - J7 measures the full-core effect.
- 2026-12-03: round 5. The windowed prescribed forward (CADIS from the
  arc0 adjoint map, mesh A) is +46 % at all detectors, with a G₀-like
  phase lag; noise-mode windows bias the fission-generation game.
  Normalisation is excluded. Leading hypothesis: windows × cancellation.
  Round 6 tests it.
- 2026-12-02: uncancelled arc0 adjoints across F7 (100 Hz timed out at
  24 h). The gap does not vanish without cancellation: −6.6 ± 2.5 pcm.
  This corrects 2026-12-01: cancellation smoothing is only the
  mesh-dependent part (−5.6 (h/h_A)² pcm), and a mesh-independent
  −6.2 ± 1.9 pcm remains, matching the eigenvalue gap.
- 2026-12-01: adjoint gap round 3. The gap scales with the adjoint
  cancellation bin size: mesh C −29.7 ± 4.2, A −9.9 ± 2.4, B −11.0 ± 4.2,
  none −4.2 ± 6.3 pcm. Mechanism: cancellation smoothing in the adjoint
  game. The 9b disposition is updated (`stage9/stage9b_gate.md`).
- 2026-11-30: Stage 1d MPI check, 6/6 (1 vs 4 ranks, ≤ 9e-13).
- 2026-11-30: adjoint-gap diagnosis, J1 and J2 (`stage9/stage9b_gate.md`).
  - Population bias in the eigenvalue comparison is inconclusive. The
    pre-stated −64 pcm at 5·10⁴ is rejected; 8·10⁵ gives −1 ± 8 pcm.
  - The prescribed-source forward agrees with 9b's sampled forward
    (−0.26 ± 0.36 %). Against the adjoint it gives Δρ = −9.9 ± 2.4 pcm, so
    the gap is in the adjoint noise game.
  - Round 3 tests adjoint cancellation smoothing (meshes C, B, none).
- 2026-11-29: Stage 9b cost and memory recorded in `stage9/stage9b_gate.md`.
  The gate took 184 node-hours, 14 forward and 170 adjoint. MaxRSS was
  13.5–14.0 GB per node, about 0.7 GB per replica.
- 2026-11-29: Stage 8c, Abeille n = 1 without cancellation (job 3612742),
  appended to `stage8/stage8_gate.md`. It is inconclusive: 144–150 of 600
  batches within the time limit and about 6× noisier per detector. Its
  dipole, 2.05j ± 0.90, matches Abeille's cancelled 2.03j and is 1.5σ above
  the contraction's 0.69j. The 8c disposition stands.
- 2026-11-29: Stage 9b closed: passed 46/49 with disposition. The mesh
  failure is statistical, and the reciprocity failures are the adjoint gap,
  a known limitation (`stage9/stage9b_gate.md`).
- 2026-11-29: Stage 9b gate runs, 46/49 (`stage9/stage9b_gate.md`).
  - Meshes A/B pass at 6 of 7 frequencies. At 0.3 Hz a single det5 bin
    reaches t 3.23, with p 0.83 overall.
  - All 35 Σ|w| checks pass.
  - Reciprocity passes at 5 of 7. 3 Hz fails on the Im integral (t 3.05)
    and 30 Hz on Hotelling (p 0.0026), both from arc0.
  - The pre-registered fit gives Δρ = −11.5 ± 3.7 pcm (χ² 13.5 / 20).
    With it, all seven pass (post hoc).
  - δF/F₀ follows G₀ δρ_N5 within 1.7 % and 1.25°. The pool detectors lag
    the core by about 1 ms above 10 Hz (−26° at 100 Hz).
- 2026-11-28: Stage 9b LS6 pilot, third round at 1 Hz
  (`stage9/stage9b_log_pilot.md`).
  - Transposed vs forward vector k like for like: −16 ± 8 pcm (forward
    1.00148, 11 pcm above `noise.keff`).
  - arc0 adjoint at 400 batches: σ 0.9 %, finite variance, 2.2 % low.
    Pooled over four runs, 2.7 ± 0.8 % low, matching the k gap's
    prediction of 2.2–3.1 %.
  - Each result is about 2σ, and no mechanism has been found. Amendment
    2026-11-28 records the gate sizes and a pre-registered Δρ fit across
    F7.
- 2026-11-27: Stage 9b LS6 pilot, second round at 1 Hz
  (`stage9/stage9b_log_pilot.md`).
  - Forward mesh A against B passes (max |t| 1.35, Hotelling p 0.85).
  - arc0's contraction is low by 0.4–6.6 % in three runs; pooled, 4–5 % at
    t 2.1–2.4. arc3 pooled is 7 % low at t 1.3; arc5 −11 ± 21 %.
  - Ruled out: cancellation smoothing (B against A, t −1.3) and the
    cell-average product (rings change it by −0.18 %).
  - Two candidates remain. 4× the batches cut σ by only 1.3–1.6×, a heavy
    tail that overstates the t-values. Alternatively, N5's transposed k
    −33 ± 17 pcm predicts 4.7 % low at 1 Hz.
  - The Σ|w| fit found no generations for the far adjoints; amendment
    2026-11-27 fits generations ≥ 10 % of the batches reach. All runs are
    below 1.
- 2026-11-27: Stage 9b LS6 pilot at 1 Hz (`stage9/stage9b_log_pilot.md`).
  - Forward δd at 1–4 % on all 12 detectors.
  - The adjoint phase now matches: Im/Re −0.118 against −0.121.
  - Reciprocity passes at arc0 (+6.6 %, t −2.1) and arc3 (+20 %, t −2.5),
    both low in the same direction.
  - arc5 tripped the growth guard on a one-site first generation; the guard
    is now 10⁶ for adjoint runs.
- 2026-11-26: Stage 9b designed (amendment 2026-11-26c) and piloted
  locally (`stage9/stage9b_log_pilot.md`).
  - Linearity in the absorber strength is exact (2e-13), so the strength is
    a scale factor and the gated runs use ε = 0.1.
  - **Solver bug fixed** (3d32d7862): noise-mode weight windows could
    roulette a source particle at birth before its random-number stream was
    set, which segfaulted on several threads. Regression test added.
  - **The adjoint needs energy-resolved importance windows plus
    cancellation.** Infinite-medium tests with a TRIGA fuel showed flat or
    absent windows heavy-tailed, with the phase wrong by up to 30×. Windows
    now come from ce_mg_triga's random-ray forward flux (CASMO-8), and the
    adjoint runs use cancellation mesh A.
  - The two-mesh gate uses δd: the static d₀ at the far detectors is barely
    sampled.
- 2026-11-26: **N5 done.** G₀ check (7 LS6 jobs, 112 node-hours): one
  real δρ = −32.64 ± 0.07 pcm fits δF/F₀ at all 7 frequencies with the
  IFP β_eff to within 2 % and 0.8° (χ² 72 / 13); the physical β misses by
  up to 6 % and 2° (χ² 322 / 13). `run_n5.py g0-analyze` gains diagnostic
  fits (β/Λ scale, reactivity offset).
- 2026-11-26: N5 transposed full-core k matches forward in both forms
  (vector 1.00104 ± 0.00015 against 1.00137, −1.9σ; matrix 1.00152 ±
  0.00017 against 1.00152), with a flat weight window (without one the
  transposed run is unusable: 0.586 ± 0.082). Audit log regenerated on LS6.
- 2026-11-26: N5 library arrived (ce_mg_triga 32ad772; local copies in
  ~/dev/triga_lib, outside the repo). Audit: 70 groups, 6 families, all
  kinetics data present; flags: empty Air/Aluminum scatter groups
  (negligible), (n,2n) row-varying multiplicity in rows 0-1 (known, small).
  Transposed library builds; k∞ checks pass (`prep9b/n5_log.md`).
- 2026-11-26: amendment 2026-11-26b (3σ per-entry tolerance rule from 9b
  on); `common/test_harness.py` covers both rules.
- 2026-11-26: **Stage 9a passed** (12/15 with disposition).
  - OpenMC k = 1.186489 ± 2.2 pcm (job 3615390); noise at cancellation 51
    and 102 (jobs 3615392/3).
  - Against FEMFFUSION's shipped noise operator every group failed, in the
    reflector at the vacuum boundary: that operator omits the cross-moment
    Marshak terms (amendment 2026-11-26). With its full operator: relative
    noise median −0.8 % / −1.0 %, core sums within 1 % and 0.1°, phases
    within 1.5°; 3 single reflector cells over 5 % at 3.6–3.8σ, dispositioned.
- 2026-11-25: Stage 9a set up (amendment 2026-11-25). `stage9/c5g7.py`
  reads FEMFFUSION's C5G7 noise example in place; OpenMC k = 1.18674 ±
  0.00024 (C5G7 transport reference 1.18655). FEMFFUSION reference run
  locally: ref1_FE2 SP3 k 1.18271; relative noise outside the perturbed
  assembly within 1.8 %/0.06° of ref0_FE1, 2.5 % of SP1, 0.5 % of SP5.
  A 30-batch OpenMC probe is within about 5 % and 3° of FEMFFUSION,
  before k is pinned down (at 1 Hz 1 pcm of k is about 0.1° and 0.2 %).
- 2026-11-25: FEMFFUSION built on LS6 (`tacc/build_femffusion.sh`): ALL
  TEST PASSED (ROM tests skipped). Workarounds in `tacc/README.md`;
  `tacc/diag_femffusion.sh` diagnoses start-up crashes.
- 2026-11-25: FEMFFUSION built locally (Ubuntu packages; 99/99 built-in
  tests pass). OpenMC is unaffected (a fresh configure still finds serial
  HDF5). TACC build script added.
- 2026-11-25: **Stage 8 gate passed.**
  - 8c gate runs (job 3612744, 960 batches): forward against contraction
    passes on all 6 detector/mesh pairs; the meshes are consistent; n = 2
    passes against Abeille.
  - n = 1 thermal against Abeille fails at both meshes, dispositioned as
    the reference (`stage8/diag/`).
- 2026-11-24: **8c near-pin discrepancy resolved on the OpenMC side**
  (`stage8/diag/README.md`).
  - n = 1 half-pin detectors: the adjoint contraction (no cancellation,
    independent of the forward vibration sampling) gives +0.740j ± 0.003
    above and −0.632j ± 0.003 below.
  - OpenMC forward agrees with it at no cancellation, 170 and 340 (within
    0.8σ). Abeille is 3.1× and 2.8× larger (7.6σ and 5.5σ off).
  - Abeille agrees with S_N in 1-D (slab, and a vibrating plate with two
    opposite interfaces), so its 2-D error is specific to this case; its
    cancellation is the remaining suspect.
  - Next: Abeille n = 1 with the shipped setting (cancellation off).
- 2026-11-24: **8a and 8b passed 10/10** (job 3609592, 100000 × 400 static
  particles, cancellation 1 cm).
  - 8a n = 1: detector within 0.05 % of S_N (σ 0.9 %); forward against
    contraction within 0.16 %; contraction within 0.21 % of S_N (σ 0.18 %).
  - 8a n = 2: forward σ 8.9 %, contraction σ 0.26 %, consistent with S_N.
  - 8b: response / ε at 0.05 and 0.1 cm is 1.005 ± 0.014 and
    0.990 ± 0.012 of the 0.2 cm value.
  - 8c diagnostic (job 3609594): OpenMC at cancellation 170 and 340
    agree with each other. Against Abeille the near-pin dipole has the
    same shape but about 3× the amplitude in Abeille (thermal upper half
    of the pin cell: 2.29 ± 0.20 against 0.95 ± 0.27, about 4σ).
  - Abeille on the 8a slab (local) agrees with S_N (0.973), and on a 1-D
    vibrating plate (two opposite interfaces, local) its dipole swing
    matches S_N (0.12 against 0.125). OpenMC on the same plate (10
    replicas, 0.125 cm cancellation) gives 0.1292 ± 0.0072 against S_N
    0.1262 and Abeille 0.1197, so all three agree in 1-D. The 8c factor of
    about 3 is specific to 2-D (lattice, finite layer width, or
    cancellation on a 170 × 170 mesh). Next: adjoint contraction for
    half-pin detectors (no cancellation anywhere), and an OpenMC forward
    run without cancellation.
- 2026-11-24: Stage 8 probes (jobs 3607700–3607705).
  - Slab: both harmonics agree with S_N.
  - 8c: the forward estimate is very noisy, for Abeille too; the adjoint
    contraction is about 700× more efficient for a detector.
  - Abeille n = 1 done (600 batches); n = 2 crashed.
- 2026-11-23: Stage 8 started.
  - Amendment 2026-11-23: c_n derived (arccos form; Abeille's conventions
    confirmed in its source, Δ = negative − positive). Each side's own
    kernel and fission data are sampled at collisions in the layer, which
    works where the material present has no fission.
  - Implemented the vibration source with unit tests: the source integral
    is −iπ/2 for n = 1 and 0 for n = 2.
  - `ref_sn1d` now accepts several materials (it compared materials
    elementwise).
  - Drivers for 8a/8b/probe and 8c are smoke-tested.
- 2026-11-23: **N3c passed** (jobs 3606525, 3606526).
  - Deep-penetration water slab: windowed detector within 0.11 % / 0.18 %
    of S_N; on vs off consistent; FOM ×240 at 1 kHz and ×8600 at 10 kHz.
  - Infinite-medium adjoint with group windows: unbiased (6/6), but the
    gap to forward is not closed. N3 gains 1–2× (adjoint/forward 0.07–0.25
    with windows against 0.05–0.30 without); CORTEX is 10–25× worse (rare
    thermal → fast transfer; windows cannot bias a reaction channel).
  - 10 kHz field check (logged): thermal bins near the source are starved
    by detector-optimised windows.
- 2026-11-22: N3c implemented (design doc amendment 2026-11-22).
  - Code: `apply_weight_window` (modulus, phase-preserving split, absolute
    windows); collision roulette hand-over; fission sites checked at
    birth.
  - Found: `settings.cpp` had refused windows since the first noise
    commit, so the N3c audit's "they apply" was wrong (correction noted
    in the prep log). Windows also forced OpenMC's shared secondary bank,
    which noise mode refuses.
  - Fixed during smoke tests: a segfault from the random-number stream
    not being set at a fission site's birth check.
  - Non-noise runs are bit-identical to the pre-change build (MG window
    case, 1 thread).
  - Unit tests: 27 noise tests pass, including complex-phase windows
    against the analytic answer and generators refused.
- 2026-11-22: N1 copy refreshed to ce_mg_triga 540ab07 (`transpose_library`
  plus its HDF5 wrapper, both verbatim). Sync tests: the whole-file fixture
  regenerated byte-identical to the e018a83 one, and the pure function
  matches TRIGA's own `sync_arrays.npz`. 13 unit tests pass.
- 2026-11-22: **Stage 7 gate passed.** Rerun of 7b/7d at 1 Hz (job
  3602980, 4× particles, fresh seeds): forward −0.29 % from S_N (z −1.0),
  reciprocity −0.43 % ± 0.5 %. The first-run +1.5 % was 20-replica
  spread, as in 3b and 5a.
- 2026-11-21: Stage 7 gate runs (commit c12f32cd8). 7a 10/10, pooled z
  mean +0.38, std 0.99; N3 amplitudes within 0.55 %, CORTEX within
  about 1 σ (1 %). Slab job 19/20:
  - 7b reciprocity passes at 1, 30 and 100 Hz (|fwd/adj| − 1 = +2.0 %,
    +1.1 %, +0.1 %, all within 2σ);
  - 7c absorber: fwd/contraction within 0.02–1.3 %;
  - low-ω check, 7f and 7d at 30 and 100 Hz pass;
  - adjoint FOM 0.3–0.6 of forward in the slab;
  - miss: 7d forward 1 Hz (see Next).

  N3b/N3f follow-up 6/6.
- 2026-11-20: Stage 7 driver written and smoke-tested locally (all paths
  run). New: `common/pt_lib.py`, a verbatim copy of ce_mg_triga's P0/P1
  contraction (540ab07) with a sync fixture, and
  `adjoint_noise_lib.pt_terms_complex`. S_N on the 4b slab: reciprocity
  exact to 1e-15; break 29 Hz (Λ_eff 29 µs, β_eff 535 pcm). Amendment
  2026-11-20b. Harness: an exact 0 = 0 with no variance now gives z = 0
  (it was NaN, i.e. a fail; no earlier gate hit this case).
- 2026-11-20: **Stage 6 gate passed.** 6c (CORTEX at 1 Hz) vs Abeille
  (job 3596959, 20 replicas, 219–230 batches each at the 21 h cap):
  two-sample STD-C passes in both groups (Hotelling p 0.63, max |z| 1.4).
  The OpenMC modulus is 1.1–1.5 % below Abeille's, 0.6 combined σ; the
  2 % check passes but only resolves about ±5 %, because Abeille's σ is
  2.2 %. The spatial pattern agrees to 0.3 %, the phase to 0.14 deg.
- 2026-11-20: Stage 7 prep gate run (TACC 3598276): N3a and N3b pass 6/6.
  N3a is precise: 0.15 % amplitude at 100 Hz. N3b's σ is 1–4 %, too large
  to test the 2 % tolerance. N3x (infinite variance) fails as predicted:
  means 8–10 % low, |z| up to 14. Abeille 6c still running (21 h cap).
- 2026-11-20: noise mode refuses weight windows (fatal error) until N3c
  is designed.
- 2026-11-20: Stage 7 brief N1 and N2 done. The TRIGA transposition was
  copied verbatim with a sync test, and the noise extension uses the matrix
  fission form. Unit tests pass: transposing twice is the identity, k is
  equal, and OpenMC transports exactly Aᵀ. N3 audits are written up: the
  noise game is complex-safe under multiplicity, weight windows are not, and
  a transposed library can have infinite variance. The Stage 7 amendment is
  in the design doc. The N3a/N3b gate run goes to TACC.
- 2026-11-19: Stage 6a/6b results committed (22/22). 6c OpenMC side done;
  Abeille built on TACC (node-local build) and running.
- 2026-11-19: Stage 5 gate passed.
- 2026-11-18: Stage 4 gate passed (STD-C amendment).
- Stage 3 gate passed; Stages 0–2 passed (initial commit 9e4eb3096).
