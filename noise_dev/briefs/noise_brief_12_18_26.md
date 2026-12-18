# Brief: noise branch after Stage 9 (remaining items)

Repository: `mg-complex-weight-noise-solver`. Written 2026-12-14 from `STATUS.md` of that date. **Amended 2026-12-18:** R11 is approved and redirected to the facility's installed channels (see R11 below).

**Where things stand.** Every design stage (0–9) has passed, and the 9b follow-ups have reported. The Proposal Draft now treats Aim 4 as verified rather than gated. What follows is what is left before the solver is called finished, then what the methods paper and the thesis need from it.

**Rules, as before.**
- Delete or rewrite no gate record. Corrections go in as new log entries and amendments.
- Nothing is posted outside this repository: no issues, no pull requests, no emails to other projects. Drafts go in `upstream/`, and the user posts them.
- Any change to the copied TRIGA functions follows the sync arrangement (N1).

## Before January 8 (the proposal draft goes to the advisor)

**R1. The high-frequency limit.** The proposal's verification list (task 4.2) names "the low- and high-frequency limits". STATUS shows the low-frequency limit (7f, N5's G₀ fit) but names no high-frequency check.
- **First,** say which existing results, if any, already serve. N3c's deep-penetration slab at 1 and 10 kHz against S_N may; the 7b and 7d runs at 100 Hz may not be high enough.
- **If none:** add one small test. At high ω the iω/v term dominates, so the noise falls toward its local, non-multiplying limit. Compare against S_N over 1–10 kHz on a slab with fission, at the usual 1–2% and 1° tolerances.
- **Record** it in the design doc as an amendment.

**R2. Pool-detector phase lag in the corrected 9b rerun.** The first gate logged that the pool detectors lag the core by about 1 ms above 10 Hz (−26° at 100 Hz). This may become a preliminary result for Aim 4, so it needs confirming on the corrected rerun (2026-12-10).
- **Report,** for each of the 12 pool detectors and each frequency:
  - the phase and amplitude of δd relative to δF (the core fission noise);
  - the implied delay with its error;
  - its trend with detector radius and azimuth.
- **Say plainly** whether the lag is still there and whether it grows with distance.

**R3. Re-fit N5's G₀ with the pinned k.**
- **Background:** N5's IFP G₀ fit left a 3–4% amplitude tilt (χ² 72/13). STATUS now attributes the offset that explained it to OpenMC's multiplicity double count.
- **Re-fit** with the constant-multiplicity library and `noise.keff` = 1.001392. Reuse runs where possible.
- **Report** χ²/n and the residual tilt. If the tilt remains, say so; don't fit it away.

**R4. Plots the design doc asks for** (Bode plots, z histograms, Σ|w| curves per stage). Do the TRIGA ones first, so one can go into the proposal:
- a Bode plot of δF/F₀ against G₀ from 0.1 to 100 Hz;
- the R2 phase-lag plot.

Use the TRIGA repo's figure style: PDF and PNG, physical units, error bars, greyscale-safe.

## Before the methods paper

**R5. Numbers file.** `paper/paper_numbers.md`: one line per number the methods paper will quote, giving the stage, the value with its error, the source file and the job number. Claude builds the outline from it.

**R6. Cost model for Aim 4.** From the 9a/9b logs and runs, tabulate the node-hours per adjoint per frequency needed to reach σ = 1% at a pool detector, with and without windows, at η = 1 and 3, and with and without cancellation. Include the forward cost for comparison. Aim 4's twin inversion (task 4.3) will need adjoints for up to 18 detectors at several frequencies, and its design depends on this table.

**R7. Windows × cancellation.**
- **Write it up as it stands:** the rule (cancellation bins much smaller than the window's weight-change length, or no combination); the h² scaling; the round 9 slab reproducer; and the code warning.
- **Optional, if cheap:** test the inferred mechanism directly. Within cancellation bins on the round 9 slab, measure the correlation of particle weight with adjoint importance with and without windows. If it is not cheap, state the mechanism as inferred.

**R8. Second-moment radius for every material.** Run `second_moment_radius` on every material of the N5 library and log the table. The TRIGA repo's task P1 is copying this function, so any change to it gets a changelog line, as N1 does.

**R9. Known limits, recorded as limits** in the README: the sampled noise source refuses more than one MPI process; windows and cancellation are not combined; the Abeille local patch.

## Drafts for other projects (the user posts them; do not post)

Draft each in `upstream/` with a minimal reproducer and the numbers:
- **FEMFFUSION:**
  - the default non-diagonal SP_N noise operator omits the cross-moment Marshak terms at vacuum boundaries (δφ/φ₀ falls to 0.75 at the vacuum edge in SP3 and 0.60 in SP5);
  - the two build bugs that GCC hides: `void` PETSc callbacks, and integer cell indices computed through `log10`/`pow`.
- **Abeille:**
  - the `kcol` restore before `record_generation` (the local patch);
  - the 2-D n = 1 vibration result, about 3× the adjoint contraction and the OpenMC forward (7.6σ and 5.5σ). Agreement in 1-D is part of the report.

The OpenMC multiplicity double count belongs to the TRIGA repo's issue drafts (`ce_mg_triga/openmc_issues/`), not here.

## Upstream plan for OpenMC (write, don't open)

**R10. `upstream/PR_PLAN.md`.** Split the noise mode into reviewable pull requests, in order. For example:
1. complex weights and complex tallies;
2. the iω/v copy reaction;
3. fission with delayed neutrons and the generation loop;
4. weight cancellation;
5. noise-mode weight windows, with the cancellation warning;
6. the sampled noise source;
7. the vibration source;
8. the adjoint workflow through transposed libraries (documentation, since it needs no code change).

For each, list the files touched, the tests that go with it (ported to OpenMC's regression-test format), the documentation pages, and what it depends on. Note anything that touches the plain (non-noise) code paths; those were bit-identical in N3c and must stay so.

## Approved (2026-12-18): the installed channels as noise detectors

**R11. What the facility's installed channels could see as noise detectors.** This replaces the optional pilot. It is the proposal's task 4.3b, and it is computational only.
- **Why:**
  - The facility's power channels work in current mode at power, which is what power-reactor noise (an oscillating absorber, a vibrating component) needs:
    - the NM-1000, a wide-range fission chamber;
    - the NP-1000 and NPP-1000, uncompensated boron ion chambers.
  - They are logged at only 10 Hz, below the 24 Hz break where spatial information appears, and the acquisition system won't be replaced for this work.
  - The facility is considering an upgrade. The question is what these channels could locate if recorded at full bandwidth, and what an upgrade should add.
- **Size it first with R6.** Report the estimate before submitting. If it is above about 150 node-hours, wait for the user.

**Runs**
- **Detectors**, the proxies the TRIGA repo already uses:
  - az130 (NM-1000);
  - az90 (NPP-1000; the real chamber is raised, so note that);
  - az270 (NP-1000).

  All are at r = 55.84 cm with a 1/v response. Exact positions are still to come from the facility.
- **Frequencies:** 1, 10, 30 and 100 Hz.
- **Settings:** adjoint noise rows G(ω) with η = 3, windows on, no cancellation (the windows × cancellation rule), and `noise.keff` = 1.001392 with the constant-multiplicity library.
- **Model:** the current v1 geometry and the N5 library. The TRIGA repo is rebuilding on the facility-confirmed geometry (v2), whose water-filled beam ports change az90 by −43% in the static problem. So label everything v1, and plan to repeat the analysis on v2 once that library exists (not in this brief).

**Report**
1. **Rows against the static G.** For each channel and frequency, the angle between the noise row and the static G row over the 570 segments, in the noise-weighted metric. Say whether the row's spatial pattern changes above the break.
2. **Opposite channels.** For an absorber of varying strength in each segment (by contraction, χᵀδS), map over the core:
   - the phase difference arg(G_i/G_j) for the pairs az270–az90 and az270–az130;
   - the amplitude ratio |G_i/G_j| for the same pairs.

   Say where in the core the phase separates sources by more than the phase error a model would carry (use 1° and 3°).
3. **Optional, if cheap with the Stage 8 contraction:** the same maps for a lateral vibration of shim rod 2 in x and in y.
4. **Identifiability per frequency.** Prior-whiten the 3 × 570 complex G(ω) with the TRIGA repo's source prior (`step4d`). Add a model-error term in amplitude and phase (2% and 1° independent per channel, and 2% and 3°). Report:
   - the singular values;
   - the number of directions determined at each frequency, as the static analysis counts them.
5. **What an upgrade should add.** From items 1–4, give:
   - the sampling rate needed: twice the highest frequency that adds a direction;
   - whether one more channel adds a direction above the break. Use the existing static rows to choose between bp180_61 (a fixed beam-port position) and the in-core position E-11, then run only the better one at the four frequencies.

**Deliverables**
- A STATUS section.
- `results/installed_channels.md`, with the phase maps and singular-value plots in `figures/`.
- A line for the proposal in the TRIGA repo's `proposal_changes.md` style, which Claude merges.

## Deliverables

- STATUS entries for R1–R4 and R6–R9.
- The R4 figures in `figures/`.
- `paper/paper_numbers.md` (R5), `upstream/` drafts and `upstream/PR_PLAN.md` (R10).

**Dates.**
- R1–R4 by **Jan 6**, so the proposal can quote them.
- R5–R10 by **Jan 31**. The methods paper is due in March 2027 and comes first.
- R11:
  - the R6-based cost estimate by **Jan 31**;
  - the runs after R5–R10;
  - the report by **Feb 19**, so a first look can be shown at the proposal defense.
