# Numbers for the methods paper (brief R5, 2026-12-14)

One line per number: stage, value with its 1σ error, source file, LS6 job.
Errors come from the spread over replicas (20 unless stated). "local" means
run on the workstation. Where a gate had misses, the disposition is in the
gate file named, and the number of passes includes them as failures.

## Verification, infinite medium and slabs

| # | Stage | Quantity | Value | Source | Job |
|---|---|---|---|---|---|
| 1 | 1 | Real part of a real-weight run against the plain run | bit-identical, 480 bins | `stage1/stage1_log.md` | local |
| 2 | 1 | 1 against 4 MPI ranks, largest relative difference | ≤ 9e-13, 6/6 | `stage1/stage1_log_mpi.md` | not recorded |
| 3 | 2 | iω/v reaction without fission, checks passed | 43/43 | `stage2/stage2_log_2a_2b_f7.md` | local |
| 4 | 3 | Point kinetics 0.1–100 Hz, two-estimator checks | 14/14 | `stage3/stage3_gate.md` | 3589518, 3591800 |
| 5 | 3 | Generation ratio of Σ\|w\| against K̃_cb, convergent cases | < 1.1e-4 relative | `stage3/stage3_gate.md` | 3589518, 3591800 |
| 6 | 3 | Generation ratio above the cut-off (3c) | 1.00510 against 1.00526 | `stage3/stage3_gate.md` | local |
| 7 | 4 | Slabs against S_N, 0.1–100 Hz, largest bin error | 1.34 %, 0.27° (9/9) | `stage4/stage4_gate.md` | 3592829 |
| 8 | 4 | Point-kinetic limit, 1 Hz | 0.43 %, 0.01° | `stage4/stage4_gate.md` | 3592829 |
| 9 | 4 | Slabs with fission against S_N, 1 and 3 kHz, largest bin error | 0.98 %, 0.61° (4/4) | `stage4/stage4_gate.md` | local |
| 10 | 4 | Same, 10 kHz, 60 replicas | two groups 0.47 %, 0.20° (pass); one group 0.22 %, 0.16° (**fails** \|z\| < 3, 3.37) | `stage4/stage4_gate.md` | local |
| 10a | 4 | Bin-size bias, one group, 10 kHz, Im at the source: 1 cm / 0.5 cm bins (60 replicas) | +0.633 ± 0.037 % / +0.197 ± 0.050 % | `stage4/stage4_log_highfreq_bins.md` | local |
| 10b | 4 | Same, 0.25 cm / 0.1 cm bins (240 replicas) | +0.017 ± 0.024 % / −0.004 ± 0.028 % | `stage4/stage4_log_highfreq_bins.md` | local |
| 11 | 4 | Change of the slab integral by fission, 1 / 3 / 10 kHz | 3.64 / 1.17 / 0.351 (one group); 5.14 / 1.57 / 0.459 (two groups); S_N | `stage4/stage4_gate.md` | local |
| 12 | 5 | Cancellation, infinite medium, largest error | 0.2 %, 0.11° (6/6) | `stage5/stage5_gate.md` | 3594120 |
| 13 | 5 | Generation ratio with cancellation, 100 Hz | 0.99232 against physical K 0.99241 | `stage5/stage5_gate.md` | 3594120 |
| 14 | 5 | FOM gain of cancellation, Im, 0.1 Hz (200 replicas) | 1.84 [1.43, 2.42], 95 % | `stage5/stage5_log_5d_rep200.md` | not recorded |
| 15 | 5 | FOM gain of cancellation, Im, 1 Hz (200 replicas) | 2.62 [1.97, 3.51], 95 % | `stage5/stage5_log_5d_rep200.md` | not recorded |
| 16 | 5 | FOM ratio of cancellation, Re, 1 Hz | 0.82 [0.63, 1.05], 95 % | `stage5/stage5_log_5d_rep200.md` | not recorded |

## Sources, adjoint, windows, vibration

| # | Stage | Quantity | Value | Source | Job |
|---|---|---|---|---|---|
| 17 | 6a | Sampled source against −G₀ε, largest error | 0.66 %, 0.37° | `stage6/stage6_gate.md` | 3596752 |
| 18 | 6c | CORTEX assembly, 1 Hz, thermal, against Abeille | −1.46 ± 2.5 %, +0.14° | `stage6/stage6_gate.md` | 3596962; Abeille 3596959 |
| 19 | 6c | Per-cell modulus ratio, 5–95 % range, thermal | −1.8 % to −1.2 % | `stage6/stage6_gate.md` | 3596962; 3596959 |
| 20 | 6c | Static flux, OpenMC against Abeille, median | 0.06 % | `stage6/stage6_gate.md` | 3596962 |
| 21 | 7a | Adjoint, infinite medium, largest error | 1.09 % (σ 0.9–1.3 %), 0.67° (10/10) | `stage7/stage7_gate.md` | 3600163 |
| 22 | 7b | Slab reciprocity, 1 Hz, forward/adjoint − 1 | −0.43 % (σ 0.29 % and 0.42 %), −0.02° | `stage7/stage7_log_7b_p80k.md` | 3602980 |
| 23 | 7b | Slab reciprocity, 100 Hz | +0.07 % (σ 0.70 % and 1.45 %), +0.52° | `stage7/stage7_gate.md` | 3600164 |
| 24 | 7c | Sampled absorber, forward/contraction − 1, at 1, 30, 100 Hz | −0.02, +0.35, +1.3 % (σ 0.8–0.9 %) | `stage7/stage7_gate.md` | 3600164 |
| 25 | 7 | Adjoint FOM over forward, N3 material | 0.04–0.11 | `stage7/stage7_gate.md` | 3599802 |
| 26 | N3c-a | Window FOM gain, 60 cm water, 1 kHz | 240 [133, 472], 95 % | `prep9b/n3c_gate.md` | 3606525 |
| 27 | N3c-a | Window FOM gain, 60 cm water, 10 kHz | 8600 [647, 1.4e5], 95 % | `prep9b/n3c_gate.md` | 3606525 |
| 28 | N3c-a | Windowed detector against S_N, 10 kHz | 0.18 %, 0.07° (σ 0.53 %) | `prep9b/n3c_gate.md` | 3606525 |
| 29 | 8a | Vibrating slab, n = 1 detector against S_N | within 0.05 %, σ 0.9 % | `stage8/stage8_gate.md` | 3609592 |
| 30 | 8a | Contraction against S_N, n = 1 | within 0.21 %, σ 0.18 % | `stage8/stage8_gate.md` | 3609592 |
| 31 | 8c | CORTEX pin, n = 1, upper half: OpenMC forward | 0.585j ± 0.137 | `stage8/stage8_gate.md` | 3612744 |
| 32 | 8c | Same, adjoint contraction | 0.737j ± 0.003 | `stage8/stage8_gate.md` | 3611332, 3611333 |
| 33 | 8c | Same, Abeille | 2.288j ± 0.203 (7.6σ from 32) | `stage8/stage8_gate.md` | 3607704 |
| 34 | 8c | Checks passed | 16/18, both misses against Abeille | `stage8/stage8_gate.md` | 3612744 |

## C5G7

| # | Stage | Quantity | Value | Source | Job |
|---|---|---|---|---|---|
| 35 | 9a | OpenMC k | 1.186489 ± 0.000022 | `stage9/stage9a_gate.md` | 3615390 |
| 36 | 9a | Relative noise, core sum, against FEMFFUSION SP3 | −0.8 % and −1.0 %, within 0.1° (σ 0.7 %) | `stage9/stage9a_gate.md` | 3615392, 3615393 |
| 37 | 9a | Cells, median amplitude ratio − 1 | −0.8 % and −1.0 % | `stage9/stage9a_gate.md` | 3615392, 3615393 |
| 38 | 9a | Checks passed | 12/15; three single cells at 3.6–3.8σ | `stage9/stage9a_gate.md` | 3615392, 3615393 |
| 39 | 9a | FEMFFUSION default operator, SP3, vacuum edge over interior | 0.76 (group 1), 0.81 (group 7) | `upstream/femffusion_report.md` | local |

## TRIGA

| # | Stage | Quantity | Value | Source | Job |
|---|---|---|---|---|---|
| 40 | 9b | k, constant-multiplicity library (used as `noise.keff`) | 1.001392 ± 0.000010 | `stage9/stage9b_gate.md` | 3642561 |
| 41 | 9b | OpenMC multiplicity double count | 9.2 ± 1.0 pcm | `stage9/stage9b_gate.md` | 3642561 |
| 42 | 9b | Corrected gate, checks passed | 46/49 (first gate also 46/49) | `stage9/stage9b_gate.md` | 3648954 |
| 43 | 9b | Adjoint gap as a reactivity | +3.8 ± 3.6 pcm (first gate −11.5 ± 3.7) | `stage9/stage9b_gate.md` | 3648954 |
| 44 | 9b | Reciprocity at arc0, 0.1–100 Hz, largest difference | 3.1 %, 1.09° (30 Hz); 1.1 %, 0.37° elsewhere | `stage9/stage9b_gate.md` | 3648954 |
| 45 | 9b | 30 Hz, arc0, fresh runs, η = 3: phase | +0.03 ± 0.23° | `stage9/stage9b_gate.md` | 3661879, 3674746, 3676490 |
| 46 | 9b | Same, amplitude | −1.06 ± 0.48 % | `stage9/stage9b_gate.md` | 3661879, 3674746, 3676490 |
| 47 | N5 | δF/F₀ against G₀ δρ, pinned k: δρ | −32.07 ± 0.05 pcm, χ² 97.7 / 13 | `prep9b/n5_log.md` | 3648954, 3661879, 3674746, 3676490 |
| 48 | N5 | Same, largest difference, 0.1–100 Hz | 1.4 %, 0.75° | `prep9b/n5_log.md` | as 47 |
| 49 | N5 | Same, amplitude tilt (unexplained) | −0.57 ± 0.18 % per decade | `prep9b/n5_log.md` | as 47 |
| 50 | N5 | Same fit with the physical β: χ² | 1197 / 13 | `prep9b/n5_log.md` | as 47 |
| 51 | 9b | Pool lag behind the core, arc0 (55.8 cm), 100 Hz | −26.21 ± 0.16° | `stage9/stage9b_log_pool_lag.md` | 3648954 |
| 52 | 9b | Same, arc5 (80.8 cm) | −16.3 ± 2.5° | `stage9/stage9b_log_pool_lag.md` | 3648954 |
| 53 | 9b | Implied delay at 30 Hz, arc0 and arc5 | 0.793 ± 0.003 ms and 0.48 ± 0.03 ms | `stage9/stage9b_log_pool_lag.md` | 3648954, 3661879, 3674746, 3676490 |
| 54 | N5 | Transposed materials with second-moment radius ≥ 1 | 181 of 185; fuel 1.79–1.90 | `prep9b/n5_log_second_moment.md` | local |
| 55 | 9b | Node-hours to 1 % at 1 Hz, adjoint: arc0, arc3, arc5 | 5.3 ± 1.7, 24 ± 8, 153 ± 50 | `stage9/stage9b_log_cost.md` | 3648954 |
| 55a | 9b | Adjoint without windows, arc0 and arc3 at 1 Hz, mean over the windowed result | 5.6e-4 and 2.6e-5 (−132σ, −38σ); 10⁷ histories | `stage9/stage9b_log_cost.md` | 3690531 |
| 55b | 9b | Adjoint with windows, η = 3 against η = 1, node-hours at 1 Hz, arc0 | 4.5 ± 1.4 against 5.3 ± 1.7 | `stage9/stage9b_log_cost.md` | 3690531, 3648954 |
| 56 | 9b | Same, forward | 0.68 ± 0.22, 1.7 ± 0.6, 2.7 ± 0.9 | `stage9/stage9b_log_cost.md` | 3648954 |

## Windows with cancellation (70-group slab, 16 replicas)

| # | Stage | Quantity | Value | Source | Job |
|---|---|---|---|---|---|
| 57 | 9b, round 9 | Bias, 5 cm bins | +25.5 ± 4.1 % | `stage9/windows_x_cancellation.md` | local |
| 58 | 9b, round 9 | Bias, 2.5 cm bins | +6.2 ± 3.8 % | same | local |
| 59 | 9b, round 9 | Bias, 1 cm bins | +1.7 ± 3.3 % | same | local |
| 60 | 9b, round 9 | Windows alone | +0.7 ± 3.6 % | same | local |
| 61 | 9b, round 9 | Cancellation alone | +5.4 ± 3.9 % | same | local |

## Quote with care

- **Not established:** the cause of the G₀ tilt (49), the cause of the pool
  lag (51–53), the h² law and the mechanism behind 57–59, and the cause of
  Abeille's excess (33).
- **The high-frequency gate did not pass** (5/6): row 10, one group. The
  follow-up (10a, 10b) points to chance, but the gate result stands. Quote
  the sizes of the errors, not "passed".
- **No job number on file** for 2 and 14–16. For 14–16 `stage5_gate.md`
  gives the commit, 484a26d0d.
- **7c, scattering case** is left out: the forward estimate had no power
  (σ 40–155 %).
