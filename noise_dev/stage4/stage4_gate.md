# Stage 4 gate record

Gate (design doc Stage 4, with the STD-C amendment of 2026-11-18 for
correlated mesh tallies): STD-C on mesh cells where |dphi| > 10 % of its
maximum for 4a (0.1, 1, 10, 100 Hz) and 4b (1, 10 Hz); 4c amplitude within
2 % and phase within 1 deg; OpenMC k consistent with the S_N k.

## Gate run

TACC LS6 job 3592829, commit a2e0a4b80, 20 replicas x 20000 particles x 20
batches, seeds 1 + 7919 r. Log: `stage4_log_4a_4b_4c_ksens.md`.
**9/9 gate checks passed.**

| Case | max bin \|z\| | max amp err | max phase err | integral z (Re, Im) | Hotelling k, p |
|---|---|---|---|---|---|
| 4a 0.1 Hz | 1.13 | 0.56 % | 0.15 deg | -0.97, -0.71 | 5, 0.66 |
| 4a 1 Hz | 1.52 | 0.92 % | 0.05 deg | -0.87, +0.00 | 4, 0.19 |
| 4a 10 Hz | 1.53 | 0.58 % | 0.21 deg | +0.41, -1.32 | 5, 0.42 |
| 4a 100 Hz (eta 3) | 2.86 | 1.34 % | 0.27 deg | +0.31, +1.07 | 10, 0.10 |
| 4b 1 Hz | 1.25 | 0.52 % | 0.05 deg | -1.18, +1.13 | 2, 0.35 |
| 4b 10 Hz | 1.14 | 0.23 % | 0.13 deg | +0.19, -1.10 | 2, 0.50 |

- 4c point-kinetic limit: G0_dyn = 152.73 - 8.59i vs G0 = 153.39 - 8.60i,
  amplitude 0.43 %, phase 0.01 deg.
- k: 4a OpenMC 0.999998 +- 0.000019 vs S_N 1.00000406 (z = -0.30); 4b
  OpenMC 0.998087 +- 0.000101 vs S_N 0.99819815 (z = -1.10).
- k sensitivity (4a, 0.1 Hz, k_SN +- 2 sigma_k, 5 replicas each): mean
  |dphi|/ref 0.9960 both ways, phase shift -0.14 / +0.06 deg.
- Pooled raw z over all 580 entries: mean -0.30, std 0.96.

## Follow-ups run alongside (commit 778cb3b53, logged with the old STD
## labels; re-scored here with STD-C)

- 4a 100 Hz, 4x particles (80000), fresh seeds 100001 + 7919 r (job
  3592817, `stage4_log_4a_p80k_100Hz.md`): max |z| 1.46, amplitude 0.35 %,
  phase 0.22 deg, integral z +0.82 / +0.94, Hotelling k = 9, p = 0.79. The
  smooth +2 % (Re) trend toward the right boundary in the gate run falls to
  +0.5 % with half the sigma, so it was a correlated fluctuation, not a
  bias. The S_N reference changes by < 2e-4 on refining to 960 cells or
  S128.
- 4b rerun with the corrected reference normalisation (job 3592818,
  `stage4_log_4b_fixed.md`): identical numbers to the gate run.

## Fixes made during this stage

- 4a at 100 Hz uses eta = 3: eta = 1 gives K~cb = 1.0053 and the growth
  guard fired (TACC job 3589519).
- 4b reference: removed a wrong factor 5 (OpenMC/ref was 0.200 in every
  bin).
- Gate statistic: STD-C (design doc amendment), because mesh bins have
  replica correlation 0.9-1.0 and the raw z-histogram test fails for
  unbiased results.

Stage 4: PASSED.

## High-frequency limit with fission (2026-12-14, brief R1)

Gate: design doc, Stage 4, amendment 2026-12-14, committed (8701d4f95)
before the runs. Local, 12 threads; η = 5; cancellation on 0.25 cm bins;
20 replicas × 20 batches × 20000 particles, seed 970001. Log:
`stage4_log_highfreq.md`; pilots: `stage4_log_highfreq_*.md`.

**Gate run: 4/6.**

| Case | bins \|z\| ≥ 3 | max \|z\| | max amp err | max phase err | integral z (Re, Im) | Hotelling p | result |
|---|---|---|---|---|---|---|---|
| hf1 1 kHz | 0 / 46 | 2.89 | 0.57 % | 0.61° | −2.40, −0.05 | 0.75 | pass |
| hf1 3 kHz | 0 / 26 | 1.40 | 0.26 % | 0.28° | −0.50, −0.36 | 0.98 | pass |
| hf1 10 kHz | 1 / 14 | 3.29 | 0.74 % | 0.35° | +1.50, −0.05 | 0.33 | **fail** |
| hf2 1 kHz | 2 / 272 | 4.45 | 0.42 % | 0.30° | −0.85, +0.07 | 1.00 | pass |
| hf2 3 kHz | 0 / 160 | 2.64 | 0.98 % | 0.48° | −0.23, −1.09 | 0.99 | pass |
| hf2 10 kHz | 2 / 100 | 3.96 | 0.79 % | 0.33° | −1.14, −0.87 | 0.98 | **fail** |

- **Both failures are in the \|z\| < 3 clause only.** Amplitude, phase,
  integral, Hotelling and the reference pass. By the rule in the amendment
  each is rerun once, with 60 replicas and seed 980001, and that result
  stands.
- **The fission effect falls as 1/ω** (logged). Fission changes the slab
  integral of the source group by 3.64, 1.17 and 0.351 (hf1) and 5.14, 1.57
  and 0.459 (hf2) at 1, 3 and 10 kHz, relative to no fission. It is still
  35–46 % at 10 kHz, so these runs approach the non-multiplying limit but do
  not reach it.

**Rerun:** running when this entry was written.

**Rerun result (60 replicas, seed 980001; `stage4_log_highfreq_rerun.md`):
hf2 passes, hf1 fails. The gate ends at 5/6, not passed.**

| Case | bins \|z\| ≥ 3 | max \|z\| | max amp err | max phase err | integral z (Re, Im) | Hotelling p | result |
|---|---|---|---|---|---|---|---|
| hf1 10 kHz | 1 / 14 | 3.37 | 0.22 % | 0.16° | −0.05, +1.83 | 0.035 | **fail** |
| hf2 10 kHz | 0 / 100 | 2.28 | 0.47 % | 0.20° | +1.74, −1.18 | 1.00 | pass |

*The hf1 miss, examined after the fact* (`highfreq_hf1_diag.py`; this does
not change the result):
- **Not the reference.** The gate's S_N is within 0.042 % and 0.021° of
  32 cells/cm with S128, and z against that is still 3.17.
- **Different bins in the two runs.** The gate run missed at 17.5 cm (Re),
  the rerun at 15.5 cm (Im).
- **But the pooled runs point at the source.** With all 80 replicas, Im at
  14.5 and 15.5 cm is +3.4σ and +3.3σ, the same sign in both runs. The size
  is at most about 0.2 % and 0.05°.
- **So a small real bias is possible.** A leftover of the cancellation-bin
  bias (1.3° with 1 cm bins) would look like this.

**Bin-size test, planned before running it.** hf1 at 10 kHz, fresh seeds:
1 cm and 0.5 cm bins with 60 replicas (seeds 1000001, 1100001), 0.25 cm and
0.1 cm with 240 (1200001, 1300001). Statistic: the deviation from S_N (32
cells/cm, S128), summed over Im at 14.5 and 15.5 cm, divided by its σ.
- Bin-size bias predicts a deviation at 0.25 cm of the same sign (+) at 3σ
  or more, and none (below 2σ) at 0.1 cm.
- Chance predicts below 2σ at both.
- At 3σ or more at 0.1 cm, the cause is something else.
- Anything in between is undecided. No outcome changes the gate result.

*Added with the 1 cm and 0.5 cm results in, before those at 0.25 and 0.1 cm*
(`highfreq_bins.py`). The statistic is +0.633 ± 0.037 % of the reference at
1 cm (17σ) and +0.197 ± 0.050 % at 0.5 cm (4σ).
- Scaled to 0.25 cm, h² gives +0.040 % and h gives +0.151 %. The two points
  alone prefer h² (χ² 0.6 against 5.0, 1 degree of freedom).
- **The plan above overlooked the power of the test.** With 240 replicas σ
  is about 0.025 %, so an h² bias would be only about 1.6σ at 0.25 cm. "Below
  2σ at both" therefore does not exclude it, and must not be read as chance.

**Result at 0.25 cm (240 replicas, seed 1200001): no deviation,
+0.017 ± 0.024 % (0.7σ).** The worst gated bin is 2.36σ, and the case passes
STD-C (`stage4_log_highfreq_bins4.md`).
- The plan's bin-size prediction, 3σ or more at 0.25 cm, did not come true.
- It excludes a bias proportional to h (+0.151 %, 5.6σ away). One
  proportional to h² (+0.040 %, 1σ away) remains possible.
- The two earlier runs gave +0.130 ± 0.059 % and +0.159 ± 0.044 %, pooled
  about 3σ above this one. They suggested the test, so they are not
  independent evidence.

**0.1 cm:** stopped by a 5000 s limit after 115 of 240 replicas, because
other jobs were using the machine. The remaining 125 are run with the model
files and seeds already written (`highfreq_finish.py`), without looking at
the part that is done.

**Result at 0.1 cm (240 replicas, seed 1300001): no deviation,
−0.004 ± 0.028 % (−0.15σ).** The worst gated bin is 1.59σ, and the case passes
STD-C with 0.10 % and 0.04° at most (`stage4_log_highfreq_bins.md`).
- Replicas 115–239 ran after the roulette change (c3f0500d6), which does
  not touch noise mode. A replica rerun with the new build matched its
  stored result to 1.8e-15, inside the 3.4e-15 between two runs of one
  build.

**Conclusion of the bin-size test.**
- The outcome is the one the plan assigned to chance: below 2σ at both
  0.25 cm and 0.1 cm.
- **The hf1 10 kHz misses are most likely chance.** The two earlier
  0.25 cm runs are about 3σ above the fresh one, but they were the ones that
  prompted the test.
- **A small bin-size residual is not excluded.** As noted before the
  results, the test cannot see the +0.04 % that h² scaling predicts at
  0.25 cm. Its 2σ bound is 0.065 % at 0.25 cm and 0.06 % at 0.1 cm, well
  inside the 2 % tolerance.
- **The bin-size bias at coarse bins is real:** +0.63 % (17σ) at 1 cm and
  +0.20 % (4σ) at 0.5 cm in this statistic, up to 1.3° in phase at 1 cm.
- **None of this changes the gate.** R1 stays at 5/6, not passed: it fails
  by the criterion fixed in advance, and the follow-up does not overturn
  that.
