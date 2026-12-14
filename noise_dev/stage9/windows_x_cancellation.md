# Noise weight windows and weight cancellation (brief R7, 2026-12-14)

A summary of `stage9b_gate.md`, rounds 5–9, which hold the full record.

## Rule

Do not combine noise weight windows with weight cancellation unless the
cancellation bins are much smaller than the distance over which the windows
change the weight. Where they must be combined, check the configuration with
a windows-alone run.

Each technique alone agrees with the analog game. Together they make the
fission-generation game multiply too much, by the same factor in the detector
and in fission, so nothing in the output looks wrong.

## Evidence

**TRIGA, prescribed forward, 1 Hz.** Windows with cancellation on mesh A gave
+47.9 % at 10⁴ particles per batch, on mesh B (half the bin size) +2.4 %, and
on a mesh nested in the window cells +37.8 ± 0.6 %. Windows alone gave −0.4 %.

**70-group slab** (`slab70_repro.py`: real TRIGA fuel and water, 5 cm
windows; 16 replicas × 10 × 2000; against analog):

| run | detector |
|---|---|
| windows, no cancellation | +0.7 ± 3.6 % |
| cancellation, no windows | +5.4 ± 3.9 % |
| windows + cancellation, 1 cm bins | +1.7 ± 3.3 % |
| windows + cancellation, 2.5 cm bins | +6.2 ± 3.8 % |
| windows + cancellation, 5 cm bins | +25.5 ± 4.1 % |
| windows + cancellation, 10 cm bins | diverged |

Not the cause: row-varying multiplicity (+17.7 ± 4.6 % without it), angular
scatter (+15.5 ± 3.6 % with isotropic scatter), delayed neutrons (+112 ± 13 %
without them, because that game runs 2.3 times more generations). Two-group
slabs with 2 cm bins showed no bias (+0.4 ± 2.1 %).

## Scaling

The error per generation ε is amplified by the number of generations N:
response × 1/(1 − εN).

- ε = (3.1 ± 0.5)·10⁻⁴ at 5 cm, (9.0 ± 5.5)·10⁻⁵ at 2.5 cm and (2.6 ± 5)·10⁻⁵
  at 1 cm.
- This fits ε ∝ h² (χ² about 0.1) better than ε ∝ h (about 1.8). **The
  evidence for h² over h is weak,** about 1.2σ. It is the order the mechanism
  below predicts.
- With ε ≈ 1.2·10⁻⁵ h² (h in cm), εN < 1 % needs h < 1.1 cm at N = 650. The
  constant belongs to this slab's windows (weight × 1.4 per 5 cm) and must be
  found again for any other configuration.

## Mechanism: inferred, not tested directly

A window sets a particle's weight from the cell it came through. Inside a
cancellation bin, particles arriving from the source side carry larger
weights and sit nearer the less important face. Averaging keeps Σw in the bin
but not Σw·I, with I the importance, so it moves weight toward the more
important side. The error is the weight gradient times the importance
gradient, second order in the bin size.

It is consistent with every run above: windows or cancellation alone are
clean, smaller bins remove the bias, nesting does not. The direct test, the
correlation of weight with importance inside the bins, was not done: the code
does not write the fission bank per generation, so it needs a new diagnostic
output. One open point is why the two-group slab's ε is so small (< 5·10⁻⁵).

## In the code

- Combining the two prints a warning at start-up (`src/noise.cpp`;
  `test_noise_cancellation_with_windows_warns`). It does not stop the run.
- `cancellation_windowed` divides by the window centre before averaging. It
  cannot fix this: the centre is constant inside a window cell, where the
  correlation lies. It is experimental and off by default.
- The 9b gate rerun uses cancellation only in the forward runs and windows
  only in the adjoints, so it is not affected.

## A separate limit

Cancellation bins must also resolve the noise itself, with or without
windows: at 10 kHz in a one-group slab, 1 cm bins shifted the phase by up to
1.3° (`stage4/stage4_log_highfreq_pilotc1.md`).
