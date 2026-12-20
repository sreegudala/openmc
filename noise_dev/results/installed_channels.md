# R11: what the installed channels could see as noise detectors (v1)

Brief `briefs/noise_brief_12_18_26.md`, R11 (proposal task 4.3b),
2026-12-20. Plan and amendments: `stage9/r11_plan.md`. Tables:
[installed_channels_data.md](installed_channels_data.md)
(`stage9/r11_report.py`); item 1 in `stage9/r11_log.md`
(`stage9/r11_analyze.py`); controls in `stage9/r11_controls.md`.

**Everything here is v1**: the current layout model and the N5 library.
The facility-confirmed geometry (v2) changes az90's static response by
−43 %, so the analysis is to be repeated on v2. The channels are proxies
at r = 55.84 cm, z = 0, with a 1/v response: az130 (NM-1000), az90
(NPP-1000; the real chamber is raised) and az270 (NP-1000). The extra
channel is E-11 (in-core He-3 counter in its canister), chosen from the
static rows (`stage9/r11_channel_choice.md`).

**Runs.** Adjoint noise rows G(ω) on the 570 fuel segments at 1, 10, 30
and 100 Hz: η = 3, CADIS windows, no cancellation, `noise.keff` 1.001392,
20 replicas × 100 batches × 10⁴ each. LS6 arrays 3692270 (tasks 1–6),
3692726 and 3692846: 19 tasks, all exit 0, about 70 node-hours including
the first pilot's det0. The fission-free controls reproduce
ce_mg_triga's static rows within 0.15–0.4 % in sum and 0.1° in angle.

## Summary

1. **The rows are dominated by the core-wide mode up to 100 Hz.** The
   response to the core-wide source is 160–180 times the fission-free one
   at 1 Hz and still 35–38 times at 100 Hz. Each noise row stays 41–48°
   from its static row at every frequency (it moves by 0.5–1.0° towards
   it at 100 Hz). The rows do change above the break: at 100 Hz they are
   5.5–6.6° from their own 1 Hz rows (1.6–1.8° at 30 Hz, 0.5° at 10 Hz).
2. **One localized source is separated well, by amplitude at every
   frequency and by phase above the break.** For a source in a single
   fuel element, the ratio of opposite channels differs from the
   core-wide value by more than the 2 % amplitude error in 94–100 of 114
   elements at every frequency. The phase difference exceeds 3° in no
   element at 1 Hz, about 30 at 10 Hz, about 77 at 30 Hz and about 100
   at 100 Hz (exceeds 1° in 13–22, 75–81, 101–102, 109). Phase is the
   robust part: it does not depend on the channels' absolute
   calibration, and v2 shows the amplitude model can be off by much more
   than 2 %.
3. **A distributed source is not resolved.** With ce_mg_triga's source
   prior (a fission-like distribution with smooth 15 % variations) and
   2 % / 1° or 3° model error, the three channels determine one
   direction, the overall scale, at every frequency and jointly over
   1–100 Hz, against three for the static rows. With the source's own
   amplitude and phase unknown, as in a cross-spectral measurement, they
   determine none (static: two). E-11 adds no direction below 100 Hz.
   The second eigenvalue grows with frequency (0.02 at 1 Hz to 0.41 at
   100 Hz, installed, 1°; 0.62 with E-11) and reaches the threshold only
   by extrapolation, at about 150–250 Hz for 1° (several hundred hertz
   for 3°). That extrapolation is not a computed result.
4. **For an upgrade:** record at ≥ 200 Hz (twice the highest frequency
   computed), because the phase separation of a localized source grows
   steadily to 100 Hz (item 2), and the 10 Hz logging sees none of it. By
   the brief's count no frequency up to 100 Hz adds a direction, so the
   count gives no sampling rate; if the extrapolation holds, the first
   added direction needs data near 200 Hz, i.e. sampling at ≥ 400–500 Hz.
   An in-core channel (E-11) adds a static direction but no noise
   direction up to 100 Hz.

## Item 1: rows against the static G

Angle in the prior metric between each noise row and the channel's static
row (`stage9/r11_log.md`; bootstrap sd 0.02–0.14°, noise floor ≤ 0.23°),
and between each row and its 1 Hz row:

| Channel | to static, 1 Hz | 10 Hz | 30 Hz | 100 Hz | to 1 Hz row, 30 Hz | 100 Hz | \|G q0\| / static, 1 / 100 Hz |
|---|---|---|---|---|---|---|---|
| az130 | 41.71 | 41.68 | 41.61 | 41.20 | 1.59 | 5.48 ± 0.17 | 172 / 35.4 |
| az90 | 44.11 | 44.08 | 44.02 | 43.48 | 1.74 | 6.09 ± 0.13 | 170 / 35.7 |
| az270 | 47.62 | 47.59 | 47.56 | 46.87 | 1.84 | 6.57 ± 0.16 | 183 / 37.6 |
| E-11 | 42.16 | 42.15 | 42.05 | 41.19 | 1.76 | 5.73 ± 0.09 | 157 / 36.1 |

The rows change above the break, but the change is small next to the
static/noise difference, because the point-kinetic part still dominates
at 100 Hz. Between channels, the noise rows are 1.0–3.0° apart at 1 Hz
and 4.5–13° apart at 100 Hz (static: 28–71°). The plan expected the angle
to the static row to shrink above the break and the angle to the 1 Hz row
to grow: the second happened, the first only by 0.5–1.0°.

The phase of the response to the core-wide source is −6° at 1 Hz, −23 to
−25° at 10 Hz and −51 to −56° at 30 Hz for all four channels. At 100 Hz
the pool channels are at −86 to −91° and E-11 at −69°: the pool channels
lag the in-core one by 17–22°, consistent with R2's pool lag (−16 to −26°
at 100 Hz).

## Item 2: opposite channels

The source is the brief's χᵀδS, a fission-spectrum source of varying
strength in one element (G summed over the element's five segments). The
maps show the phase and amplitude of G_i/G_j relative to the core-wide
source. Monte Carlo sd of the phase per element: 0.02–0.04° up to 10 Hz,
0.1° at 30 Hz, 0.55° at 100 Hz, so the 100 Hz rows needed no top-up.

| Pair | f (Hz) | dφ range (deg) | elements > 1° | > 3° | amplitude ratio | elements beyond 2 % |
|---|---|---|---|---|---|---|
| az270–az90 | 1 | −1.8 to +2.2 | 22 | 0 | 0.73–1.50 | 96 |
| | 10 | −7.2 to +8.7 | 81 | 33 | 0.72–1.51 | 98 |
| | 30 | −20.9 to +24.6 | 101 | 78 | 0.69–1.61 | 97 |
| | 100 | −57.7 to +65.8 | 109 | 101 | 0.49–2.49 | 100 |
| az270–az130 | 1 | −1.5 to +2.1 | 13 | 0 | 0.77–1.49 | 94 |
| | 10 | −6.1 to +8.4 | 75 | 30 | 0.76–1.49 | 94 |
| | 30 | −17.7 to +23.9 | 102 | 76 | 0.73–1.59 | 95 |
| | 100 | −51.4 to +63.7 | 109 | 100 | 0.56–2.44 | 94 |

**Where.** The phase separates sources along the axis between the two
channels: positive towards az270, negative towards the other channel,
strongest in the outer G ring (mean +6.6 to +6.9° at 100 Hz) and weakest
in a band through the core centre perpendicular to that axis, where the
two channels see a source alike. At 1 Hz the elements above 1° are in
the G and F rings (one in E). At 30 Hz most elements of the D–G rings
exceed 3°, and few of the inner B and C rings do (0 of 6 and 3 of 11 for
az270–az90); at 100 Hz nearly all do. Per-ring numbers are in the
tables.

![az270/az90](../figures/r11_map_az270_az90.png)
![az270/az130](../figures/r11_map_az270_az130.png)

## Item 3: shim rod 2 vibration

Not done. The Stage 8 contraction needs the rod's cross-section
gradients in this model, which the layout model does not carry, so it is
not cheap.

## Item 4: identifiability per frequency

Data y = G(ω) q for a real source shape q with ce_mg_triga's step4d
prior; each channel gives Re and Im. Model error 2 % in amplitude along
G_i q0 and 1° or 3° in phase across it, independent between channels and
frequencies, plus the rows' Monte Carlo covariance; no counting noise.
Directions = eigenvalues of the whitened Hessian above 1 (singular values
are their square roots). Case A counts as the static analysis does. Case B
also leaves the source's amplitude and phase free at each frequency.

| Channels | case | static | 1 Hz | 10 Hz | 30 Hz | 100 Hz | joint 1–100 Hz |
|---|---|---|---|---|---|---|---|
| installed | A | 3 | 1 | 1 | 1 | 1 | 1 |
| installed | B | 2 | 0 | 0 | 0 | 0 | 0 |
| + E-11 | A | 4 | 1 | 1 | 1 | 1 | 1 (bootstrap 1–2 at 1°) |
| + E-11 | B | 3 | 0 | 0 | 0 | 0 | 0 (bootstrap 0–1 at 1°) |

The same counts hold at 1° and 3°. Largest eigenvalues below threshold
(1°): installed 0.021, 0.035, 0.088, 0.41 ± 0.06 at 1, 10, 30, 100 Hz;
with E-11 0.032, 0.048, 0.11, 0.62 ± 0.07. The first eigenvalue in case A
(26–66) is the overall scale.

![eigenvalues](../figures/r11_eigenvalues.png)

**Why items 2 and 4 differ.** Item 2 asks whether one localized source
can be told from a core-wide one: a few unknowns, and the opposite
channels' ratio removes the source strength. Item 4 asks how many shape
parameters of a distributed, fission-like source the data fix. Under
that prior any smooth change of the source moves the core-wide mode,
which every channel sees alike, and the local part is only 1/35 of the
signal at 100 Hz, about 3 %, near the model error. The answer to Aim 4's
question therefore depends on the source model. For a localized noise
source (an oscillating absorber, a vibrating component), the out-of-core
spectra carry location information, and above the break the phase adds
it in a form independent of calibration. For a distributed source,
nothing beyond the scale is determined below about 200 Hz.

## Item 5: what an upgrade should add

- **Sampling rate.** By the brief's rule (twice the highest frequency
  that adds a direction), no frequency up to 100 Hz adds one, so the
  count does not set a rate. The localized-source phase separation grows
  through 100 Hz, so record at ≥ 200 Hz to keep it. If the extrapolated
  crossing near 150–250 Hz holds, a distributed-source direction needs
  ≥ 400–500 Hz. A run at 300 Hz for the three channels would settle it.
- **One more channel.** E-11 (in-core) adds a direction to the static
  problem (4 against 3) but none to the noise problem up to 100 Hz. Its
  second eigenvalue is 1.5 times the installed channels' at 100 Hz, so
  it brings the crossing down to about 140 Hz by the same extrapolation.

## Line for the proposal (proposal_changes.md style)

| Section | Old (quoted) | New | Reason |
|---|---|---|---|
| Aim 4, task 4.3b | (installed channels as noise detectors) | "Computed for the v1 model: the facility's three power channels, recorded at full bandwidth, would separate a localized noise source from a core-wide one in 94–100 of 114 fuel elements by amplitude ratio at any frequency, and in 30, 77 and 100 elements by phase (beyond a 3° model error) at 10, 30 and 100 Hz. A distributed source is not resolved below about 200 Hz: up to 100 Hz the channels fix only its overall scale, because the core-wide mode is still 35 times the local response at 100 Hz. An upgrade should record at 200 Hz or more; an in-core channel adds no noise direction up to 100 Hz. To be repeated on the v2 geometry." | noise branch R11, `results/installed_channels.md` |
