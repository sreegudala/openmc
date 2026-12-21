# R11: what the installed channels could see as noise detectors (v1)

Brief `briefs/noise_brief_12_18_26.md`, R11 (proposal task 4.3b),
2026-12-20; 300 Hz added 2026-12-21. Plan and amendments:
`stage9/r11_plan.md`. Tables:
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
and 100 Hz, and at 300 Hz for the three installed channels: CADIS
windows, no cancellation, `noise.keff` 1.001392, 20 replicas × 100
batches × 10⁴ each. η = 3 up to 100 Hz and η = 10 at 300 Hz, where η = 3
and 5 diverge (`stage9/r11_plan.md`). LS6 arrays 3692270 (tasks 1–6),
3692726, 3692846 (19 tasks, about 70 node-hours including the first
pilot's det0) and 3699367 (4 tasks, about 27 node-hours), all exit 0. The
fission-free controls reproduce ce_mg_triga's static rows within
0.15–0.4 % in sum and 0.1° in angle. az90 at 100 Hz gives the same row at
η = 10 as at η = 3 (angle 0.20 ± 0.11°, response ratio 1.006 ± 0.023).

**Correction (2026-12-21).** The first version (2026-12-20) said that no
frequency up to 100 Hz adds a direction for a distributed source, with or
without E-11, and that the 100 Hz rows needed no top-up. Both ignored how
much the rows' own Monte Carlo error, which is counted as model error,
lowers the item 4 eigenvalues. Without it the installed channels stay at
one direction at 100 Hz (second eigenvalue 0.83, not 0.41), but with E-11
the second reaches 1.10 at 1°. The top-up statement holds for item 2 only.

## Summary

1. **The core-wide mode dominates the rows up to 100 Hz and fades by
   300 Hz.** The response to the core-wide source is 160–180 times the
   fission-free one at 1 Hz, 35–38 times at 100 Hz and 8–9 times at
   300 Hz. The rows leave their own 1 Hz shape above the break (0.5° at
   10 Hz, 1.6–1.8° at 30 Hz, 5.5–6.6° at 100 Hz, 16–19° at 300 Hz) and
   move towards the static row (41–48° from it up to 100 Hz, 38–43° at
   300 Hz).
2. **One localized source is separated well, by amplitude at every
   frequency and by phase above the break.** For a source in a single
   fuel element, the ratio of opposite channels differs from the
   core-wide value by more than the 2 % amplitude error in 94–103 of 114
   elements at every frequency. The phase difference exceeds 3° in no
   element at 1 Hz, about 30 at 10 Hz, 77 at 30 Hz, 100 at 100 Hz and 107
   at 300 Hz. Phase is the robust part: it does not depend on the
   channels' absolute calibration, and v2 shows the amplitude model can
   be off by much more than 2 %.
3. **A distributed source is resolved beyond its scale only above about
   100 Hz.** With ce_mg_triga's source prior and 2 % / 1° model error,
   the installed channels determine one direction (the overall scale) up
   to 100 Hz and a second at 300 Hz (eigenvalue 2.0 ± 0.6; 6.3 ± 0.2 with
   converged rows). At 3° the second direction at 300 Hz appears only
   with converged rows (1.7 ± 0.1; 0.76 ± 0.16 as run). The static rows
   give three. With the source's own amplitude and phase unknown, as in a
   cross-spectral measurement, the scale is lost and the counts are one
   lower. E-11 brings the second direction down to about 100 Hz at 1°
   (1.10 ± 0.02, converged rows).
4. **For an upgrade:** by the brief's rule, sample at ≥ 600 Hz, twice the
   highest frequency computed that adds a direction. Nothing above 300 Hz
   was computed. The channels' phase models must be good to about 1° for
   this; at 3° the gain is marginal. For a localized source, ≥ 200 Hz
   already gives phase separation in 100 of 114 elements.

## Item 1: rows against the static G

Angle in the prior metric between each noise row and the channel's static
row (`stage9/r11_log.md`; bootstrap sd 0.02–0.14° and noise floor ≤ 0.23°
up to 100 Hz, 0.5–0.6° and 0.7–1.3° at 300 Hz),
and between each row and its 1 Hz row:

| Channel | to static, 1 Hz | 10 Hz | 30 Hz | 100 Hz | 300 Hz | to 1 Hz row, 30 Hz | 100 Hz | 300 Hz | \|G q0\| / static, 1 / 100 / 300 Hz |
|---|---|---|---|---|---|---|---|---|---|
| az130 | 41.71 | 41.68 | 41.61 | 41.20 | 38.3 | 1.59 | 5.48 ± 0.17 | 16.0 ± 0.6 | 172 / 35.4 / 7.9 |
| az90 | 44.11 | 44.08 | 44.02 | 43.48 | 39.9 | 1.74 | 6.09 ± 0.13 | 18.2 ± 0.5 | 170 / 35.7 / 8.4 |
| az270 | 47.62 | 47.59 | 47.56 | 46.87 | 42.8 | 1.84 | 6.57 ± 0.16 | 18.7 ± 0.6 | 183 / 37.6 / 8.6 |
| E-11 | 42.16 | 42.15 | 42.05 | 41.19 | not run | 1.76 | 5.73 ± 0.09 | not run | 157 / 36.1 / – |

The rows change above the break. Up to 100 Hz the change is small next to
the static/noise difference, because the point-kinetic part still
dominates; at 300 Hz it is not. Between channels, the noise rows are
1.0–3.0° apart at 1 Hz, 4.5–13° at 100 Hz and, for the installed channels,
14–36° at 300 Hz (static: 28–71°). The plan expected the angle to the
static row to shrink above the break and the angle to the 1 Hz row to
grow: both happen, the first by 0.5–1.0° at 100 Hz and 3.5–4.8° at 300 Hz.

The phase of the response to the core-wide source is −6° at 1 Hz, −23 to
−25° at 10 Hz and −51 to −56° at 30 Hz for all four channels. At 100 Hz
the pool channels are at −86 to −91° and E-11 at −69°: the pool channels
lag the in-core one by 17–22°, consistent with R2's pool lag (−16 to −26°
at 100 Hz). At 300 Hz the installed channels are at −102 to −112°.

## Item 2: opposite channels

The source is the brief's χᵀδS, a fission-spectrum source of varying
strength in one element (G summed over the element's five segments). The
maps show the phase and amplitude of G_i/G_j relative to the core-wide
source. Monte Carlo sd of the phase per element: 0.02–0.04° up to 10 Hz,
0.1° at 30 Hz, 0.55° at 100 Hz, about 2° at 300 Hz.

| Pair | f (Hz) | dφ range (deg) | elements > 1° | > 3° | amplitude ratio | elements beyond 2 % |
|---|---|---|---|---|---|---|
| az270–az90 | 1 | −1.8 to +2.2 | 22 | 0 | 0.73–1.50 | 96 |
| | 10 | −7.2 to +8.7 | 81 | 33 | 0.72–1.51 | 98 |
| | 30 | −20.9 to +24.6 | 101 | 78 | 0.69–1.61 | 97 |
| | 100 | −57.7 to +65.8 | 109 | 101 | 0.49–2.49 | 100 |
| | 300 | −107.8 to +115.0 | 109 | 108 | 0.17–7.44 | 103 |
| az270–az130 | 1 | −1.5 to +2.1 | 13 | 0 | 0.77–1.49 | 94 |
| | 10 | −6.1 to +8.4 | 75 | 30 | 0.76–1.49 | 94 |
| | 30 | −17.7 to +23.9 | 102 | 76 | 0.73–1.59 | 95 |
| | 100 | −51.4 to +63.7 | 109 | 100 | 0.56–2.44 | 94 |
| | 300 | −96.9 to +110.5 | 107 | 106 | 0.22–7.34 | 99 |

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

| Channels | case | static | 1 Hz | 10 Hz | 30 Hz | 100 Hz | 300 Hz, 1° / 3° | joint 1–300 Hz, 1° / 3° |
|---|---|---|---|---|---|---|---|---|
| installed | A | 3 | 1 | 1 | 1 | 1 | 2 / 1 | 2 / 1 |
| installed | B | 2 | 0 | 0 | 0 | 0 | 1 / 0 | 1 / 0 |
| + E-11 | A | 4 | 1 | 1 | 1 | 1 | not run | 1 / 1 (to 100 Hz) |
| + E-11 | B | 3 | 0 | 0 | 0 | 0 | not run | 0 / 0 (to 100 Hz) |

Up to 100 Hz the counts are the same at 1° and 3°. The first eigenvalue in
case A (25–66) is the overall scale. The one after it decides the count.
The rows' Monte Carlo error enters it as model error, and at 100 and
300 Hz (1–3 % of G q0) that error is as large as the assumed one. The
table below gives case A as run and with that term left out, which is what
converged rows would give (case B is close to it):

| Channels | phase error | 100 Hz, as run | converged | 300 Hz, as run | converged |
|---|---|---|---|---|---|
| installed | 1° | 0.40 ± 0.06 | 0.83 ± 0.02 | 2.0 ± 0.6 | 6.3 ± 0.2 |
| installed | 3° | 0.11 ± 0.01 | 0.17 ± 0.01 | 0.76 ± 0.16 | 1.67 ± 0.13 |
| + E-11 | 1° | 0.62 ± 0.08 | 1.10 ± 0.02 | not run | not run |
| + E-11 | 3° | 0.17 ± 0.02 | 0.24 ± 0.01 | not run | not run |

Interpolating between 100 and 300 Hz (log-log), the installed channels'
second direction appears at about 185 Hz as run and 110 Hz with converged
rows at 1°, and at about 235 Hz with converged rows at 3°. Monte Carlo
noise in the rows does not create the direction: removing its bias from
the signal term changes these values by less than 0.01.

![eigenvalues](../figures/r11_eigenvalues.png)

**Why items 2 and 4 differ.** Item 2 asks whether one localized source
can be told from a core-wide one: a few unknowns, and the opposite
channels' ratio removes the source strength. Item 4 asks how many shape
parameters of a distributed, fission-like source the data fix. Under
that prior any smooth change of the source moves the core-wide mode,
which every channel sees alike, and the local part is only 1/35 of the
signal at 100 Hz, about 3 %, near the model error; at 300 Hz it
is 1/8. The answer to Aim 4's
question therefore depends on the source model. For a localized noise
source (an oscillating absorber, a vibrating component), the out-of-core
spectra carry location information, and above the break the phase adds
it in a form independent of calibration. For a distributed source,
nothing beyond the scale is determined below about 100 Hz.

## Item 5: what an upgrade should add

- **Sampling rate.** The highest frequency computed that adds a direction
  is 300 Hz (at 1°), so the brief's rule gives ≥ 600 Hz. Higher
  frequencies were not computed and may add more. The direction appears
  between about 110 and 185 Hz, so ≥ 400 Hz would just reach it. At 3° it
  needs converged rows to appear at all, so the phase models matter as
  much as the rate. For a localized source, ≥ 200 Hz is enough.
- **One more channel.** E-11 (in-core) adds a direction to the static
  problem (4 against 3). Above the break it adds one at 100 Hz at 1°, only
  just, and only with converged rows (1.10 ± 0.02 against 0.83 ± 0.02
  without it); at 3° it adds none up to 100 Hz. It was not run at 300 Hz.

## Line for the proposal (proposal_changes.md style)

| Section | Old (quoted) | New | Reason |
|---|---|---|---|
| Aim 4, task 4.3b | (installed channels as noise detectors) | "Computed for the v1 model: the facility's three power channels, recorded at full bandwidth, would separate a localized noise source from a core-wide one in 94–103 of 114 fuel elements by amplitude ratio at any frequency, and in about 30, 77, 100 and 107 elements by phase (beyond a 3° model error) at 10, 30, 100 and 300 Hz. A distributed source is resolved beyond its overall scale only above about 100 Hz: with the phase modelled to 1°, the three channels fix one direction up to 100 Hz and two at 300 Hz. An upgrade should sample at 600 Hz or more; an in-core channel would bring the second direction down to about 100 Hz. To be repeated on the v2 geometry." | noise branch R11, `results/installed_channels.md` |
