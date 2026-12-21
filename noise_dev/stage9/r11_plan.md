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

## Amendment 2026-12-18: redirected to the installed channels

The brief was amended on 2026-12-18 (`briefs/noise_brief_12_18_26.md`;
the earlier text is kept as `briefs/noise_brief_12_17_26.md`, identical to
`noise_next_brief.md`). R11 is now the proposal's task 4.3b: what the
facility's power channels could locate as noise detectors if recorded at
full bandwidth, and what an upgrade should add. The sections above stay as
written. The expected outcome for item 1 below is the one stated above.

**Channels** (ce_mg_triga proxies, all at r = 55.84 cm, z = 0, 1/v):
az130 (NM-1000, fission chamber), az90 (NPP-1000; the real chamber is
raised, the proxy is not) and az270 (NP-1000). Model v1 (the current
layout model and the N5 library); everything is labelled v1, and the
analysis is to be repeated on v2 when its library exists.

**Settings.** As above: η = 3, CADIS windows, no cancellation, `noise.keff`
1.001392. The constant-multiplicity library the brief names is the
forward-game correction (J7, `stage9/stage9b_gate.md`): the adjoint plays
the transposed library, which that correction leaves unchanged, so the
first pilot's settings already meet it. Frequencies: 1, 10, 30, 100 Hz.

**What carries over from the first pilot.** The az90 tasks at 1, 30 and
100 Hz (`r11_tasks.txt` lines 4–6) are R11 rows as they stand. The det0,
bp240_61 and det3 tasks are no longer part of R11; whatever finishes is
reported as the first pilot's extra detectors. The fission-free controls
(`r11_controls.md`) serve both.

**New tasks** (`r11b_tasks.txt`, 9 tasks, 100 batches each, the same size as
the first pilot): az90 at 10 Hz; az130 and az270 at 1, 10, 30, 100 Hz.
Window constants (`r11_ww.json`, now merged per detector): az130 2.308e-4,
az270 1.877e-4, bp180_61 2.022e-4; the earlier ones are unchanged.

**Size, from R6** (arc0 at 55.8 cm, η = 3; per 100-batch task: 1 Hz 2.3 h,
10 and 30 Hz about 2.5 h, 100 Hz about 7 h; R6 figures carry ±32 %):
- new tasks: about 31 node-hours;
- extra channel (item 5) at four frequencies: about 15 node-hours for
  bp180_61 (60.84 cm, like bp240_61). E-11 is in-core and needs its own
  source and response (the counter in its void canister); not sized yet;
- the 100 Hz rows at 100 batches give about 3 % on the absorber
  contraction against 1.4 % at the lower frequencies. Bringing the three
  channels' 100 Hz rows to 1.4 % needs three more 100-batch tasks each
  (about 63 node-hours);
- in all: 46 node-hours at the first pilot's size, about 110 with the
  100 Hz top-up. Both are under the brief's 150.

**Resolution of the maps.** From the fission-free controls (20 × 100
batches at 1 Hz), the static rows carry a median 2 % per segment (det3
6 %), which puts about 1.5° on a phase difference between two rows. That
does not resolve the brief's 1° threshold per segment. Summed over each
element's axial segments the error falls by about √5. The phase maps are
therefore drawn per fuel element (axially summed G), with the per-segment
maps alongside. Whether the 100 Hz top-up is needed is decided from the
first pilot's az90 100 Hz row before it is submitted.

**Extra channel choice (item 5).** By the static rows, as the brief asks:
the number of prior-whitened directions that the three installed channels
plus each candidate determine. bp180_61 has a static row here; E-11's is in
ce_mg_triga's `results/incore/adjoint/E-11/` on LS6 and is needed before
the choice.

## Amendment 2026-12-18b: extra channel E-11

**Choice** (`r11_channel_choice.py`, output `r11_channel_choice.md`;
ce_mg_triga's static rows and step4d's count, functions imported unchanged).
The three installed channels determine 3 directions up to 3 % model error.
Either candidate adds a fourth at up to 2 %. At the brief's 2 % (independent):

| Set | Eigenvalues of H | Information gain (nats) |
|---|---|---|
| installed | 52.1, 18.2, 2.86 | 4.14 |
| + bp180_61 | 68.7, 19.3, 9.87, 1.09 | 5.19 |
| + E-11 | 66.7, 31.4, 5.73, 2.72 | 5.46 |

E-11's fourth direction is 2.7 times the threshold against bp180_61's 1.09,
E-11 keeps four directions to 3 % independent error (bp180_61 three), and
60 % of its prior-whitened row lies outside the installed channels' span
(bp180_61 45 %). bp180_61 holds one more direction at 4–5 % and under the
structured error at 3–5 %; that error model's optical depth from det0 is
not defined for an in-core position as task 2 fitted it. **E-11 is run.**

**E-11 in the noise game.** ce_mg_triga's E-11 model (layout model plus the
void canister; the same 185 materials, so N5's library applies), the
counter cylinder (r 1.25 cm, 15 cm active, z 0) and the stored counter
response (He-3 (n,p) with self-shielding). Window constant 1.852e-3.
`r11c_tasks.txt`: 1, 10, 30, 100 Hz at 100 batches. Not sized by R6, which
has no in-core arc; ce_mg_triga's static E-11 adjoint took half az90's
time, so the four tasks are taken as at most the pool size, about 15
node-hours. A two-replica smoke run gives a sum ratio of 1.016 and a
correlation of 0.999 with ce_mg_triga's row; the fission-free control at
full size is running locally.

**Limits.** The model's single canister raises k by an amount within the
noise of the four-canister value (+31 ± 21 pcm); `noise.keff` stays
1.001392. OpenMC does not apply iω/v in void cells, so the flight time
across the void counter and gas gap is left out: about 0.4° at 100 Hz for
a thermal neutron on a 2.5 cm mean chord, less at lower frequencies.

## Amendment 2026-12-20: 300 Hz at η = 10

**Purpose.** Item 4 puts a second distributed-source direction at about
150–250 Hz by extrapolation (second eigenvalue 0.41 at 100 Hz, 0.62 with
E-11). A 300 Hz run on the installed channels settles it. The user approved
the run on 2026-12-20.

**η = 3 diverges at 300 Hz.** With windows and no cancellation the adjoint
chain is supercritical there:

| Run (az90, 300 Hz, local) | Outcome |
|---|---|
| η = 3, 1000 particles | batch 1 alive at generation 1038 after 10 h, Σ\|w\| ×1.005–1.012 per generation; stopped |
| η = 5, 10⁴ particles | batch 1 alive at generation 2159 after 9 h, ×1.002 per generation; stopped |
| η = 10, 10 × 10⁴ particles | all 10 batches end (282–1006 generations); 4159 s on 6 threads |

At η = 3 the stored R11 runs already approach the limit: Σ|w| falls by
0.9935, 0.9934, 0.9940 and 0.9978 per generation (generations 20–50) at 1,
10, 30 and 100 Hz, which is why 100 Hz took up to 3806 generations. The copy
reaction multiplies |w| by √(1 + 1/η²): 1.054 at η = 3, 1.020 at η = 5,
1.005 at η = 10. OpenMC's growth guard (10⁶ times the first generation) had
not fired after 10 h; with 1000 particles it would need about 10⁹ sites.
A two-batch η = 5 probe ended by chance and is not evidence.

**Change.** 300 Hz is run at η = 10; everything else as the 2026-12-18
amendment (windows, no cancellation, `noise.keff` 1.001392, 20 × 100 ×
10⁴). The batches at η = 10 run near critical (per-batch Σ|w| ratio
0.997–1.002 over generations 10–300), about like 100 Hz at η = 3.
`run_r11.py` gains `--eta` (default 3, stored in the npz) and `--max-gen`
(probes only).

**Control.** η changes the variance, not the mean; 9b checked that at η = 1
and 3 at 30 Hz only. az90 is rerun at 100 Hz with η = 10 (tag `_eta10`) and
compared with its η = 3 row. Criterion, fixed now: the angle between the
two rows is within twice the combined replica floor, and the core-wide
response |G q| agrees within 2σ. If either fails, the 300 Hz rows are
reported as η-dependent and kept out of item 4.

**Sizing.** A local η = 10 replica at 300 Hz costs about 2.5 × 10⁵
thread-seconds, 0.8 of a 100 Hz η = 3 replica on LS6 (3.2 × 10⁵) if the
threads match. One task per channel with 20 replicas (NOISE_JOBS 20) then
takes about 7 h. `r11d_tasks.txt`: az130, az90, az270 at 300 Hz (seeds
37001, 38001, 39001) and the az90 100 Hz control (40001). About 28
node-hours, 60 if the long-chain tail doubles it; under 150. E-11 is not
run at 300 Hz.

**Outcome (2026-12-21).** LS6 3699367, 4 tasks, exit 0, about 27
node-hours. The control passes (`r11_controls.md`). Results:
`results/installed_channels.md`.
