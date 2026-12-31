# msrnoise cross-check: Check 3, TRIGA against the TFM

Brief `briefs/msrnoise_crosscheck_brief.md`. msrnoise `365de00`,
unmodified. Started 2026-12-26. **No noise result yet:** the TFM kernels
are not in the msrnoise release, and the brief puts the runs after O.
Chvala supplies them and after agreeing how the results may be used.

## What is and is not available

- **Not available:** the run exports behind `configs/tfm/triga_h_R1.yaml`
  (20 replicas and the kernel set FS_1 to FS_4). The README says the OpenMC
  runs behind the TFM paper are not part of the release. The tar files on
  the release page belong to the void-fraction paper.
- **Which OpenMC produced them:** the docs answer the brief's question.
  Build of record `407ddfefc` (branch `tfm-tallies-p7b`, kept as
  `refs/p7b2/build`), ENDF/B-VII.1. To be confirmed by O. Chvala; the
  branch head has since moved to `e38e81c7`.
- **Published for the deck:** k, IFP β_eff and Λ_eff, and the TFM's own
  offsets from IFP on mesh R1: β −0.30 %, Λ +1.24 % (z 14.6). The Λ offset
  is a known mesh effect of the TFM and belongs in the gate's allowance.

## Static step, continuous energy (2026-12-26, WSL)

`check3_static.py`, `check3_static.md`: the shipped deck, unchanged, run
with this branch's OpenMC (2e6 active histories, 158 s on 12 threads).

| quantity | this branch | published | difference |
|---|---|---|---|
| k | 0.99464 ± 0.00068 | 0.99473 | −9 pcm (0.1σ) |
| β_eff (IFP) | (6.98 ± 0.23)e-3 | (7.166 ± 0.017)e-3 | −2.7 % (0.8σ) |
| Λ_eff (IFP) | (5.149 ± 0.042)e-5 s | (5.1335 ± 0.0037)e-5 s | +0.3 % (0.4σ) |

- No difference is seen. The β_eff test is weak (3 %). It needs about 40
  times the histories to reach 0.5 %, a small Lonestar6 job.
- The published k has no quoted error (one run of 1e4 × 100 histories).
- msrnoise's docs record stock OpenMC 0.15.3 at 1.00892 for this deck,
  1420 pcm higher, "not investigated". This branch is on the develop side
  of that gap, as their kernels are, so it does not enter Check 3. Which
  of the two is right is not settled by this run.
- All production lies inside mesh R1. The lower region, z in [−40, −10),
  holds 21.7 % of it and the upper 78.3 %. The regions halve the mesh, not
  the core.

## Cases on the branch

| msrnoise case | branch input | open point |
|---|---|---|
| `nu` | `perturbations`, `fission` = 1 in the 114 fuel cells | none: the sampled source banks prompt sites and delayed ones times λ/(λ + iω), msrnoise's q |
| `nu_lower`, `nu_upper` | the same on half the fuel | perturbations are per cell and each fuel cell spans the full height: the model needs a copy with fuel cells split at z = −10 cm |
| `src` | external source at the frequency, prompt spectrum | the shape is the static fission source: take it from a static bank or the R1 tally |

- **Detector.** Their `production` counts neutrons produced at the fission
  instant, delayed ones included without the λ/(λ + iω) factor. That is
  `nu-fission` in the noise phase, divided by k and by the static
  production. For the `nu` cases the direct term (ε times the static
  production of the region) must be added: the branch's tally holds only
  νΣf δφ.
- **Units.** Per unit static birth rate; frequency in rad/s on their side.
- **Library.** See the next section.

## Multigroup library (set up 2026-12-26, not run yet)

`check3_library.py`, `tacc/check3_library.slurm`: one Lonestar6 node, 2
ranks × 64 threads, 1e6 × (50 + 400) histories per run. The form is that of
the N5 library: CASMO-70, one set per material (183, of which 114 fuel), 32
angle bins, six families with their own spectra, inverse velocity. It is
made with ce_mg_triga's functions, imported unchanged, then given one
multiplicity per scattering row (stage 9b).

- **No weight windows,** unlike N5. That library had to serve detectors in
  the pool. This check compares production in the fuel, so the pool needs
  less precision. Rarely reached structural materials can have empty
  groups; those take the data of a material of the same name, and each case
  is listed in the output.
- **Steps:** CE with the library tallies and IFP; CE without delayed
  neutrons; build; MG with and without delayed neutrons. The output
  compares k, 1 − k_p/k, the physical delayed fraction and the production
  on mesh R1. It also repeats the static step above with 200 times the
  histories.
- **Λ_eff is not covered:** OpenMC has no IFP in multigroup mode. It has to
  come from the noise response itself, or from another static method,
  before the gate is written.
- **Smoke** (WSL, 1.6e6 active histories, all steps): completed. MG − CE
  k −187 ± 120 pcm; 16 of 69 non-fuel materials needed a donor; group
  totals in the fuel good to 17 % (median of the worst group), which scales
  to about 1 % in production. Smoke library deleted.

## Gate

Not set. It is to be written here before any noise comparison, from: both
sides' Monte Carlo errors; the MG-to-CE differences in k, β_eff, Λ_eff
and axial production shape, measured with the new library; and the TFM's
own Λ offset on R1.

## Order of work

1. O. Chvala: exports, build, agreement on use
   (`upstream/msrnoise_request.md`, a draft for the user to send).
2. MG library from this deck and static MG against CE, on Lonestar6
   (set up).
3. The gate, committed.
4. Branch runs for `src`, `nu`, `nu_lower`, `nu_upper`.

## Library result (2026-12-27, LS6 job 3716864, commit `77d4ea7c2`)

`check3_library.md`; 4e8 active histories per run, 3 h 53 min on one node.
The library stays on LS6 (`msrx/work_check3/lib/`).

**Continuous energy against the published values** (this replaces the weak
static step above):

| quantity | this branch | published | difference |
|---|---|---|---|
| k | 0.99481 ± 0.00005 | 0.99473 | +8 pcm (no error quoted) |
| β_eff (IFP) | (7.160 ± 0.016)e-3 | (7.166 ± 0.017)e-3 | −0.08 % (0.2σ) |
| Λ_eff (IFP) | (5.1339 ± 0.0027)e-5 s | (5.1335 ± 0.0037)e-5 s | +0.01 % (0.1σ) |

The two sides start from the same reactor in continuous energy, to 0.3 %
in β_eff and 0.1 % in Λ_eff.

**Multigroup against continuous energy:**
- k: +78 ± 6 pcm. A real difference, 13σ. Each noise run is made critical
  at its own k, so it does not enter directly.
- Production shape: the lower region's share differs by 0.01 %, and the
  6 cm layers with more than 1 % of the production by at most 0.08 %. Over
  the R1 bins the rms difference is 0.24 %, and its statistical error
  0.21 %.
- 1 − k_p/k: −1.7 ± 1.2 %, no difference seen. Too weak for the gate.
- Fuel group totals are good to 1 % (median of the worst group). Four
  structural materials had empty groups and took a donor's data.

## Λ_eff and β_eff in multigroup: method (2026-12-27)

`check3_kinetics.py`, `tacc/check3_kinetics.slurm`. Adding α/v to every
absorption cross section gives d(1/k)/dα = ⟨φ†, φ/v⟩ / ⟨φ†, Fφ⟩ at α = 0,
which is the Λ_eff that OpenMC's IFP reports. Scaling the delayed yields
by 1 + b gives β_eff = d(ln k)/db. Each slope is that of a parabola
through three points: α = 0, 400, 800 /s and b = −1, 0, 2.

- **Test** on Check 2's slab with S_N, against the adjoint integrals: the
  slopes agree within 0.003 % for small steps, and the parabola at the
  steps used is off by −0.07 % (Λ) and +0.003 % (β).
- **Statistics:** three new runs of 4e8 histories, about 2 h on one node,
  give 0.5 % on each.
- **Smoke** (WSL, 8e5 active histories): all steps completed, both values
  within their 13 to 15 % errors of CE. The altered libraries differ from
  the original only in the intended data sets.

The job was submitted on Lonestar6 on 2026-12-27; no result yet.

## Split deck and case inputs (2026-12-27, WSL)

`check3_deck.py`. The deck is read from the msrnoise checkout and cut in
memory. Each of the 114 fuel cells becomes a lower and an upper cell at
z = −10 cm, with the same material. The fuel universes are shifted in z,
the 3 followers differently from the other 111, so there are two local cut
planes. All results here use a small local library (8e5 histories), so
they test the inputs and are not Check 3 results.

**Split: passed** (`check3_deck_smoke.md`). 20000 points in mesh R1, a
quarter of them within about 10 microns of the cut: none in a wrong
material or half. In one static run the halves' cell tallies equal the
mesh R1 halves to 4e-16. No lost particles. k agrees with the uncut deck
(−234 ± 158 pcm).

**Case mapping,** read from msrnoise's `modes.py` and `detectors.py`:

| case | branch input | K (production, per unit steady birth rate) |
|---|---|---|
| `nu`, `nu_lower`, `nu_upper` | `fission` = 1 in all, lower, upper cells | T1/T0 + the region's share of T0 |
| `src` | prompt sites of the static MG fission bank | T1/k per source neutron |

T1 and T0 are the ν-fission rates of the noise and static phases.

**Normalisation: passed** (`check3_norm_smoke.md`). With noise.keff = 2 the
chains die in a few generations and K is known. 14 replicas:

| case | expected | result |
|---|---|---|
| `src` | 0.985 − 0.0017i | 0.990 ± 0.003, −0.0016i |
| `nu` | 1.979 − 0.0034i | 1.981 ± 0.003, −0.0034i |
| `nu_lower` + `nu_upper` | 1.979 − 0.0034i | 1.984 ± 0.006, −0.0034i |

- **It found a bug in my source file, now fixed.** The first run gave
  1.290 for `src`, 79σ high. A multigroup statepoint stores the group
  index in the energy field, and a source file is read in eV, so the
  neutrons started at 0 to 18 eV. The index is now converted to the
  group's middle energy. No earlier stage used such a file.
- **Expected values:** the first version used the physical delayed
  fraction. It now uses β_eff, because the response weights the delayed
  source by its importance. This moved the imaginary part from −0.0031 to
  −0.0034. The change was made after seeing the first result.

**For sizing the runs:** a batch follows several hundred fission
generations.
- The physical response decays by only 0.7 to 0.9 % per generation up to
  1000 rad/s. The branch's spurious growth, ωΛ/(2η), must stay well below
  that: η of about 1 at 100 rad/s, 11 at 1000 and 108 at 1e4 for a third
  of β.
- Cancellation needs many sites per bin. With 14000 sites on 20000 bins it
  did nothing (1000 rad/s, η = 5).
- 7 replicas of 3 × 500 particles gave about 10 % at 100 rad/s for `nu`.

Still to do on the production library: `check3_deck.py check source norm`,
then η, cancellation and run sizes per frequency.

## Λ_eff and β_eff in multigroup: result (2026-12-27, LS6 job 3718146)

`check3_kinetics.md`, commit `7ee490a17`, node c318-017, 1 h 52 min.

| quantity | CE (IFP) | MG | MG/CE − 1 |
|---|---|---|---|
| β_eff | (7.160 ± 0.016)e-3 | (7.149 ± 0.036)e-3 | −0.16 ± 0.55 % |
| Λ_eff | (5.1339 ± 0.0027)e-5 s | (5.038 ± 0.029)e-5 s | −1.88 ± 0.56 % |

β_eff agrees. **The Λ_eff difference is not established: the method may
cause it.** On the slab the secant at α = 400 /s was 0.93 % below the
slope and the parabola 0.07 % off. Here the secants fall by 3.6 % between
400 and 800 /s, about four times as fast, and the parabola's error grows
roughly as the square of that. If a part of the neutrons has a longer
lifetime T (reflector, pool), the measured secants give a bias of −0.6 %
for T = 0.2 ms, −1.4 % for 0.5 ms and −2.7 % for 1 ms. The slab test
could not show this. The recorded file is not changed.

**Follow-up, set up, not run:** the same α in continuous energy, where Λ_eff
is known from IFP. Trace B10 gives α/v (σv constant within 0.1 % up to
1 eV, 0.6 % at 100 eV). MG and CE are then compared at equal α, to about
0.25 % at 800 /s, without extrapolation, and the parabola's bias is
measured in CE. `check3_kinetics.py ce cefit`,
`tacc/check3_alpha_ce.slurm`. Smoke on the small library completed; all
other atom densities unchanged to 6e-15.

It matters above 100 rad/s: a Λ_eff 1.9 % low raises |K| by 1.1 % at
100 rad/s and 1.9 % from 1000 rad/s up.

## Run sizes: first estimates (2026-12-27, WSL, small library)

`check3_sizing.py`. The error of K after C fission sites in total is about
σ/(a √C) relative to |K|, with a the decay of Σ|w| per generation and
σ ≈ 1.1 from the 100 rad/s smoke. Estimates for 0.5 % per case and
frequency on one LS6 node (2e5 sites/s), not measured yet:

| rad/s | η | cancellation | a | node hours |
|---|---|---|---|---|
| 0.1 | 1 | no | 0.0015 | 28 |
| 1 | 1 | no | 0.0050 | 2.7 |
| 10 | 1 | no | 0.0066 | 1.6 |
| 100 | 3 | no | 0.0063 | 1.7 |
| 1000 | 30 | no | 0.0063 | 1.8 |
| 3162 | 100 | no | 0.0064 | 2.7 |
| 3162 | 30 | yes | 0.009 (assumed) | 1.1 |
| 10000 | 100 | no | 0.0046 | 10 |
| 10000 | 100 | yes | 0.07 (assumed) | 0.04 |

- **Cancellation works at high frequency** with enough sites. 20000 source
  particles, 10 × 10 × 10 bins over R1: Σ\|w\| fell by 0.084 ± 0.016 per
  generation at 1e4 rad/s and η = 30, where −0.001 is expected without
  it; 0.065 ± 0.021 at η = 100; 0.019 ± 0.005 at 3162 rad/s, η = 30.
- **η must keep the game stable without cancellation.** At 1e4 rad/s and
  η = 30 a run with fewer sites did not end: once the bank thins to about
  one site per bin nothing cancels, and what is left grows. η = 100 ended.
- **Low frequency is out of reach:** 0.1 rad/s costs ten times 1 rad/s,
  and 0.01 far more. The response there is point kinetics.
- **The probes without cancellation were too short** to test the formula
  for a (10 to 16 generations of 2e5 sites, errors 0.001 to 0.002). They
  were stopped and are not used.
- **k limits the comparison too.** An error in noise.keff moves K by about
  δk/|D|. The present ± 4 pcm (OpenMC's estimate, one run) is 0.6 % at
  1 rad/s, 0.45 % at 100 and below 0.1 % from 1000 up.

**Set up for LS6, not run:**
- `tacc/check3_sizing.slurm`: `check source norm` on the production
  library, then 18 blind sizing runs. They report relative errors, times
  and ratios between settings (bias of cancellation, bin size and η). No
  response is printed or stored, because the gate is not set.
- `tacc/check3_kstat.slurm`: 8 more independent static runs, k to about
  1.5 to 2 pcm with an error taken from the spread between runs.

## The TRIGA deck has overlapping cells (found 2026-12-30)

**Every Check 3 result above and below, up to this date, was obtained on a
deck with an overlap.** `TRIGA-OpenMC_v0/geometry.xml` (sha256
`b849d8b8…`, the same in msrnoise 365de00 and 0.5.0) is byte for byte the
CoreForge output that the user replaced on 2026-11-05. The graphite
`reflector` (cell 3878) lacks the exclusion of the core `shroud` (3795), a
CoreForge bug fixed in its commit `e0ed48b`. Of 60000 random points around
the core, 3025 lie in both, from z = −28 to 3.3 cm. The overlap covers the
lower part of the core.

- **k depends on the OpenMC version.** msrnoise's docs record 1.00892
  (0.15.3) against 0.99473 (develop) from a run of 2026-10-01, "recorded
  and not investigated". The user's CoreForge notes give 1.0098 and 0.9951
  for the same defect.
- **Corrected deck** (reflector fix only, CE, 8e5 active histories, WSL):
  k 0.99869 ± 0.00091, +390 ± 90 pcm from the shipped deck.
- **Why it was missed:** the split check compared the cut deck with the
  uncut one, which has the same overlap. No overlap check was made.
- **Checks 1 and 2 do not use this deck.**

It may also harm the noise solver itself. A neutron in flight finds its
next cell through neighbour lists, and a newly created one by a search of
all cells (`geometry.cpp`). In the overlap the two can give different
materials. The solver's copies are new particles, and their number grows
with ω and η. The effective geometry, and k, would then depend on η. The
sizing job below shows such signs. This is a hypothesis; the test is
`tacc/check3_overlap.slurm`, not run yet: at 1 rad/s, η = 1 and 30000 must
give the same decay on a sound geometry.

`check3_library.py` can now correct the deck in memory (`FIX_OVERLAP`, off
by default).

## Results of the three jobs (LS6, commit `515f4db69`, shipped deck)

**α/v in CE (3719246, c318-016): `check3_alpha_ce.md`.** At equal α the MG
slope is 0.84 ± 0.25 % below CE (800 /s) and 0.83 ± 0.46 % (400 /s). The
parabola in CE misses the IFP value by −1.06 ± 0.59 %. So about half of the
earlier −1.88 % was the method, and about −0.8 % is a difference between
the library and CE.

**Static k (3719248, c318-011): `check3_kstat.md`.** 0.995578 ± 0.000015
from 9 runs. Their spread, 4.6 pcm, agrees with OpenMC's own error, 4.4.

**Deck and inputs on the production library (3719247, c318-016).**
`check3_deck.md`: split passed, k −9 ± 11 pcm against the uncut deck.
`check3_norm.md`: passed, largest |z| 2.55.

**Sizing (same job): not completed.** `check3_size.md`; stopped by the 6 h
limit with 4 of 18 probes done.

- The fifth probe (`src`, 1000 rad/s, η = 30, no cancellation) did not end
  in about 5 h. By the formula, Σ\|w\| should fall by 0.6 % per
  generation. The two short local probes at 1000 rad/s, set aside as too
  short, had shown −0.002 ± 0.002, that is no decay.
- `src` at 100 rad/s changes with η: 10 against 3 gives +11.6 ± 6.8 %
  (Re) and −14.8 ± 4.4 % (Im). η must not matter.
- Errors were about twice the estimate, so 0.5 % costs 7 to 21 node hours
  at 100 rad/s, not 1.7.

**Consequences.** The run sizes above are withdrawn. No further Check 3
production until the overlap test is done and it is agreed with O. Chvala
which deck to use. On the corrected deck the library, k, β_eff, Λ_eff and
the split check must be redone, and the TFM exports (2026-11-23/24, shipped
deck) would no longer match.
