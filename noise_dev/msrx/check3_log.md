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
