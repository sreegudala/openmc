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
- **Library.** ce_mg_triga's `step1d_mgxs.py` (`--model`) and
  `step1e_kinetics_mgxs.py` make the kinetics library for the branch's
  TRIGA. This deck has 183 materials, 114 of them fuel. Its use on another
  model needs weight windows and a check of the repair step. No library
  has been made.

## Gate

Not set. It is to be written here before any noise comparison, from: both
sides' Monte Carlo errors; the MG-to-CE differences in k, β_eff, Λ_eff
and axial production shape, measured with the new library; and the TFM's
own Λ offset on R1.

## Order of work

1. O. Chvala: exports, build, agreement on use
   (`upstream/msrnoise_request.md`, a draft for the user to send).
2. MG library from this deck, on Lonestar6.
3. Static MG against CE; then the gate, committed.
4. Branch runs for `src`, `nu`, `nu_lower`, `nu_upper`.
