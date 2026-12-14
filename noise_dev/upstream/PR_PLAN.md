# Upstream plan for the noise mode (brief R10, 2026-12-14)

**A plan only. No pull request is opened from here.** Base: OpenMC develop at
013cfbb99. The branch adds about 3000 lines in 38 files, of which
`src/noise.cpp` is 1160.

Multigroup, fixed-source, history-based only. `read_noise_settings` refuses
everything else.

## Order

Each PR builds and is useful by itself, and needs the ones named in "Needs".
Sizes are rough.

| # | PR | Needs | Lines |
|---|---|---|---|
| 1 | Complex weights and complex tallies | none | 700 |
| 2 | Noise mode: iω/v copy reaction, no fission | 1 | 400 |
| 3 | Fission, delayed neutrons, generation loop | 2 | 500 |
| 4 | Weight cancellation | 3 | 250 |
| 5 | Weight windows in noise mode | 3; the warning needs 4 | 200 |
| 6 | Sampled noise source | 3 | 450 |
| 7 | Vibration source | 6 | 250 |
| 8 | Adjoint through transposed libraries (documentation) | 3, 5 | docs |

### 1. Complex weights and complex tallies
- **Files:** `particle_data.h`, `particle.h/.cpp`, `boundary_condition.h`,
  `physics.cpp`, `physics_common.cpp`, the weight handling in
  `physics_mg.cpp`, `source.h/.cpp`, `initialize.cpp`, `state_point.cpp`,
  `filter_complex_part.*`, `tally.h/.cpp`, `tally_scoring.cpp`;
  `openmc/source.py`, `filter.py`, `tallies.py`, `noise.py`, `lib/filter.py`.
- **Tests:** source phase and `wgt_im` file round trips, `ComplexPartFilter`
  XML, `complex_tally_stats` (all in `test_noise.py`). New regression test
  from Stage 1: with phase 0 the real part equals the plain run bit for bit
  and the imaginary part is 0; with phase θ it is the plain run × (cos θ,
  sin θ).
- **Docs:** `usersguide/tallies.rst` (filter, covariance),
  `io_formats/source.rst` and `statepoint.rst` (`wgt_im`, `results_cross`).
- **Note:** a source phase is refused outside noise mode, so PR 1 needs a
  temporary way to switch complex weights on for its test, or must be merged
  with PR 2.

### 2. The iω/v copy reaction
- **Files:** `noise.h/.cpp` (initialisation, roulette, copy reaction),
  `mgxs.h/.cpp`, `physics_mg.cpp`, `settings.*`, `simulation.cpp`,
  `openmc/settings.py`.
- **Tests:** settings round trip and refusals. Regression from Stage 2: an
  infinite medium and a slab without fission at a low and a high frequency.
- **Docs:** new `methods/neutron_noise.rst` and `usersguide/noise.rst`;
  `io_formats/settings.rst` for `<noise>`.

### 3. Fission, delayed neutrons and the generation loop
- **Files:** `noise.cpp` (fission sites, `transport`, growth guard,
  statepoint output), `state_point.cpp`, `simulation.cpp`.
- **Tests:** regression from Stage 3, a point-kinetic case against G₀(ω),
  and from Stage 4, a slab. Both with one and several threads, and 1 and 2
  MPI ranks (Stage 1d checked 1 against 4).
- **Docs:** the generation loop, `keff`, and the cut-off and divergence
  frequencies.

### 4. Weight cancellation
- **Files:** `noise.cpp` (`cancel_and_roulette`), settings.
- **Tests:** `test_settings_noise_cancellation_mesh`; regression from Stage 5
  above the cut-off frequency, where the game diverges without it.
- **Docs:** bins must resolve the noise (README, known limits).
- **Leave out** `cancellation_windowed` and its four tests. It is
  experimental and does not remove the bias it was written for.

### 5. Weight windows in noise mode
- **Files:** `weight_windows.h/.cpp`, the window branch of
  `physics_mg.cpp:collision_mg`, `simulation.cpp`, the shared-bank condition
  in `settings.cpp`, the warning in `noise.cpp`.
- **Tests:** `test_noise_weight_windows_complex`, `..._birth_roulette_threads`,
  `..._refuses_weight_window_generators`, `..._cancellation_with_windows_warns`.
- **Docs:** windows are absolute in noise mode; do not combine them with
  cancellation (`stage9/windows_x_cancellation.md`).

### 6. Sampled noise source
- **Files:** `noise.cpp` (static phase, perturbations, source sites),
  `filter_noise_phase.*`, `openmc/filter.py`, `openmc/settings.py`.
- **Tests:** perturbation round trip and refusals, `NoisePhaseFilter` XML;
  regression from Stage 6a or 6b.
- **Docs:** perturbation input, `nskip`, `static_inactive`.
- **Limit:** refuses more than one MPI process. Reviewers will probably ask
  for this to be lifted first.

### 7. Vibration source
- **Files:** `noise.cpp` (`sample_vibration_sites`,
  `vibration_coefficient`), settings.
- **Tests:** vibration round trip and refusals,
  `test_noise_vibration_source_integral`; regression from Stage 8a, with the
  statistics cut down.
- **Docs:** the coefficient c_n and the sampling rule.

### 8. Adjoint workflow
- **No code change in OpenMC.** Documentation and an example: transpose the
  library, run the same solver, contract.
- **Open question:** whether the transposition (`common/adjoint_lib.py`,
  `adjoint_noise_lib.py`) goes into `openmc.mgxs` or stays an example. The
  first is copied from ce_mg_triga, so that repository must agree.
- **Docs:** the second-moment radius, and why windows are needed.

## Changes that reach ordinary runs

This is what reviewers will look at hardest. **What has been checked:** a
real weight gives bit-identical tallies in Stage 1 (track-length and
collision, with and without survival biasing), and one multigroup window case
was bit-identical before and after N3c, on one thread. **What has not:** the
full OpenMC regression suite against the base commit. That must be done
before PR 1.

| Change | Effect outside noise mode |
|---|---|
| **Roulette of negative weights** (`physics_common.cpp`) | **Behaviour changes.** A negative real weight used to be below the cutoff always and was killed by the roulette. It is now treated by its modulus and can survive. From reading the code, not from a run. Make the new branch conditional on noise mode before PR 1. |
| `SourceSite` has a new field, and the MPI type has 16 entries | 8 more bytes per site in memory; file layout unchanged |
| `h5banktype` packs file offsets explicitly | Intended to be the same layout; `wgt_im` is written only in noise mode |
| Source files with `wgt_im` | Accepted in any mode. An ordinary run should refuse or ignore it; a guard is needed |
| `kill()` replaces `wgt() = 0` | Same for real weights |
| `alive()` also tests the imaginary part | Same for real weights |
| `p.stream()` set to tracking before birth windows | No random numbers are drawn there in ordinary runs |
| `apply_weight_window`, `search_weight_window` overload | Same arithmetic for real weights |
| Multigroup `total` score subtracts the noise cross section | Subtracts exactly 0 |
| Tally scoring passes Re and Im fluxes | Two extra multiplications per score |
| `ParticleList.from_hdf5` reads fields by name | Same values |

## Before any of it

- Run clang-format 15 (one line in `tally_scoring.cpp` is over 80 columns).
- Write the documentation: none of the pages above exists, and `docs/` is
  unchanged on this branch.
- Port the tests: only unit tests exist. The stage drivers need a reference
  solver and 20 replicas, too slow for CI, so each regression test needs a
  small fixed-seed version.
- Report the multiplicity double count first. It changes multigroup results
  and would otherwise be mixed into PR 8's comparisons
  (`ce_mg_triga/openmc_issues/`).
