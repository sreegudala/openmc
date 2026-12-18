# Frequency-domain neutron noise in OpenMC

This branch (`mg-complex-weight-noise-solver`) adds a **frequency-domain
neutron noise solver** to OpenMC's multigroup fixed-source mode. It solves
the first-order noise equation for the complex flux response
$\delta\phi(\mathbf r, E, \omega)$ to a small periodic perturbation, using
Monte Carlo particles that carry **complex weights**.

The plan, theory, conventions and verification gates are in
[`../OpenMC_neutron_noise_transport_design.md`](../OpenMC_neutron_noise_transport_design.md)
(the "design doc"). This directory, `noise_dev/`, holds the verification
work: reference solvers, stage drivers, logs and gate records. Progress is
tracked in [`STATUS.md`](STATUS.md).

## Method in brief

- **Complex weights.** Every particle carries `wgt` (Re) and `wgt_im` (Im).
  Random walks depend only on $|w|$. Roulette and splitting use the modulus.
- **The $i\omega/v$ term** uses the collision-based scheme of Rouchon et al.
  The total cross section becomes $\tilde\Sigma_t=\Sigma_t+\eta\omega/v$. At
  each collision a "copy" reaction (probability $\Sigma_\omega/\tilde\Sigma_t$,
  weight $w(1-i/\eta)$) is banked. Capture is implicit.
- **Fission** is divided by the static $k_\text{eff}$ (`noise.keff`).
  - Delayed sites are multiplied by $\lambda_k/(\lambda_k+i\omega)$; no
    emission times are sampled.
  - Each batch runs fission generations until the bank is empty.
  - A growth guard aborts divergent games.
- **Weight cancellation** (optional) averages fission-bank weights on a
  mesh at each generation. This makes the game convergent above the
  frequency cut-off where it otherwise diverges.
- **Noise sources.** There are two kinds:
  - An external source with a complex phase.
  - Sampled from cross-section perturbations $\delta\Sigma_x/\Sigma_x$ in
    chosen cells. Each batch runs `nskip` static generations, and the last
    of these banks complex source sites at its collisions in perturbed
    cells.
  - A vibrating planar interface: the swept layer's source follows from
    the two materials' data and the harmonic coefficient c_n (Stage 8).
- **Weight windows** act on $|w|$ and keep the phase: splits divide Re and Im alike, roulette is norm-based. In noise mode they are absolute, in units of the source weight scale (not renormalised per fission site), and inside their mesh they replace the noise roulette. Generators are not supported.
- **Adjoint.** The adjoint (bilinear convention: transposed operator at the
  same +ω) is the same solver run on a transposed library built by
  `common/adjoint_noise_lib.py`. The transport code does not change.
- **Tallies.** `ComplexPartFilter` splits each score into Re and Im bins. A
  cross-product accumulator gives the Re–Im covariance, so amplitude and
  phase uncertainties are available through `openmc.noise.complex_tally_stats`.
  `NoisePhaseFilter` separates the static flux from the noise response in
  the same run.

## Minimal input

```python
settings.run_mode = "fixed source"
settings.noise = {
    "frequency": 1.0,            # Hz
    "eta": 1.0,                  # Sigma_omega = eta * omega / v
    "keff": 0.99916,             # static k from an eigenvalue run
    # optional: weight cancellation on a mesh
    "cancellation_mesh": mesh,
    # optional: sampled source instead of the external source
    "perturbations": [{"cells": [cell], "total": -0.041j * np.pi,
                       "scatter": -0.034j * np.pi,
                       "fission": -0.021j * np.pi}],
    "nskip": 20, "static_inactive": 50,
}
tally.filters = [openmc.MeshFilter(m), openmc.NoisePhaseFilter(),
                 openmc.ComplexPartFilter()]
```

Then, after the run:
```python
stats = openmc.noise.complex_tally_stats(sp.get_tally(name="flux"))
# stats["value"], ["amplitude"], ["amplitude_std"], ["phase"], ["phase_std"] ...
```

The full key list is in the `openmc.Settings` docstring (`noise`). The
library must provide inverse velocities, and delayed data for delayed
neutrons. Noise mode is multigroup only.

## Code map (OpenMC changes)

| Area | Files |
|---|---|
| Noise driver: generation loop, guard, cancellation, sampled source, statepoint output | `src/noise.cpp`, `include/openmc/noise.h` |
| Complex weight in particle and bank | `include/openmc/particle_data.h`, `particle.h`, `src/particle.cpp`, `src/source.cpp`, `include/openmc/source.h` |
| Copy reaction, implicit capture, noise fission | `src/physics_mg.cpp`, `src/physics.cpp`, `src/physics_common.cpp`, `src/mgxs.cpp`, `include/openmc/mgxs.h` |
| Settings (`<noise>` element) | `src/settings.cpp`, `include/openmc/settings.h`, `openmc/settings.py` |
| Complex tallies and covariance | `src/tallies/filter_complex_part.cpp`, `src/tallies/filter_noise_phase.cpp`, `src/tallies/tally.cpp`, `tally_scoring.cpp`, `src/state_point.cpp`, `openmc/filter.py`, `openmc/tallies.py` |
| Post-processing | `openmc/noise.py` |
| Python bindings | `openmc/lib/filter.py`, `openmc/lib/core.py` |
| Unit tests | `tests/unit_tests/test_noise.py` |

## This directory

| Path | Contents |
|---|---|
| `reference/` | Independent NumPy references. `ref_g0.py`: point-kinetic $G_0(\omega)$ and cut-offs. `ref_inf.py`: multigroup infinite medium, forward and adjoint. `ref_sn1d.py`: 1-D slab $S_N$ static and noise solver. `ref_diff1d.py`: slab diffusion Green's function. `noise_common.py`: shared data. |
| `common/harness.py` | Runs 20 independent replicas (concurrently on TACC). Implements the pass criteria: STD, STD-C (Hotelling $T^2$ on principal components for correlated mesh tallies), the paired on/off test, the two-sample test against another Monte Carlo code, and FOM. |
| `common/build.py` | Builders for multigroup libraries, slab models, sources and meshes. |
| `common/adjoint_lib.py` | Verbatim copy of the ce_mg_triga library transposition: the pure `transpose_library` and its HDF5 wrapper `make_adjoint_library` (scattering only, fission removed). Do not edit it here; `test_adjoint_lib.py` and `fixtures/adjoint_lib/` keep it in sync. |
| `common/adjoint_noise_lib.py` | Transposed library for the adjoint noise operator: adds transposed prompt and delayed production matrices to the copy. Also gives the effective operator OpenMC transports the second-moment diagnostic, and `pt_terms_complex` (the perturbation contraction for a complex adjoint). |
| `common/pt_lib.py` | Verbatim copy of ce_mg_triga's first-order perturbation contraction (`pt_terms`, P0 and P1 parts). `test_pt_lib.py` and `fixtures/pt_lib/` keep it in sync. |
| `briefs/` | Task briefs from the user (e.g. `noise_stage7_brief.md`). |
| `stageN/run_stageN.py` | Stage driver: builds the cases, runs the replicas, scores against the references, writes `stageN_log_*.md`. |
| `stageN/stageN_gate.md` | Gate record: which runs count, disposition of any misses, and the verdict. |
| `stage6/cortex.py`, `run_stage6c.py` | The CORTEX assembly benchmark and the comparison with Abeille. |
| `stage8/run_stage8.py`, `run_stage8c.py` | Vibration: the slab gates (8a, 8b, forward-σ probe, adjoint contraction) and the vibrating CORTEX pin against Abeille (8c). |
| `prep9b/` | Stage 9b preparation (amendment 2026-11-22): `run_n3c.py`, weight windows with complex weights (deep-penetration slab, adjoint efficiency). |
| `tacc/` | SLURM job script, the Abeille build script, and TACC instructions (`tacc/README.md`). |

## Known limits

These are limits of the code as it stands, not open questions.

- **Sampled noise sources run on one MPI process only.** A run with
  `perturbations` (including vibration) and more than one process stops with
  an error (`src/noise.cpp`). OpenMP threads are fine, and so is MPI with an
  external source (Stage 1d, 1 against 4 ranks).
- **Do not combine weight windows with cancellation.** Together they bias the
  fission-generation game unless the cancellation bins are much smaller than
  the distance over which the windows change: +25.5 ± 4.1 % with 5 cm bins
  and +1.7 ± 3.3 % with 1 cm bins in the Stage 9b test slab. Each alone
  agrees with the analog game there (+0.7 ± 3.6 % and +5.4 ± 3.9 %). The code warns but does not stop
  (`stage9/stage9b_gate.md`, round 9).
- **Cancellation bins must also resolve the noise itself.** At 10 kHz in a
  one-group slab, without windows, the response next to the source is off by
  +0.63 % (17σ) with 1 cm bins, with phase errors up to 1.3°, and by +0.20 %
  (4σ) with 0.5 cm. With 0.25 and 0.1 cm bins no deviation is found (below
  0.065 % at 2σ; `stage4/stage4_gate.md`). Check a new configuration by
  halving the bins.
- **Adjoints on the TRIGA library need weight windows.** Without them,
  pool-detector adjoints recover under 0.1 % of the response in 10⁷
  histories: the importance does not cross the water to the core
  (`stage9/cost_model.md`). 181 of the 185 transposed materials also have a
  second-moment radius above 1 (`prep9b/n5_log.md`).
- **The Abeille reference is a patched build.** It carries one local fix
  (`kcol` restored before `record_generation`). Without it the noise runs
  can stop with "No fission neutrons were produced"; see
  `tacc/build_abeille.sh`.

## Verification approach

Each stage adds one piece of physics and must pass its gate before the next
stage starts. Pass/fail always uses the spread over **20 independent
replicas**, never the batch error bars, which are optimistic for these
weight games. A gate miss is either explained by a rerun with fresh seeds
(recorded in the gate file) or fixed in the code. A criterion changes only
by a dated amendment in the design doc.

Running a stage locally:
```bash
source ~/venvs/openmc-dev/bin/activate
cd noise_dev
python stage4/run_stage4.py            # or --only 4a, see --help
```
Large runs go to TACC LS6; see `tacc/README.md`.
