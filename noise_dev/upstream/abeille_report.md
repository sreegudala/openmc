# Draft reports for Abeille

**Not posted.** For the user to post. Commit c6aaa5f.

## 1. Noise batches contaminate `kcol_avg`

**Summary.** The noise driver saves the static `kcol` before a noise batch and
restores it afterwards, but `record_generation` runs before the restore
(`src/noise.cpp`). The noise batch's `kcol`, computed from complex weights and
without meaning as a multiplication factor, therefore enters `kcol_avg`.
After two noise batches `KeffFissionOperator` divides by `kcol_avg`
(`keff_fission_operator.hpp`, line 55), and the static power iteration between
noise batches is normalised with the wrong value.

**Symptom.** With 10⁵ particles the run stops with "No fission neutrons were
produced". It is reproducible.

**Reproducer.** `input_files/noise_vibration.yaml` with 10⁵ particles and
more than two noise batches.

**Suggested fix.** Restore `kcol` first:

```cpp
  Tallies::instance().calc_gen_values();
  Tallies::instance().set_kcol(original_kcol);
  Tallies::instance().record_generation(avg_wgt_mag);
```

This changes only the population normalisation of the static iteration. The
noise transport divides by the input k.

## 2. First harmonic of a vibrating pin about 3 times larger than two other estimates

**Summary.** For the 2-D vibrating-pin benchmark
(`input_files/noise_vibration.yaml`) at n = 1, the thermal noise next to the
pin is about 3 times what two other estimates give. The shape agrees. **We
have not found the cause.**

**Setup.** Fix 1 applied, approximate cancellation on 170 × 170, 20 replicas
× 600 noise batches × 10⁵ particles. Thermal flux on each half of the pin
cell, normalised by the static thermal flux at the assembly centre:

| | upper half | lower half |
|---|---|---|
| Abeille | 2.288j ± 0.203 | −1.780j ± 0.210 |
| OpenMC noise mode, forward | 0.585j ± 0.137 | −0.793j ± 0.140 |
| adjoint contraction | 0.737j ± 0.003 | −0.637j ± 0.002 |
| Abeille over contraction | 3.1 (7.6σ) | 2.8 (5.5σ) |

The contraction uses the static flux, an adjoint and the perturbation. It
shares no vibration sampling with the forward calculation. It agrees with the
OpenMC forward result with no cancellation, 170 × 170 and 340 × 340. The
static fluxes of the two codes agree to a median 0.06 %.

**In one dimension Abeille is right:**

| | reference S_N | Abeille |
|---|---|---|
| one moving interface, detector | 1 | 0.973 |
| vibrating plate, two interfaces, dipole swing | 0.1262 | 0.1197 |

(The 1-D Abeille runs have a batch σ of about 13 % per bin.)

**What we could not settle.**
- The shipped input has cancellation off. That run reached only 144–150
  noise batches per replica: the dipole is 2.05j ± 0.90, between the
  contraction (0.69j, 1.5σ) and Abeille with cancellation (2.03j, 0.0σ). It
  cannot tell them apart.
- At n = 2 Abeille is also above the contraction, by 2.1σ.

**Reproducer.** The 1-D inputs are in `stage8/diag/abeille_inputs/`. The 2-D
input is the shipped one with the settings above. `stage8/diag/README.md`
has the comparison in full.
