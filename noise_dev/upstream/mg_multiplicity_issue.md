# Draft issue: MG scattering multiplicity is counted twice when it varies along a row

Draft for openmc-dev/openmc. **Not yet posted.**

## Summary

In multigroup mode, `ScattData` samples the outgoing group from the
normalized `scatter_matrix` row, which is the ν-scatter matrix (νΣs =
Σs·M, the form `openmc.mgxs` exports). It then multiplies the weight by
`multiplicity_matrix[g][g']` (`ScattDataLegendre::sample`,
`ScattDataHistogram::sample` and `ScattDataTabular::sample` in
`src/scattdata.cpp`).

The expected weight leaving group g for g′ per scattering collision is
therefore

    Σs(g) · νΣs(g→g′)/νΣs(g) · M(g→g′)

when it should be νΣs(g→g′). The two agree only when M is constant along
the row. With (n,2n), where M is larger for the down-scatter entries, the
multiplicity is effectively counted twice.

## Reproducer

`mg_multiplicity_repro.py` sets up two groups in an infinite medium, with
`total` = absorption + true scatter. Fast-group scatter has M = 1 to the
fast group and M = 2 to the thermal group.

| | k∞ |
|---|---|
| analytic (νΣs transfer) | 1.60000 |
| analytic, with the outgoing group from the νΣs row and weight × M | 1.80000 |
| OpenMC (develop, 20000 × 100 active) | 1.80081 ± 0.00081 |

## Impact in a real library

A 70-group TRIGA library from `openmc.mgxs` has 142 rows with
row-varying M. The fuel reaches M = 1.18 because of (n,2n) on the
heavy nuclides. The eigenvalue comes out 9.2 ± 1.0 pcm high: 1.001484
against 1.001392 with the workaround below.

## Workaround

Replace each row's multiplicity with its constant row value

    c_g = Σ_g′ νΣs(g→g′) / Σ_g′ (νΣs(g→g′)/M(g→g′)) = νΣs(g)/Σs(g)

and keep the `scatter_matrix` unchanged. With M constant on the row,
sampling from the νΣs row and multiplying by c_g reproduces the νΣs
transfer exactly.

## Possible fix

Sample the outgoing group from the true-scatter row, νΣs(g→g′)/M(g→g′)
normalized, and keep the weight factor M(g→g′). `energy[gin]` is also
used by `ScattData::get_xs` (`val *= energy/mult` for the scatter score),
so a separate sampling CDF is probably cleaner than changing `energy`.
