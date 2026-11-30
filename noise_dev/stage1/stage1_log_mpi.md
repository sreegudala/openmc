# Stage 1 results

| check | result | detail |
|---|---|---|
| 1d-mpi 1 vs 4 ranks: non-noise control (fission on) | PASS | max rel diff 3.9e-15 |
| 1d-mpi 1 vs 4 ranks: slab, fission on, noise at 0 Hz | PASS | max rel diff 8.1e-15 |
| 1d-mpi 1 vs 4 ranks: slab, complex weights | PASS | max rel diff 3.3e-15 |
| 1d-mpi 1 vs 4 ranks: cube 1 Hz, cancellation and bank roulette | PASS | tallies max rel diff 9.1e-13; gen_sum_abs_wgt, gen_n_sites, gen_n_batches max rel diff 7.0e-14 |
| 1d-mpi 1 vs 4 ranks: cube 1 Hz, cancellation and weight windows | PASS | tallies max rel diff 1.0e-13; gen_sum_abs_wgt, gen_n_sites, gen_n_batches max rel diff 5.3e-14 |
| 1d-mpi sampled noise source refuses 4 ranks | PASS | fatal error as documented |
