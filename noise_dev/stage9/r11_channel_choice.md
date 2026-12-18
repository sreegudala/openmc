# R11 item 5: extra channel from the static rows (v1)

Script: `stage9/r11_channel_choice.py`. Count of prior-whitened
directions (Hessian eigenvalues above 1) as ce_mg_triga's
step4d counts them: its prior (sd 0.15, 10 and 20 cm, scale 0.05),
q0 from `results/ce_source_v5`, counting noise at 1 W for 600 s
(σ0 0.092), and model error at each level. E-11's row is the
He-3 counter in its void canister (`results/incore/adjoint/E-11`).

Static signal, y0 = G q0 (relative to az90): az130 0.824, az90 1, az270 0.74, bp180_61 0.869, E-11 1.88.

## Directions, independent model error, with counting noise

| Set | 0.25 % | 0.5 % | 0.75 % | 1 % | 1.5 % | 2 % | 3 % | 4 % | 5 % |
|---|---|---|---|---|---|---|---|---|---|
| installed | 3 | 3 | 3 | 3 | 3 | 3 | 3 | 2 | 2 |
| installed + bp180_61 | 4 | 4 | 4 | 4 | 4 | 4 | 3 | 3 | 3 |
| installed + E-11 | 4 | 4 | 4 | 4 | 4 | 4 | 4 | 3 | 2 |

## Directions, structured model error, with counting noise

| Set | 0.25 % | 0.5 % | 0.75 % | 1 % | 1.5 % | 2 % | 3 % | 4 % | 5 % |
|---|---|---|---|---|---|---|---|---|---|
| installed | 3 | 3 | 3 | 3 | 3 | 3 | 3 | 2 | 2 |
| installed + bp180_61 | 4 | 4 | 4 | 4 | 4 | 4 | 3 | 3 | 3 |
| installed + E-11 | 4 | 4 | 4 | 4 | 4 | 4 | 3 | 2 | 2 |

## Directions, independent model error, model error only

| Set | 0.25 % | 0.5 % | 0.75 % | 1 % | 1.5 % | 2 % | 3 % | 4 % | 5 % |
|---|---|---|---|---|---|---|---|---|---|
| installed | 3 | 3 | 3 | 3 | 3 | 3 | 3 | 2 | 2 |
| installed + bp180_61 | 4 | 4 | 4 | 4 | 4 | 4 | 3 | 3 | 3 |
| installed + E-11 | 4 | 4 | 4 | 4 | 4 | 4 | 4 | 3 | 2 |

## Directions, structured model error, model error only

| Set | 0.25 % | 0.5 % | 0.75 % | 1 % | 1.5 % | 2 % | 3 % | 4 % | 5 % |
|---|---|---|---|---|---|---|---|---|---|
| installed | 3 | 3 | 3 | 3 | 3 | 3 | 3 | 2 | 2 |
| installed + bp180_61 | 4 | 4 | 4 | 4 | 4 | 4 | 3 | 3 | 3 |
| installed + E-11 | 4 | 4 | 4 | 4 | 4 | 4 | 3 | 2 | 2 |

## Eigenvalues at 2 % independent error, with counting noise

| Set | eigenvalues | information gain (nats) |
|---|---|---|
| installed | 52.1, 18.2, 2.86 | 4.138 |
| installed + bp180_61 | 68.7, 19.3, 9.87, 1.09 | 5.188 |
| installed + E-11 | 66.7, 31.4, 5.73, 2.72 | 5.457 |

## New part of each candidate

Fraction of the candidate's prior-whitened row outside the span
of the three installed channels' rows (1 = wholly new):

- bp180_61: 0.451
- E-11: 0.602

