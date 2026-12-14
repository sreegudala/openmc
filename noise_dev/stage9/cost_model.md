# Cost model for pool-detector adjoints (brief R6, 2026-12-14)

`stage9/cost_model.py` → `stage9/stage9b_log_cost.md` (every case, with
errors). Node-hours on one LS6 node (20 replicas at once) for a 1 % standard
error on |δd|, scaled as T σ² from the 9b runs. A 20-replica σ is itself
known to 16 %, so each figure carries about ±32 %. η is 1 up to 30 Hz and 3
at 100 Hz unless stated.

## Windows, no cancellation (the unbiased setting)

| f (Hz) | arc0, 55.8 cm | arc3, 70.8 cm | arc5, 80.8 cm |
|---|---|---|---|
| 0.1 | 10 | 75 | 400 |
| 0.3 | 7 | 33 | 210 |
| 1 | 5 | 24 | 150 |
| 3 | 4 | 29 | 74 |
| 10 | 10 | 30 | 150 |
| 30, η = 1 | 15 | 28 and 91 (two runs) | 340 and 420 |
| 30, η = 3 | 5 | 29 | 95 |
| 100, η = 3 | 61 | 160 | 980 |

## Forward, cancellation A (one run gives all 12 detectors)

| f (Hz) | arc0 | arc3 | arc5 | det0 | det3 | det5 |
|---|---|---|---|---|---|---|
| 1 | 0.7 | 1.7 | 2.7 | 0.6 | 4.8 | 17 |
| 30 | 0.3 | 1.1 | 4.1 | 0.4 | 4.2 | 54 |
| 100 | 0.7 | 4.5 | 18 | 1.9 | 24 | 97 |

## What it means for Aim 4

- **One source: run the forward.** It is 8–80 times cheaper than one adjoint
  to the same precision at arc0, and one run covers every detector.
- **An adjoint pays off only when it replaces many forwards.** At 1 Hz it
  breaks even at about 8 source positions for arc0, 14 for arc3 and 56 for
  arc5 (the ratio of the costs above, each uncertain by about 45 %).
- **σ = 1 % is expensive far out.** At arc5 it is 74–980 node-hours per
  frequency. Cost falls as 1/σ²: at σ = 3 % it is 9 times less.
- **η = 3 is worth using at 30 Hz:** 3 times cheaper at arc0 and about 4
  times at arc5, from one run each.
- **Cancellation with windows is not an option** although it is 13 times
  cheaper at arc0 at 100 Hz (4.8 node-hours): the combination is biased
  (`stage9b_gate.md`, round 9).
- A node is held until the slowest replica ends, 1.05–1.1 times the mean at
  arc0 and up to 2.8 times at arc5. The figures above do not include this.

## Not measured yet

- **Adjoints without windows,** with and without cancellation. No TRIGA run
  exists. The second-moment radius is above 1 in all but four materials
  (`prep9b/n5_log.md`), so a σ from 20 replicas may itself be unreliable.
- **η = 3 at 1 and 10 Hz.**

`stage9/r6_tasks.txt` has eight short LS6 tasks for these (an estimated 1–3
hours each).
