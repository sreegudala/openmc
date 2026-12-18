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
| 1, η = 3 | 4.5 | | |
| 3 | 4 | 29 | 74 |
| 10 | 10 | 30 | 150 |
| 10, η = 3 | 5 | 31 | |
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
- **Use η = 3 for adjoints at every frequency.** It is no more expensive at
  1 and 10 Hz (arc0 4.5 ± 1.4 against 5.3 ± 1.7 node-hours at 1 Hz, 5 ± 2
  against 10 ± 3 at 10 Hz; arc3 31 ± 10 against 30 ± 10 at 10 Hz), and 3–4
  times cheaper at 30 Hz. Its means agree with the η = 1 results (within
  0.3σ).
- **Cancellation with windows is not an option** although it is 13 times
  cheaper at arc0 at 100 Hz (4.8 node-hours): the combination is biased
  (`stage9b_gate.md`, round 9).
- A node is held until the slowest replica ends, 1.05–1.1 times the mean at
  arc0 and up to 2.8 times at arc5. The figures above do not include this.

## Adjoints without windows: no usable result (LS6 array 3690531, 2026-12-17)

Five runs, 20 replicas × 50 batches × 10⁴ particles (10⁷ histories each):
arc0 and arc3 at 1 Hz without cancellation, arc0 at 30 Hz (η = 3) without
cancellation, and arc0 at 1 and 100 Hz with cancellation A.
- **The answer is missing, not just noisy.** The mean is 0.003–0.06 % of the
  windowed result, 38–132σ away. The cost model therefore gives these no
  node-hours: their σ describes the spread around almost nothing.
- **The importance does not reach the core.** At arc0, 1 Hz, 5 % of the
  tally bins score, against 52 % with windows. The summed importance is
  2000 times smaller, and the fission chains end after 20 generations,
  against about 1700–1900.
- **So the cost is not measurable at this size, only bounded.** Almost all
  of the response comes from histories rarer than about 3 in 10⁷ (none
  seen in 10⁷). Seeing 10⁴ of them, which a 1 % error needs, takes at least
  3·10¹⁰ histories, about 30 node-hours at arc0 for the transport alone.
  That is 6 times the windowed cost, and the true cost is probably far
  higher: each such history starts a long fission chain, and the bound
  assumes the rare contributions are not themselves heavy-tailed.
- This is the deep-penetration problem (55–81 cm of water between core and
  detector), which N3c already showed windows solve (FOM ×240 to ×8600).

R6 is complete: the eight tasks of `stage9/r6_tasks.txt` all ran.
