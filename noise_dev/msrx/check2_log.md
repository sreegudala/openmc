# msrnoise cross-check: Check 2, heterogeneous slab

Brief `briefs/msrnoise_crosscheck_brief.md`. msrnoise `365de00`, unmodified.
Conventions as in `check1_log.md`. Written 2026-12-26, before any Check 2
result.

**msrnoise route.** The brief found the stationary per-cell assembly only as
the private `fv2d._stagnant_block`. There is a public route to it, critical
static solve included: `fv2d.system_2d(grid, 0.0, 'open', cells=...)` with
reflecting faces, then `fv2d.solve(sys2, omega, source_n=...)`.

**Case** (`check2_slab.py`). Two groups, six families (Check 1's β, λ, χ),
isotropic scattering, reflecting faces, 30 cm: fuel A 8 | absorber region 2
(fuel A) | fuel A 6 | moderator 5 | fuel B 9. Σt = 0.5–1.5 /cm, Σa/Σt ≤ 3 %.
Perturbation δΣa,2/Σa,2 = 1e-2 in the absorber region; the response is
linear in it. Each solver is critical at its own k.

**What the brief's expectation needs.** "The diffusion error should fall as
the features get wider in mean free paths" holds in the asymptotic diffusion
limit, not for fixed cross sections: there the interface effects shrink but
a bulk error of order Σa/Σt remains. So two series, s = 1, 2, 4, 8:

- `limit`: widths × s; Σa, slowing-down, νΣf and 1/v × 1/s². The diffusion
  solution is unchanged in x/s and transport must approach it as 1/s².
- `width`: widths × s only. Reported. Expected to level off, not to vanish.

**Gates, fixed now.**

1. msrnoise against S_N, `limit` series, each of 1, 10, 100, 1000 Hz, on
   δφ_g/φ0,g in 30 bins: the rms relative difference falls at every step,
   the order between s = 4 and 8 is 1.5–2.5, and the maximum at s = 8 is
   below 1 %. S_N and fv2d numerical errors are logged and must be well
   below the difference for this to mean anything.
2. Branch against S_N at s = 1 (the most transport-like slab), same
   frequencies: STD-C at 3σ (2 %, 1°) on the entries above 10 % of the
   largest |δφ/φ0|, 20 replicas, and the sampled-source integral within
   |z| < 3. η = 1 below 100 Hz, 3 at 100 Hz, 5 with cancellation on 0.25 cm
   bins at 1000 Hz (brief R1's setting).

## Deterministic result (2026-12-26, WSL, 14 threads; commit `0634d071e`)

`check2_deterministic.md`. **Gate 1 passed at all four frequencies.**

| f (Hz) | rms difference at s = 1, 2, 4, 8 | order between scales | max at s = 8 |
|---|---|---|---|
| 1 | 2.9e-3, 7.7e-4, 1.9e-4, 4.5e-5 | 1.91, 1.99, 2.09 | 6.5e-5 |
| 10 | 3.6e-3, 9.7e-4, 2.5e-4, 5.9e-5 | 1.90, 1.98, 2.06 | 8.8e-5 |
| 100 | 5.1e-3, 1.4e-3, 3.7e-4, 8.9e-5 | 1.85, 1.95, 2.05 | 3.0e-4 |
| 1000 | 1.7e-2, 4.8e-3, 1.3e-3, 3.2e-4 | 1.82, 1.92, 2.02 | 1.1e-3 |

- In the diffusion limit msrnoise and S_N converge to each other at second
  order, as the theory requires. msrnoise's own solution is the same at
  every s to 1.5e-14.
- The S_N error is 4 to 60 times smaller than the maximum difference. At
  s = 8 it is the largest share (up to 1/4), so the last order is less
  certain than the others.
- At s = 1 diffusion is within 0.4 % (1 Hz) to 5.4 % (1000 Hz) of S_N. The
  largest error is in the absorber region itself.

**`width` series: my prediction was only partly right.** I expected the
error to level off. It does at 1 Hz (rms 2.9e-3, then 2.6e-4 to 2.8e-4).
At 100 and 1000 Hz the maximum over all bins grows with width, to 4 % and
19 % at s = 8. The growth is in bins where the response has already
fallen by a factor of about 100 or more from its peak (s = 4, 1000 Hz:
1 to 2 % up to bin 16, 10 % at bins 23 to 29, where the response is 1e-3
to 1e-4 of the peak). In bins above 10 % of the peak the maximum falls
with width: 5.4, 2.8, 1.8 % at 1000 Hz and 1.6, 1.0, 0.6 % at 100 Hz
(s = 1, 2, 4). What makes the far bins worse was not isolated. At s = 8
and 1000 Hz the S_N solution itself is only good to 3.7 %.

So the brief's "should fall as the features get wider" holds where the
response is large, and everywhere in the `limit` series. It is not a
usable test on every bin at fixed cross sections.

## Amendment 1 (2026-12-26, before any production run): η and cancellation

The η table above was carried over from other cases and is wrong for this
slab. Smoke runs (4 × 2 × 1000 particles) showed 100 Hz at η = 3
diverging: Σ|w| grew about 1 % per generation. The copies add growth of
about ωℓ/(2η) per generation, against a margin of about β = 0.65 %, and
the lifetime ℓ is longer here than in Check 1. Growth rates of Σ|w| from
short probes (1500 particles, up to 60 s each):

| f (Hz) | η | cancellation | rate per generation |
|---|---|---|---|
| 10 | 1 | no | −0.0004 (nearly critical) |
| 10 | 5 | no | −0.0036 |
| 100 | 10 | no | −0.0039 |
| 100 | 20 | no | −0.0069 |
| 100 | 3 | yes | −0.020 |
| 100 | 5 | yes | −0.012 |

New settings: **1 Hz η = 1; 10 Hz η = 5; 100 and 1000 Hz η = 5 with
cancellation on 0.25 cm bins.** No weight windows are used, so the stage
9b rule on cancellation does not apply. Particles 10000 per batch (the
default was 20000; the log had fixed only the 20 replicas): the smoke
scales to 0.2 to 0.35 % per bin, under the 0.67 % the gate needs to judge
a bin's amplitude (0.33° for its phase). Gate 2 is unchanged.

The smoke runs printed comparisons with S_N on 4 replicas of 2000 to 4500
particles each. They were used to see that every case ends and to size
the runs, and are not kept as results. Production seeds are different (`check2_tasks.txt`).
