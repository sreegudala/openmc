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
