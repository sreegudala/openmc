# msrnoise cross-check: conventions and Check 1

Brief `briefs/msrnoise_crosscheck_brief.md` (2026-12-26). msrnoise 0.4.1,
commit `365de00` (`~/msrnoise`, its own `.venv`, Python 3.12.3; not
modified, nothing installed into the noise-branch environment). Machine:
WSL2, Intel Core Ultra 7 255H, 14 threads.

## Smoke test (2026-12-26, WSL)

Run from `~/msrnoise` with the brief's environment, output directories
outside msrnoise (`msrx/work_smoke/`, not committed). `run_case
t1_flowing_slab_1g` exit 0; `run_tfm v5_fv_manufactured_1g` exit 0;
`pytest tests/test_operators.py tests/test_fv2d_regions.py` 108 passed
(cache provider off, no bytecode written). `git status` of msrnoise is the
same before and after.

## Conventions

Each line confirmed in the code, not taken from the brief.

| Item | Branch (where) | msrnoise 365de00 (where) | Match |
|---|---|---|---|
| Harmonic sign | ĝ(ω) = ∫g e^{−iωt}dt, so d/dt → +iω: +iω/v and λ/(λ+iω) (`src/noise.cpp` delayed factor `lam / cplx(lam, omega)`, design doc §1.1, `reference/noise_common.py`) | "exp(+i omega t), s = i omega" (`uzero.py` docstring, TFM manifest); `s/v` on the diagonal, `lam/(lam+s)` (`uzero._delayed_fission`) | yes |
| Group order | index 0 fastest (`build.group_edges`: group g in (G−1−g, G−g] eV; OpenMC MG order) | index 0 fastest (brief; `chi_prompt` = [1, 0] style data) | yes |
| Scatter storage | `scatter[g_in, g_out]` (OpenMC MGXS; `noise_common.Material`) | `scatter[to, from]` (`flowing._neutron_block`: off-diagonal −scatter[g, h] is h → g) | **transposed**: pass `SCAT.T` |
| Removal | Σt,g − Σ_g' scatter[g, g'] in the operator diag(Σt) − Sᵀ; self-scatter on both sides | σa,g + Σ_{g'≠g} scatter[g', g]; self-scatter left out | equivalent; σa = Σt − row sum of the branch matrix |
| Fission data | prompt νΣf and delayed νΣf per family stored separately (`make_library`: `set_prompt_nu_fission`, `set_delayed_nu_fission`), χ_p and χ_d per family | total `nu_sigma_f`, prompt (1 − Σ_i β_ih) of it with `chi_prompt`, delayed β_ih of it with χ_i | equivalent when νΣf_p = (1−β)νΣf, νΣf_d,i = β_i νΣf (`Material.from_beta`) |
| Frequency | `noise.frequency` in Hz (`settings.cpp`: ω = 2πf) | ω in rad/s | **units differ**: pass ω = 2πf |
| Speed | `inverse-velocity` (s/cm) | `v` (cm/s) | pass 1/v |
| Criticality | every fission term (prompt and delayed) divided by `noise.keff`; here the closed-form k | `uzero` has none: the data must be critical. (`fv2d` has a critical eigen-solve, private `_criticality`, and allows stagnant columns; relevant to Check 2, not used here.) Here νΣf is scaled by s from msrnoise's own ω = 0 block, det(A0 + s A1) = 0, k = 1/s (`check1_msrnoise.py`) | equivalent; k agrees to 12 digits |
| Noise source | relative amplitude δΣt,g/Σt,g per region (`'total'` perturbation); source −δΣt ψ0 sampled from the static generation | absolute volume source `source_n` on the right of Aφ = q | pass q_g = −δΣa,g φ0,g |
| Response | δφ/φ0 from the same static generation (NoisePhaseFilter) | δφ from a fixed-source solve; φ0 from the null vector | compare δφ_g/φ0,g |

No convention mismatch that needs a code change. Two are representational
(scatter transposed, Hz against rad/s) and are converted in
`check1_inf.msrnoise_case`; msrnoise needs D only for leakage, which is
zero for the flat infinite-medium solution (D = 1/(3Σt) is passed).

**The comparison detects each of them.** With the case passed to `uzero`
wrongly, at 0.1, 10, 1000 Hz:

| Error | k | max relative difference in δφ/φ0 |
|---|---|---|
| scatter not transposed | 0.705 (true 1.067) | 0.68, 0.68, 0.32 |
| ω passed in Hz | 1.067 | 1.0, 0.17, 5.1 |
| opposite harmonic sign (complex conjugate) | 1.067 | 0.7, 0.5, 2.0 |

## Check 1: infinite medium, two groups, six families

**Case** (`check1_inf.py`). Σt = (0.30, 0.80) /cm; scatter[in, out] =
[[0.270, 0.020], [0.002, 0.660]] (down 0.020, up 0.002, so a transposition
changes the answer); νΣf = (0.006, 0.180) before 1/k; v = (1.8e7, 2.2e5)
cm/s; χ_p = (1, 0); six Keepin U-235 families with the branch's TRIGA β
(β = 0.00715); delayed spectra differ per family, χ_d,j = (1 − 0.005(j+1),
0.005(j+1)). Perturbation: δΣa,2/Σa,2 = 1e-3 (thermal group only; δΣt,2 =
δΣa,2, scatter and fission unchanged).

**Routes.** (1) Closed form: scalar 2×2 algebra, delayed neutrons folded
into χ_g(ω), Cramer's rule, k from det(L − χνΣfᵀ/k) = 0, written apart from
`ref_inf`'s matrix code. (2) `reference/ref_inf.py`. (3)
`msrnoise.uzero.solve_coupled`, 4 cells of 1 cm, reflecting faces, run by
msrnoise's venv in a subprocess (`check1_msrnoise.py`, imports only numpy,
scipy and msrnoise). (4) The branch, below.

**Deterministic result** (`check1_deterministic.md`): k = 1.067338130337
and φ0,2/φ0,1 = 0.142884795498 by all three. δφ_g/φ0,g at 0.001, 0.1, 1,
10, 100, 1000, 10⁴ Hz: `ref_inf` within 3.6e-13 of the closed form,
`uzero` within 4.3e-11 (largest at 0.001 Hz, where the response is 1/ω
and k's last digits show; 1e-13 or less from 1000 Hz). The brief's earlier
4e-13 was for a different data set.

**Branch.** Same material as an MGXS library, a 20 cm reflecting box,
static generations with the source −δΣt ψ0 sampled in the last one
(stage 6a's setup), group fluxes tallied with NoisePhaseFilter. 20
replicas × 20 batches × 2000 static particles, nskip 20, 200 static
inactive generations; η = 1 below 100 Hz, 3 at 100 Hz, 5 from 1000 Hz.
From 1000 Hz the generation game diverges without cancellation (smoke:
growth guard at generation 417 at 1000 Hz and 26 at 10⁴ Hz with η = 5), so
cancellation is on there with a 4-bin mesh (exact in an infinite medium; no
weight windows, so the stage 9b rule does not apply). Frequencies 0.1, 1,
10, 100, 1000, 10⁴ Hz; 0.001 Hz is left to the deterministic routes (the
generation game is critical as ω → 0).

**Gate** (fixed before the runs): per frequency, STD at 3σ (2 %, 1°) on
δφ_g/φ0,g of both groups against the closed form, and the sampled-source
integral within |z| < 3 of −δΣa,2 φ0,2. LS6 array (`check1_tasks.txt`).

## Check 1 result (2026-12-26): passed, 6/6

LS6 array `check1` (6 tasks, exit 0, about 0.5 node-hours in all), OpenMC
branch at `5af9fa08b`, 20 replicas in parallel with 12 threads each. Logs:
`check1_mc_<f>.md`; joint statistics: `check1_summary.md`
(`check1_summary.py`).

| f (Hz) | η | group 2 δφ/φ0, branch | closed form | max amplitude error | max phase error | max \|z\| | source z | Hotelling p |
|---|---|---|---|---|---|---|---|---|
| 0.1 | 1 | −0.13366 + 0.04976i | −0.13478 + 0.04969i | 0.76 % | 0.18° | 1.92 | −0.12 | 0.15 |
| 1 | 1 | −0.11339 + 0.01137i | −0.11373 + 0.01169i | 0.32 % | 0.14° | 1.53 | +0.65 | 0.32 |
| 10 | 1 | −0.10597 + 0.02751i | −0.10581 + 0.02731i | 0.32 % | 0.09° | 0.96 | +1.03 | 0.86 |
| 100 | 3 | −0.01546 + 0.03896i | −0.01559 + 0.03893i | 0.06 % | 0.18° | 0.95 | −0.35 | 0.75 |
| 1000 | 5, canc. | (−1.769 + 45.127i)e-4 | (−1.848 + 45.106i)e-4 | 0.05 % | 0.10° | 0.74 | −2.44 | 0.97 |
| 10⁴ | 5, canc. | (−0.054 + 4.526i)e-4 | (−0.059 + 4.523i)e-4 | 0.20 % | 0.11° | 1.43 | +0.05 | 0.72 |

- Amplitude and phase errors are the larger of the two groups. Hotelling's
  T² uses the replica covariance, since the two groups move together. All
  six frequencies combined (Fisher): p = 0.81.
- δF/F0 agrees with the closed form within 0.8 %, every |z| ≤ 1.8.
- The ratio of the two groups' responses, in which the common amplitude
  cancels, agrees within 1σ at every frequency. This is the part that sees
  the two-group structure; the ratio differs from 1 by under 1 % up to
  100 Hz, so there the test is mostly of the common amplitude.
- The source integral at 1000 Hz (z = −2.44) is the largest deviation in
  the set and inside the gate; among six it is expected about one time in
  twelve.

**Reading.** The branch, `ref_inf`, msrnoise's `uzero` and the closed form
agree. The deterministic three agree to 4e-11, the branch within its
statistics (0.3–0.8 % up to 10 Hz, better above). This checks the
frequency-domain neutron balance with six delayed families and their
spectra. It does not test leakage, transport or interfaces (Check 2), nor
anything with flowing fuel. Checks 2 and 3 are not started.
