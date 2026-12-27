# Draft request to O. Chvala (msrnoise)

Draft for the user to edit and send. Nothing has been sent. Based on
msrnoise v0.4.1, commit `365de00`.

---

Subject: msrnoise: TFM exports for a TRIGA cross-check

We are comparing our frequency-domain neutron-noise solver for OpenMC
(multigroup Monte Carlo, complex weights) with msrnoise. Results so far:

- Infinite medium, 2 groups, 6 delayed families: `uzero.solve_coupled`
  agrees with the closed form to 4e-11 from 0.001 Hz to 10 kHz, and our
  solver agrees within its statistics.
- Stationary two-group slab with a local absorber: `fv2d` against a 1-D
  S_N code. In the asymptotic diffusion limit the difference falls at
  second order, to 0.1 % or less from 1 Hz to 1 kHz. Our Monte Carlo runs
  for this case are still to come.
- `TRIGA-OpenMC_v0`, static, ENDF/B-VII.1: k = 0.99464 ± 0.00068, against
  your 0.99473. IFP β_eff and Λ_eff agree within 1σ, but our run is short
  (3 % on β_eff).

Next we would like to compare the TRIGA frequency response with your TFM
case `configs/tfm/triga_h_R1.yaml`: modes `src`, `nu`, `nu_lower` and
`nu_upper`, detector `production`. The exports behind it are not in the
release.

1. **Outputs.** Could you share the `run_tfm` output of `triga_h_R1`: K(ω)
   for those modes with its uncertainty bands, and the static products?
   If size allows, the 20 replica exports and the kernel set FS_1 to FS_4
   on R1 would let us run `run_tfm` ourselves.
2. **Build.** The docs give `407ddfefc` (`tfm-tallies-p7b`) as the build of
   record for these runs. Is that right, and is it still the commit to use
   if we need to rerun?
3. **k.** What are the mean k and its standard error over the 20 replicas?
   The docs also record that stock OpenMC 0.15.3 gives a k about 1420 pcm
   higher than develop on this deck. Has the cause been found since?
4. **Stationary media.** For the slab we used `fv2d.system_2d` with
   `cells=...`, a zero speed in every column, `inlet='open'` and reflecting
   faces, then `fv2d.solve` with `source_n`. Is that the intended public
   route for a critical stationary problem?
5. **Use.** We would like to use the comparison in a methods paper planned
   for March 2027. How would you like the TFM results to be cited, and may
   they appear before your own TFM paper does?
