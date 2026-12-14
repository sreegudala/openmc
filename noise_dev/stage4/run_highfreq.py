"""High-frequency limit on the Stage 4 slabs (brief R1, design doc amendment
2026-12-14).

hf1  the 4a slab (one group, 60 cm, k = 1, unit source in [14, 15]);
hf2  the 4b slab (two groups, fuel/water mixture, k = 0.998, thermal source
     in one 5 cm cell);
each at 1, 3 and 10 kHz against ref_sn1d. At these frequencies the
collision scheme diverges without cancellation, so cancellation is on, with
0.25 cm bins (1 cm bins bias hf1 at 10 kHz by up to 1.3 deg, pilot scan).

Gate, per case: STD-C on the bins with |dphi| > 10 % of its maximum (2 %,
1 deg), and the S_N reference converged to 0.2 % and 0.1 deg.
Logged: distance of the response from the non-multiplying one (the same S_N
with nu = 0), which must fall toward zero as 1/omega.

    python stage4/run_highfreq.py [--pilot]"""

import argparse
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run_stage4 as s4  # noqa: E402
from run_stage4 import (Material, Slab, make_library,  # noqa: E402
                        mat_4a, mix_4b, run_replicas, x_mesh)

FREQS = (1000.0, 3000.0, 10000.0)


def no_fission(m):
    return Material(total=m.total, scatter=m.scatter, inv_v=m.inv_v)


def case(name):
    """regions, x0, groups, source region, spectrum, tally bins."""
    if name == "hf1":
        return mat_4a(), 60.0, 1, (14.0, 15.0), [1.0], 60
    return mix_4b(), None, 2, (-10.0, -5.0), [0.0, 1.0], None


def reference(mat, width, per_cm, n_angles, src, spec, freqs, edges):
    """k and bin-averaged (nbin, G) responses, with and without fission."""
    sl = Slab([(width, mat, int(width * per_cm))], x0=-width / 2,
              n_angles=n_angles)
    k, _ = sl.eigenvalue()
    s0 = Slab([(width, no_fission(mat), int(width * per_cm))], x0=-width / 2,
              n_angles=n_angles)
    s0.k = k
    out, out0 = {}, {}
    for f in freqs:
        w = 2 * np.pi * f
        out[f] = s4.bin_to_mesh(
            sl, sl.solve(w, sl.isotropic_source(src, spec)), edges)
        out0[f] = s4.bin_to_mesh(
            s0, s0.solve(w, s0.isotropic_source(src, spec)), edges)
    return k, out, out0


def worst(a, b, mask):
    q = a[mask] / b[mask]
    return np.abs(np.abs(q) - 1).max(), np.degrees(np.abs(np.angle(q))).max()


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--pilot", action="store_true")
    p.add_argument("--cases", default="hf1,hf2")
    p.add_argument("--freqs", default=",".join(f"{f:g}" for f in FREQS))
    p.add_argument("--reps", type=int, default=20)
    p.add_argument("--particles", type=int, default=20000)
    p.add_argument("--batches", type=int, default=20)
    p.add_argument("--eta", type=float, default=5.0)
    p.add_argument("--cancel-per-cm", type=int, default=4)
    p.add_argument("--tag", default="")
    p.add_argument("--base-seed", type=int, default=1)
    a = p.parse_args()
    tag = a.tag or ("_pilot" if a.pilot else "")
    if a.pilot:
        a.base_seed = 900001
    freqs = [float(x) for x in a.freqs.split(",")]
    work = HERE / f"work_hf{tag}"
    work.mkdir(exist_ok=True)
    gate = []
    for name in a.cases.split(","):
        mat, width, G, src, spec, nb = case(name)
        if width is None:
            width = 100.0                     # 4b's critical width
        nb = nb or int(width)
        edges = np.linspace(-width / 2, width / 2, nb + 1)
        # reference: 16 cells/cm, S64; its convergence: 8 cells/cm, S32
        k, ref, ref0 = reference(mat, width, 16, 64, src, spec, freqs, edges)
        _, coarse, _ = reference(mat, width, 8, 32, src, spec, freqs, edges)
        # one source particle over the source region, tally per bin volume
        scale = (edges[1] - edges[0]) / (src[1] - src[0])
        for r in (ref, ref0, coarse):
            for f in r:
                r[f] = r[f] * scale
        s4.log(f"{name}: {G} group(s), {width:g} cm, S_N k = {k:.8f}")
        lib = work / f"lib_{name}.h5"
        make_library({"m": mat}, lib)
        for f in freqs:
            R = ref[f][:, ::-1].reshape(-1)          # ascending energy
            m = np.abs(R) > 0.1 * np.abs(R).max()
            ea, ep = worst(coarse[f][:, ::-1].reshape(-1), R, m)
            # source group only: without fission the 4b source reaches no
            # other group
            d0 = abs(ref[f].sum(0)[G - 1] / ref0[f].sum(0)[G - 1] - 1)
            s4.log(f"  {f:g} Hz: {m.sum()} gated bins; S_N coarsening "
                   f"changes them by <= {ea:.2e}, {ep:.3f} deg; fission "
                   f"changes the source-group slab integral by {d0:.4f}")
            cm = x_mesh(edges[0], edges[-1], int(width * a.cancel_per_cm))
            out = run_replicas(
                lambda: s4.noise_model(
                    lib, [(width, "m")], -width / 2, G, f, a.eta, k, src,
                    G - 1, nb, a.particles, a.batches,
                    noise_extra={"cancellation_mesh": cm}),
                work / f"{name}_{f:g}", n_rep=a.reps, base_seed=a.base_seed)
            vals = out["values"]["tl"].reshape(a.reps, -1)
            ok, mean, sre, sim, _ = s4.check(f"{name} {f:g} Hz (eta "
                                             f"{a.eta:g})", vals, R)
            x = vals.sum(1) / R.sum()
            s4.log(f"    integral / S_N - 1: {x.real.mean() - 1:+.5f} +- "
                   f"{x.real.std(ddof=1) / len(x)**.5:.5f} (Re), "
                   f"{x.imag.mean():+.5f} +- "
                   f"{x.imag.std(ddof=1) / len(x)**.5:.5f} (Im)")
            rel = np.hypot(sre, sim)[m] / np.abs(R[m])
            s4.log(f"    relative sigma in the gated bins: median "
                   f"{np.median(rel):.2e}, max {rel.max():.2e}; T "
                   f"{out['times'].sum():.0f}s")
            gate.append((f"{name} {f:g} Hz",
                         bool(ok and ea < 2e-3 and ep < 0.1)))
            if not a.pilot:
                np.savez(HERE / f"stage4_{name}_{f:g}Hz{tag}.npz", vals=vals,
                         ref=R, ref_nofission=ref0[f][:, ::-1].reshape(-1),
                         mask=m, edges=edges, k=k, eta=a.eta,
                         times=out["times"])
    nok = sum(ok for _, ok in gate)
    s4.log(f"\nHigh-frequency limit: {nok}/{len(gate)} gate checks passed")
    for n, ok in gate:
        if not ok:
            s4.log(f"  FAILED: {n}")
    (HERE / f"stage4_log_highfreq{tag}.md").write_text(
        "# High-frequency limit\n\n```\n" + "\n".join(s4.LOG) + "\n```\n")


if __name__ == "__main__":
    main()
