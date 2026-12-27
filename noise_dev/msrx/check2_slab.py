"""Check 2 of briefs/msrnoise_crosscheck_brief.md: heterogeneous stationary
slab with a local thermal absorber, two groups, six families, reflecting
faces, isotropic scattering.

Three solvers: the branch (Monte Carlo), reference/ref_sn1d.py (S_N) and
msrnoise fv2d (diffusion, D = 1/(3 Sigma_t)). Each is critical at its own k.
Compared: dphi_g / phi0_g on 30 equal bins.

Base slab (s = 1), 30 cm: fuel A 8 | absorber region 2 (fuel A) | fuel A 6 |
moderator 5 | fuel B 9. Two series of thicker slabs:
  width  widths x s, cross sections fixed. Interface effects shrink, but the
         bulk diffusion error, of order Sigma_a / Sigma_t, does not, so the
         error need not go to zero. Reported, not gated.
  limit  widths x s with Sigma_a, slowing-down, nu Sigma_f and 1/v x 1/s^2
         (Sigma_t fixed): the asymptotic diffusion limit. The diffusion
         solution is unchanged as a function of x / s, and transport must
         approach it with an error falling as 1/s^2.

Gates and expectations: msrx/check2_log.md (committed before the runs).

    python msrx/check2_slab.py                    # deterministic
    python msrx/check2_slab.py --mc --freqs 10    # the branch at s = 1
"""
import argparse
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
for d in ("common", "reference"):
    sys.path.insert(0, str(ROOT / d))
sys.path.insert(0, str(HERE))
from noise_common import Material  # noqa: E402
from ref_sn1d import Slab  # noqa: E402
from check1_inf import (BETA, CHI_D, CHI_P, LAM, MSR_PY,  # noqa: E402
                        git_head)

WORK = HERE / "work_check2"
FREQS = [1.0, 10.0, 100.0, 1000.0]
SCALES = [1, 2, 4, 8]
EPS = 1e-2                                # dSigma_a,2 / Sigma_a,2
NBIN = 30
INV_V = np.array([1 / 1.8e7, 1 / 2.2e5])
# total, absorption, slowing-down 1 -> 2, nu-fission (before 1/k)
XS = {"A": ([0.5, 1.0], [0.003, 0.030], 0.020, [0.002, 0.045]),
      "M": ([0.6, 1.5], [0.0002, 0.006], 0.030, [0.0, 0.0]),
      "B": ([0.5, 1.0], [0.003, 0.028], 0.020, [0.002, 0.040])}
REGIONS = [(8.0, "A"), (2.0, "A"), (6.0, "A"), (5.0, "M"), (9.0, "B")]
PERT = 1                                  # index of the absorber region


def xs(name, r):
    """Cross sections with every small term scaled by r."""
    t, a, d, f = XS[name]
    t, a, f = np.array(t), np.array(a) * r, np.array(f) * r
    d = d * r
    S = np.array([[t[0] - a[0] - d, d], [0.0, t[1] - a[1]]])
    return t, a, S, f, INV_V * r


def material(name, r=1.0):
    t, _, S, f, iv = xs(name, r)
    if not f.any():
        # same families without fission, so every material has the same G, K
        return Material(t, S, iv)
    return Material.from_beta(t, S, iv, f, CHI_P, beta=BETA, lam=LAM,
                              chi_d=CHI_D)


def rscale(series, s):
    return 1 / s**2 if series == "limit" else 1.0


def dsigma(r):
    return np.array([0.0, EPS * xs("A", r)[1][1]])


# ------------------------------------------------------------- S_N

def sn(series, s, per_cm, n_ang, freqs=FREQS):
    """k, phi0 (NBIN, 2), {f: dphi/phi0 (NBIN, 2)} on the 30 bins."""
    r = rscale(series, s)
    mats = {m: material(m, r) for m in XS}
    sl = Slab([(w * s, mats[m], int(round(w * s * per_cm)))
               for w, m in REGIONS], bc=("reflective", "reflective"),
              n_angles=n_ang)
    k, phi0 = sl.eigenvalue()
    a = sum(w for w, _ in REGIONS[:PERT]) * s
    reg = (a, a + REGIONS[PERT][0] * s)
    n = sl.N // NBIN

    def bins(x):
        return x.reshape(NBIN, n, 2).mean(1)
    p = bins(phi0)
    res = {}
    for f in freqs:
        w = 2 * np.pi * f
        q = sl.perturbation_source(w, reg, d_total=dsigma(r))
        res[f] = bins(sl.solve(w, q)) / p
    return k, p, res


# ------------------------------------------------------------- msrnoise

def msr_case(series, s, per_cm, freqs=FREQS):
    r = rscale(series, s)
    M = {}
    for m in XS:
        t, a, S, f, iv = xs(m, r)
        M[m] = dict(D=list(1 / (3 * t)), v=list(1 / iv), sigma_a=list(a),
                    nu_sigma_f=list(f), scatter=S.T.tolist(),
                    chi_prompt=list(CHI_P))
    return dict(materials=M, freqs=list(freqs), perturbed_region=PERT,
                regions=[(w * s, m, int(round(w * s * per_cm)))
                         for w, m in REGIONS],
                dsigma_a=list(dsigma(r)), n_bins=NBIN,
                bin_edges=list(np.arange(NBIN + 1) * float(s)),
                precursors=[{"beta": float(b), "lambda": float(lam),
                             "chi": list(c)}
                            for b, lam, c in zip(BETA, LAM, CHI_D)])


def msr(cases):
    WORK.mkdir(exist_ok=True)
    fin, fout = WORK / "msr_in.json", WORK / "msr_out.json"
    fin.write_text(json.dumps(cases))
    env = {k: v for k, v in os.environ.items()
           if k not in ("PYTHONPATH", "VIRTUAL_ENV")}
    env.update(PYTHONDONTWRITEBYTECODE="1", OMP_NUM_THREADS="6",
               OPENBLAS_NUM_THREADS="6", OPENBLAS_CORETYPE="Haswell",
               OPENBLAS_L2_SIZE="512",
               NPY_DISABLE_CPU_FEATURES="X86_V4 AVX512_ICL AVX512_SPR")
    subprocess.run([str(MSR_PY), "-I", str(HERE / "check2_msrnoise.py"),
                    str(fin), str(fout)], check=True, env=env, cwd=WORK)
    out = []
    for c, o in zip(cases, json.loads(fout.read_text())):
        p = np.array(o["phi0"]).T
        res = {f: (np.array(o["dphi"][repr(f)]["re"])
                   + 1j * np.array(o["dphi"][repr(f)]["im"])).T / p
               for f in c["freqs"]}
        out.append((o["k"], p, res))
    return out


# ------------------------------------------------------------- main

def diff(a, b):
    """max and rms of |a - b| / |b| over bins and groups."""
    e = np.abs(a - b) / np.abs(b)
    return e.max(), np.sqrt((e**2).mean())


def deterministic(log):
    log("| series | s | f (Hz) | k S_N | k diffusion | diffusion - S_N, max "
        "| rms | S_N numerical, max | fv2d numerical, max |")
    log("|---|---|---|---|---|---|---|---|---|")
    keys = [(a, s) for a in ("limit", "width") for s in SCALES
            if not (a == "width" and s == 1)]          # s = 1 is shared
    # cells: S_N 8/cm (4/cm at s >= 4), S32; fv2d 40/cm / s
    fine = msr([msr_case(a, s, 40 / s) for a, s in keys])
    coarse = msr([msr_case(a, s, 20 / s) for a, s in keys])
    E = {}
    for (a, s), D, Dc in zip(keys, fine, coarse):
        pc = 8 if s < 4 else 4 if s < 8 else 2
        k, p, T = sn(a, s, pc, 32)
        _, _, Th = sn(a, s, pc / 2 if s > 1 else 4, 32)
        _, _, Ta = sn(a, s, pc / 2 if s > 1 else 4, 16)
        for f in FREQS:
            e, r = diff(D[2][f], T[f])
            nsn = max(diff(Th[f], T[f])[0], diff(Ta[f], Th[f])[0])
            nfv = diff(Dc[2][f], D[2][f])[0]
            E[a, s, f] = e, r, nsn, nfv
            log(f"| {a} | {s} | {f:g} | {k:.7f} | {D[0]:.7f} | {e:.3e} | "
                f"{r:.3e} | {nsn:.1e} | {nfv:.1e} |")
    log("")
    ok = True
    for f in FREQS:
        e = [E["limit", s, f][1] for s in SCALES]
        o = np.log2(np.array(e[:-1]) / np.array(e[1:]))
        good = (all(x > 0 for x in o) and 1.5 <= o[-1] <= 2.5
                and E["limit", 8, f][0] < 0.01)
        ok &= good
        log(f"limit, {f:g} Hz: rms difference "
            + ", ".join(f"{x:.2e}" for x in e) + "; order between scales "
            + ", ".join(f"{x:.2f}" for x in o)
            + f"; max at s = 8 {E['limit', 8, f][0]:.1e} -> "
            + ("PASS" if good else "FAIL"))
    inv = max(diff(fine[i][2][f], fine[0][2][f])[0]
              for i in range(1, 4) for f in FREQS)
    log(f"fv2d solution against s = 1 along the limit series (should be "
        f"unchanged): max difference {inv:.1e}")
    log("")
    log(f"Gate (msrnoise against S_N): {'PASS' if ok else 'FAIL'}")


def run_branch(f, a, log):
    import openmc
    from build import box_source, make_library, slab_model, x_mesh
    from harness import (fmt_info_correlated, run_replicas, std_correlated)
    sys.path.insert(0, str(ROOT / "stage6"))
    import run_stage6 as s6
    s6.log = log
    WORK.mkdir(exist_ok=True)
    k, _, T = sn("limit", 1, 8, 32, [f])
    ref = T[f]
    L = sum(w for w, _ in REGIONS)
    lib = WORK / f"lib_{f:g}{a.tag}.h5"
    make_library({m: material(m) for m in XS}, lib)
    # check2_log.md, amendment 1: eta = 5 from 10 Hz, cancellation from 100 Hz
    eta = a.eta or (1.0 if f < 10 else 5.0)
    cancel = f >= 100 if a.cancel is None else bool(a.cancel)
    ds = dsigma(1.0)

    def make():
        model, _ = slab_model(REGIONS, bc=("reflective", "reflective"),
                              transverse=20.0, library=lib)
        cell = list(model.geometry.root_universe.cells.values())[PERT]
        model.settings.particles = a.particles
        model.settings.batches = a.batches
        model.settings.noise = {
            "frequency": f, "eta": eta, "keff": k, "nskip": a.nskip,
            "static_inactive": a.static_inactive,
            "perturbations": [{"cells": [cell],
                               "total": list(ds / np.array(XS["A"][0]))}]}
        if cancel:
            model.settings.noise["cancellation_mesh"] = x_mesh(
                0, L, int(4 * L), transverse=20.0)
        model.settings.source = [box_source(0, L, 0, 2, transverse=20.0)]
        t = openmc.Tally(name="tl")
        t.filters = [openmc.MeshFilter(x_mesh(0, L, NBIN, transverse=20.0)),
                     openmc.NoisePhaseFilter(),
                     openmc.EnergyFilter([0.0, 1.0, 2.0]),
                     openmc.ComplexPartFilter()]
        t.scores = ["flux"]
        model.tallies = openmc.Tallies([t])
        return model
    out = run_replicas(make, WORK / f"mc_{f:g}{a.tag}", n_rep=a.reps,
                       base_seed=a.base_seed, extra=s6.read_source)
    # (rep, bin, phase, group), thermal bin first in the tally
    v = out["values"]["tl"].reshape(a.reps, NBIN, 2, 2)[..., ::-1]
    phi0 = v[:, :, 0].real
    # ratio of replica means would be biased the same way; replica ratios
    # as in stage 6b
    ratio = v[:, :, 1] / phi0
    X = ratio.reshape(a.reps, -1)
    Rf = ref.reshape(-1)
    mask = np.abs(Rf) > 0.1 * np.abs(Rf).max()
    ok, info = std_correlated(X, Rf, mask, significance=3)
    log(f"  {f:g} Hz (eta {eta:g}{', cancellation' if cancel else ''}): "
        f"{'PASS' if ok else 'FAIL'} (STD-C) {fmt_info_correlated(info)}")
    m = X.mean(0)
    sd = np.hypot(X.real.std(0, ddof=1), X.imag.std(0, ddof=1)) / a.reps**0.5
    q = m[mask] / Rf[mask]
    log(f"    {mask.sum()} of {mask.size} entries gated; relative sigma "
        f"median {np.median(sd[mask] / abs(Rf[mask])):.1e}; difference to "
        f"S_N max {np.abs(np.abs(q) - 1).max():.2e}, "
        f"{np.degrees(np.abs(np.angle(q))).max():.2f} deg")
    lo = sum(w for w, _ in REGIONS[:PERT])
    b = slice(int(lo), int(lo + REGIONS[PERT][0]))
    src = np.array([e["source"][0] for e in out["extras"]])
    ok_s = s6.source_check(f"{f:g} Hz", src, -ds[1] * phi0[:, b, 1].sum(1))
    ex = out["extras"]
    sk = np.concatenate([e["static_k"][a.static_inactive:] for e in ex])
    log(f"    static k {sk.mean():.5f} (S_N {k:.6f}); generations/batch "
        f"{np.mean([e['gens'] for e in ex]):.0f}; wall per replica "
        f"{out['times'].mean():.0f} s")
    np.savez(HERE / f"check2_mc_{f:g}{a.tag}.npz", ratio=ratio, phi0=phi0,
             ref=ref, src=src, times=out["times"], k=k, eta=eta)
    return ok and ok_s


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--mc", action="store_true")
    p.add_argument("--freqs", default="1,10,100,1000")
    p.add_argument("--reps", type=int, default=20)
    p.add_argument("--particles", type=int, default=10000)
    p.add_argument("--batches", type=int, default=20)
    p.add_argument("--nskip", type=int, default=20)
    p.add_argument("--static-inactive", type=int, default=200)
    p.add_argument("--base-seed", type=int, default=61001)
    p.add_argument("--eta", type=float, default=None)
    p.add_argument("--cancel", type=int, default=None, help="1 on, 0 off")
    p.add_argument("--tag", default="")
    a = p.parse_args()
    L = []

    def log(s=""):
        print(s, flush=True)
        L.append(s)
    if not a.mc:
        log("# Check 2: S_N against msrnoise fv2d (diffusion)")
        log("")
        deterministic(log)
        (HERE / "check2_deterministic.md").write_text("\n".join(L) + "\n")
        return
    for f in [float(x) for x in a.freqs.split(",")]:
        L.clear()
        log(f"# Check 2: branch at {f:g} Hz")
        log("")
        log(f"{a.reps} replicas x {a.batches} batches x {a.particles} static "
            f"particles (nskip {a.nskip}, static_inactive "
            f"{a.static_inactive}), base seed {a.base_seed}; host "
            f"{os.uname().nodename}, NOISE_THREADS "
            f"{os.environ.get('NOISE_THREADS', 'default')}, OpenMC "
            f"{git_head(ROOT.parent)}")
        ok = run_branch(f, a, log)
        log(f"Gate {f:g} Hz: {'PASS' if ok else 'FAIL'}")
        (HERE / f"check2_mc_{f:g}{a.tag}.md").write_text("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
