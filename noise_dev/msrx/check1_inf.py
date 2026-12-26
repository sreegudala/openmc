"""Check 1 of briefs/msrnoise_crosscheck_brief.md: infinite medium, two
groups, six delayed families, stationary fuel, uniform dSigma_a in the
thermal group only.

Four routes to dphi_g / phi0_g:
  closed  scalar 2x2 algebra written here, independent of ref_inf's matrix
          code (delayed neutrons folded into chi_g(omega), Cramer's rule,
          k from the quadratic det(L - P / k) = 0);
  ref_inf reference/ref_inf.py (the branch's infinite-medium operator);
  uzero   msrnoise.uzero.solve_coupled on a reflecting slab, run with
          msrnoise's venv (check1_msrnoise.py; made critical from its own
          omega = 0 block);
  branch  OpenMC noise mode (--mc): reflecting box, static generations,
          sampled source -dSigma_t psi_0 ('total' perturbation in group 2),
          20 replicas, gated with STD at 3 sigma (2 %, 1 deg).

Conventions (msrx/check1_log.md): exp(+i omega t) in both codes; group 0
fast; branch scatter[in, out], msrnoise scatter[to, from]; branch takes Hz,
msrnoise rad/s; branch divides all fission by noise.keff, msrnoise data are
scaled to critical.

    python msrx/check1_inf.py                  # deterministic routes
    python msrx/check1_inf.py --mc --freqs 1   # plus the branch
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
sys.path.insert(0, str(ROOT / "common"))
sys.path.insert(0, str(ROOT / "reference"))
from noise_common import Material  # noqa: E402
from ref_g0 import KEEPIN_U235_LAMBDA, TRIGA_BETA_K  # noqa: E402
import ref_inf  # noqa: E402

MSRNOISE = Path.home() / "msrnoise"
MSR_PY = MSRNOISE / ".venv" / "bin" / "python"
WORK = HERE / "work_check1"

# Two-group data (1/cm). scatter[in, out]: down 0.020, up 0.002.
TOTAL = np.array([0.30, 0.80])
SCAT = np.array([[0.270, 0.020],
                 [0.002, 0.660]])
NUSF = np.array([0.006, 0.180])            # total nu-fission, before 1/k
INV_V = np.array([1 / 1.8e7, 1 / 2.2e5])
CHI_P = np.array([1.0, 0.0])
CHI_D = np.array([[1 - 0.005 * (j + 1), 0.005 * (j + 1)] for j in range(6)])
BETA, LAM = TRIGA_BETA_K, KEEPIN_U235_LAMBDA
EPS = 1e-3                                 # dSigma_a,2 / Sigma_a,2
FREQS = [0.001, 0.1, 1, 10, 100, 1000, 1e4]


def material():
    return Material.from_beta(TOTAL, SCAT, INV_V, NUSF, CHI_P, beta=BETA,
                              lam=LAM, chi_d=CHI_D)


def absorption():
    return TOTAL - SCAT.sum(axis=1)


def dsigma_a():
    return np.array([0.0, EPS * absorption()[1]])


# ------------------------------------------------------------ closed form

def chi_w(w):
    """chi_g(omega): prompt plus delayed spectra per unit nu-fission."""
    c = (1 - BETA.sum()) * CHI_P.astype(complex)
    for j in range(BETA.size):
        c = c + BETA[j] * LAM[j] / (LAM[j] + 1j * w) * CHI_D[j]
    return c


def closed_k():
    """Largest root of det(L - chi nuSf^T / k) = 0, written out for 2x2.
    L = [[r1, -s21], [-s12, r2]], r_g = Sigma_t,g - s_gg; s12 = 1->2."""
    r1, r2 = TOTAL[0] - SCAT[0, 0], TOTAL[1] - SCAT[1, 1]
    s12, s21 = SCAT[0, 1], SCAT[1, 0]
    c1, c2 = chi_w(0.0).real     # delayed spectra enter through chi(0)
    f1, f2 = NUSF
    # det = (r1 - c1 f1 x)(r2 - c2 f2 x) - (s21 + c1 f2 x)(s12 + c2 f1 x),
    # x = 1/k: a x^2 + b x + d = 0
    a = c1 * f1 * c2 * f2 - c1 * f2 * c2 * f1
    b = -(r1 * c2 * f2 + r2 * c1 * f1) - (s21 * c2 * f1 + s12 * c1 * f2)
    d = r1 * r2 - s21 * s12
    if abs(a) < 1e-300:
        x = -d / b
    else:
        x = min(r for r in np.roots([a, b, d]).real if r > 0)
    k = 1 / x
    # phi2 / phi1 from row 1: (r1 - c1 f1/k) phi1 = (s21 + c1 f2/k) phi2
    phi = np.array([1.0, (r1 - c1 * f1 / k) / (s21 + c1 * f2 / k)])
    return k, phi


def closed_resp(w, k, phi0):
    r1, r2 = TOTAL[0] - SCAT[0, 0], TOTAL[1] - SCAT[1, 1]
    s12, s21 = SCAT[0, 1], SCAT[1, 0]
    c1, c2 = chi_w(w)
    f1, f2 = NUSF / k
    a11 = r1 + 1j * w * INV_V[0] - c1 * f1
    a12 = -s21 - c1 * f2
    a21 = -s12 - c2 * f1
    a22 = r2 + 1j * w * INV_V[1] - c2 * f2
    q1, q2 = -dsigma_a() * phi0
    det = a11 * a22 - a12 * a21
    x1 = (q1 * a22 - a12 * q2) / det
    x2 = (a11 * q2 - a21 * q1) / det
    return np.array([x1 / phi0[0], x2 / phi0[1]])


# ------------------------------------------------------------ msrnoise

def msrnoise_case(freqs):
    """The case in msrnoise's conventions."""
    return dict(
        D=list(1 / (3 * TOTAL)), v=list(1 / INV_V),
        sigma_a=list(absorption()),
        nu_sigma_f=list(NUSF),                     # scaled to critical there
        scatter=SCAT.T.tolist(),                   # [to, from]
        chi_prompt=list(CHI_P),
        precursors=[dict(beta=float(BETA[j]), **{"lambda": float(LAM[j])},
                         chi=list(CHI_D[j])) for j in range(BETA.size)],
        dsigma_a=list(dsigma_a()), freqs=list(freqs),
        msrnoise_dir=str(MSRNOISE))


def run_msrnoise(freqs):
    WORK.mkdir(exist_ok=True)
    fin, fout = WORK / "msr_in.json", WORK / "msr_out.json"
    fin.write_text(json.dumps(msrnoise_case(freqs), indent=1))
    env = {k: v for k, v in os.environ.items()
           if k not in ("PYTHONPATH", "VIRTUAL_ENV")}
    env.update(PYTHONDONTWRITEBYTECODE="1", OMP_NUM_THREADS="6",
               OPENBLAS_NUM_THREADS="6", MKL_NUM_THREADS="6",
               OPENBLAS_CORETYPE="Haswell", OPENBLAS_L2_SIZE="512",
               NPY_DISABLE_CPU_FEATURES="X86_V4 AVX512_ICL AVX512_SPR")
    subprocess.run([str(MSR_PY), "-I", str(HERE / "check1_msrnoise.py"),
                    str(fin), str(fout)], check=True, env=env, cwd=WORK)
    return json.loads(fout.read_text())


# ------------------------------------------------------------ branch

def eta_for(f):
    return 1.0 if f < 100 else 3.0 if f < 1000 else 5.0


def run_branch(f, k, a, log):
    """20 replicas of the branch at f Hz; returns the STD verdict."""
    import openmc
    from build import box_source, make_library, slab_model, x_mesh
    from harness import fmt_info, run_replicas, std_criterion, summarize
    sys.path.insert(0, str(ROOT / "stage6"))
    import run_stage6 as s6
    s6.LOG = []
    s6.log = log
    WORK.mkdir(exist_ok=True)
    lib = WORK / f"lib_{f:g}{a.tag}.h5"
    make_library({"m": material()}, lib)
    d_total = list(dsigma_a() / TOTAL)        # dSigma_t,g / Sigma_t,g
    eta = a.eta or eta_for(f)
    cancel = a.cancel or f >= 1000

    def make():
        model, _ = slab_model([(20.0, "m")], bc=("reflective", "reflective"),
                              x0=-10.0, transverse=20.0, library=lib)
        cell = list(model.geometry.root_universe.cells.values())[0]
        model.settings.particles = a.particles
        model.settings.batches = a.batches
        model.settings.noise = {
            "frequency": f, "eta": eta, "keff": k, "nskip": a.nskip,
            "static_inactive": a.static_inactive,
            "perturbations": [{"cells": [cell], "total": d_total}]}
        if cancel:
            # infinite medium: every site is equivalent, so a coarse mesh
            # (4 bins, groups kept apart) cancels exactly
            model.settings.noise["cancellation_mesh"] = x_mesh(
                -10, 10, 4, transverse=20.0)
        model.settings.source = [box_source(-10, 10, 0, 2, transverse=20.0)]
        t = openmc.Tally(name="tl")
        # EnergyFilter bins ascend: bin 0 is group 2 (thermal)
        t.filters = [openmc.NoisePhaseFilter(),
                     openmc.EnergyFilter([0.0, 1.0, 2.0]),
                     openmc.ComplexPartFilter()]
        t.scores = ["flux"]
        model.tallies = openmc.Tallies([t])
        return model
    out = run_replicas(make, WORK / f"mc_{f:g}{a.tag}", n_rep=a.reps,
                       base_seed=a.base_seed, extra=s6.read_source)
    v = out["values"]["tl"].reshape(a.reps, 2, 2)[:, :, ::-1]  # group order
    phi0 = v[:, 0, :].real
    ratio = v[:, 1, :] / phi0
    ref = closed_resp(2 * np.pi * f, k, closed_k()[1])
    mean, sre, sim, _ = summarize(ratio)
    ok, info = std_criterion(mean, sre, sim, ref, significance=3)
    ex = out["extras"]
    sk = np.concatenate([e["static_k"][a.static_inactive:] for e in ex])
    log(f"  {f:g} Hz (eta {eta:g}{', cancellation' if cancel else ''}): "
        f"{'PASS' if ok else 'FAIL'} "
        f"{fmt_info(info)}")
    for g in range(2):
        log(f"    group {g + 1}: dphi/phi0 = {mean[g]:.6e} +- "
            f"({sre[g]:.1e}, {sim[g]:.1e}); closed form {ref[g]:.6e}")
    src = np.array([e["source"][0] for e in ex])
    ok_s = s6.source_check(f"{f:g} Hz", src, -dsigma_a()[1] * phi0[:, 1])
    log(f"    phi0_2/phi0_1 {np.mean(phi0[:, 1] / phi0[:, 0]):.5f} (closed "
        f"{closed_k()[1][1]:.5f}); static k {sk.mean():.5f} +- "
        f"{sk.std(ddof=1) / np.sqrt(sk.size):.5f} (correlated; noise.keff "
        f"{k:.6f}); generations/batch "
        f"{np.mean([e['gens'] for e in ex]):.0f}; T {out['times'].sum():.0f}"
        f" s, wall per replica {out['times'].mean():.0f} s")
    np.savez(HERE / f"check1_mc_{f:g}{a.tag}.npz", ratio=ratio, phi0=phi0,
             ref=ref,
             src=src, times=out["times"], eta=eta, cancel=cancel)
    return ok and ok_s


# ------------------------------------------------------------ main

def git_head(path):
    try:
        return subprocess.run(["git", "-C", str(path), "rev-parse", "--short",
                               "HEAD"], capture_output=True, text=True,
                              check=True).stdout.strip()
    except Exception:  # noqa: BLE001
        return "unknown"


def deterministic(log):
    mat = material()
    k_c, phi_c = closed_k()
    k_r, phi_r = ref_inf.static_k(mat)
    phi_r = phi_r / phi_r[0]
    m = run_msrnoise(FREQS)
    log(f"msrnoise {m['msrnoise_version']} commit {m['msrnoise_commit']}")
    log("")
    log("| quantity | closed form | ref_inf | uzero |")
    log("|---|---|---|---|")
    log(f"| k | {k_c:.12f} | {k_r:.12f} | {m['k']:.12f} |")
    log(f"| phi0_2 / phi0_1 | {phi_c[1]:.12f} | {phi_r[1]:.12f} | "
        f"{m['phi0'][1]:.12f} |")
    log("")
    log("dphi_g / phi0_g; max relative difference to the closed form over "
        "both groups.")
    log("")
    log("| f (Hz) | group | closed form | ref_inf | uzero | ref_inf rel | "
        "uzero rel |")
    log("|---|---|---|---|---|---|---|")
    worst = {"ref_inf": 0.0, "uzero": 0.0}
    res = {}
    for f in FREQS:
        w = 2 * np.pi * f
        c = closed_resp(w, k_c, phi_c)
        r = ref_inf.solve(mat, w, -dsigma_a() * phi_r, k_r) / phi_r
        u = m["resp"][repr(f)]
        u = np.array(u["re"]) + 1j * np.array(u["im"])
        res[f] = c
        for g in range(2):
            er = abs(r[g] - c[g]) / abs(c[g])
            eu = abs(u[g] - c[g]) / abs(c[g])
            worst["ref_inf"] = max(worst["ref_inf"], er)
            worst["uzero"] = max(worst["uzero"], eu)
            log(f"| {f:g} | {g + 1} | {c[g]:.6e} | {r[g]:.6e} | {u[g]:.6e} "
                f"| {er:.1e} | {eu:.1e} |")
    log("")
    log(f"Largest relative difference to the closed form: ref_inf "
        f"{worst['ref_inf']:.1e}, uzero {worst['uzero']:.1e}; msrnoise "
        f"phi0 spread over its cells {m['phi0_spread']:.1e}.")
    return k_c, phi_c, res, worst


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--mc", action="store_true",
                   help="run the branch (closed form as reference; msrnoise "
                   "is not called)")
    p.add_argument("--freqs", default=None)
    p.add_argument("--reps", type=int, default=20)
    p.add_argument("--particles", type=int, default=2000)
    p.add_argument("--batches", type=int, default=20)
    p.add_argument("--nskip", type=int, default=20)
    p.add_argument("--static-inactive", type=int, default=200)
    p.add_argument("--eta", type=float, default=None)
    p.add_argument("--base-seed", type=int, default=51001)
    p.add_argument("--tag", default="")
    p.add_argument("--cancel", action="store_true",
                   help="cancellation below 1000 Hz too (on from 1000 Hz)")
    a = p.parse_args()
    L = []

    def log(s=""):
        print(s, flush=True)
        L.append(s)
    if not a.mc:
        log("# Check 1: deterministic routes")
        log("")
        deterministic(log)
        (HERE / "check1_deterministic.md").write_text("\n".join(L) + "\n")
        return
    k, _ = closed_k()
    k_r, _ = ref_inf.static_k(material())
    freqs = FREQS[1:] if a.freqs is None else [float(x) for x in
                                               a.freqs.split(",")]
    for f in freqs:
        L.clear()
        log(f"# Check 1: branch at {f:g} Hz")
        log("")
        log(f"{a.reps} replicas x {a.batches} batches x {a.particles} static "
            f"particles (nskip {a.nskip}, static_inactive "
            f"{a.static_inactive}), base seed {a.base_seed}; noise.keff "
            f"{k:.12f} (closed form; ref_inf {k_r:.12f}); host "
            f"{os.uname().nodename}, NOISE_THREADS "
            f"{os.environ.get('NOISE_THREADS', 'default')}, OpenMC "
            f"{git_head(ROOT.parent)}")
        ok = run_branch(f, k, a, log)
        log(f"Gate {f:g} Hz: {'PASS' if ok else 'FAIL'}")
        (HERE / f"check1_mc_{f:g}{a.tag}.md").write_text("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
