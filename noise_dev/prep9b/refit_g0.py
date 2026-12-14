"""N5's G0 fit repeated with the pinned k (brief R3). Run from noise_dev/:
python prep9b/refit_g0.py

Same model, perturbation and fit as run_n5.py g0-analyze: dF/F0 of the total
fission rate against G0(w) drho, one real drho over 0.1-100 Hz, IFP beta_eff
and Lambda_eff. Data sets:
  N5        the original runs (plain library, noise.keff 1.00137);
  first     the first 9b gate (plain library, 1.00137), meshes A and B;
  corrected the 9b rerun (constant multiplicity, 1.001392), meshes A and B,
            plus the five fresh 30 Hz forwards."""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares
from scipy.stats import chi2 as chi2_dist

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "stage9"))
import pool_lag  # noqa: E402
import run_n5 as n5  # noqa: E402
from run_n5 import ref_g0  # noqa: E402

F7 = np.array(n5.F7)
W = 2 * np.pi * F7
S9 = HERE.parent / "stage9"


def stat(noise, static, blk):
    """dF/F0: ratio of means, and the covariance of (Re, Im) of its log."""
    return pool_lag.ratio(noise, static, blk)


def data(name):
    out = []
    for f in F7:
        if name == "N5":
            d = np.load(HERE / f"n5_g0_{f:g}Hz.npz")
            v = (d["noise"], d["static"], np.arange(len(d["noise"])))
        else:
            runs = {"first": ["A", "B"], "corrected": pool_lag.RUNS[f],
                    "corrected, 30 Hz gate runs only": ["A_g2", "B_g2"]}[name]
            _, dF, F0, blk = pool_lag.load(f, runs)
            v = (dF, F0, blk)
        out.append(stat(*v))
    r, c = (np.array(x) for x in zip(*out))
    return r, c


MODELS = {
    "drho": (lambda p: ref_g0.g0(W, n5.BETA_EFF_K, n5.LAMBDA_K,
                                 n5.LAMBDA_EFF) * p[0], [-3e-4]),
    "drho, Lambda scale": (
        lambda p: ref_g0.g0(W, n5.BETA_EFF_K, n5.LAMBDA_K,
                            n5.LAMBDA_EFF * p[1]) * p[0], [-3e-4, 1.0]),
    "drho, rho0": (
        lambda p: p[0] / (1 / ref_g0.g0(W, n5.BETA_EFF_K, n5.LAMBDA_K,
                                        n5.LAMBDA_EFF) - p[1]),
        [-3e-4, 0.0]),
    "drho, physical beta": (
        lambda p: ref_g0.g0(W, n5.BETA_PHYS_K, n5.LAMBDA_K,
                            n5.LAMBDA_EFF) * p[0], [-3e-4]),
}


def fit(r, c, model, full):
    """full: chi2 of ln(data/model) with the (amplitude, phase) covariance;
    otherwise N5's original weighting, independent Re and Im errors."""
    fn, p0 = MODELS[model]
    if full:
        Li = [np.linalg.cholesky(np.linalg.inv(x)).T for x in c]

        def res(p):
            u = np.log(r / fn(p))
            return np.concatenate([l @ [v.real, v.imag]
                                   for l, v in zip(Li, u)])
    else:
        sr = np.sqrt([(z.real**2 * x[0, 0] + z.imag**2 * x[1, 1]
                       - 2 * z.real * z.imag * x[0, 1])
                      for z, x in zip(r, c)])
        si = np.sqrt([(z.imag**2 * x[0, 0] + z.real**2 * x[1, 1]
                       + 2 * z.real * z.imag * x[0, 1])
                      for z, x in zip(r, c)])

        def res(p):
            d = fn(p) - r
            return np.concatenate([d.real / sr, d.imag / si])
    s = least_squares(res, p0, x_scale="jac", xtol=1e-14, ftol=1e-14)
    e = np.sqrt(np.diag(np.linalg.inv(s.jac.T @ s.jac)))
    return s.x, e, 2 * s.cost, 2 * len(r) - len(p0), fn(s.x)


def amp_phase(r, c, pred):
    q = r / pred
    return (100 * (np.abs(q) - 1), 100 * np.sqrt(c[:, 0, 0]),
            np.degrees(np.angle(q)), np.degrees(np.sqrt(c[:, 1, 1])))


def main():
    L, js = [], {}

    def log(m=""):
        print(m, flush=True)
        L.append(m)
    for name, full in (("N5", False), ("first", False), ("corrected", False),
                       ("N5", True), ("first", True), ("corrected", True),
                       ("corrected, 30 Hz gate runs only", True)):
        r, cov = data(name)
        log(f"\n{name}; " + ("amplitude-phase covariance" if full else
                             "independent Re and Im errors, as in N5"))
        for m in MODELS:
            x, e, c, dof, pred = fit(r, cov, m, full)
            log(f"  {m}: " + ", ".join(
                f"{v * (1e5 if j == 0 or m.endswith('rho0') else 1):.4g} +- "
                f"{u * (1e5 if j == 0 or m.endswith('rho0') else 1):.2g}"
                for j, (v, u) in enumerate(zip(x, e)))
                + f"; chi2 {c:.1f} / {dof} (p {chi2_dist.sf(c, dof):.2g})")
            if m == "drho":
                a, ea, ph, ep = amp_phase(r, cov, pred)
                log("    amplitude - 1 [%]: " + " ".join(
                    f"{u:+.2f}+-{v:.2f}" for u, v in zip(a, ea)))
                log("    phase [deg]:       " + " ".join(
                    f"{u:+.2f}+-{v:.2f}" for u, v in zip(ph, ep)))
                b, eb, _, _ = pool_lag.line(np.log10(F7), a, ea)
                log(f"    tilt: {b:+.2f} +- {eb:.2f} % per decade; range "
                    f"{a.max() - a.min():.1f} %")
                js[f"{name}|{'full' if full else 'N5 errors'}"] = dict(
                    f=F7.tolist(), re=r.real.tolist(), im=r.imag.tolist(),
                    drho=x[0],
                    e_drho=e[0], chi2=c, dof=dof, amp=a.tolist(),
                    e_amp=ea.tolist(), phase=ph.tolist(),
                    e_phase=ep.tolist())
    (HERE / "n5_refit.json").write_text(json.dumps(js, indent=1))
    (HERE / "n5_log_refit.md").write_text(
        "# N5 G0 refit with the pinned k (brief R3)\n\n```"
        + "\n".join(L) + "\n```\n")


if __name__ == "__main__":
    main()
