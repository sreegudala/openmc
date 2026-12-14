"""Pool-detector response relative to the core fission noise, corrected 9b
rerun (brief R2). Run from noise_dev/:  python stage9/pool_lag.py

q_i(f) = <delta d_i> / <delta F>, a ratio of replica means. Forward runs of
the corrected rerun on meshes A and B (tags _g2), plus the fresh 30 Hz
forwards (_h30, _p30a-d): constant-multiplicity library, noise.keff 1.001392.

- Phase of q < 0: the detector lags the core. Delay = -phase / (2 pi f).
- Amplitude: |q(f)| over its mean at 0.1-3 Hz. This needs no static detector
  response d0, which is too poorly sampled at the far detectors.
- Errors: linearised ratio. An A/B pair shares its seed and is one block.
- Fits over all 7 frequencies, K real: a pure delay K exp(-i w tau) and one
  storage pole K / (1 + i w tau)."""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares
from scipy.stats import chi2 as chi2_dist

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run_stage9b as s9  # noqa: E402

F7 = np.array(s9.F7, float)
LOW = F7 <= 3
EXTRA = {30.0: ["A_h30", "A_p30a", "A_p30b", "A_p30c", "A_p30d"]}
RUNS = {f: ["A_g2", "B_g2"] + EXTRA.get(f, []) for f in F7}


def load(f, runs):
    """dd (R, 12), dF, F0 and the block index of each replica."""
    _, invv, _, _ = s9.library_data()
    Rg = np.array([s9.response(d, invv) for d in s9.detectors()])[:, ::-1]
    dd, dF, F0, blk = [], [], [], []
    nb = 0
    for t in runs:
        with np.load(HERE / f"stage9b_fwd_{t}_{f:g}Hz.npz") as d:
            x = (d["det"][..., 1] * Rg).sum(-1)
            dd.append(x)
            dF.append(d["fission"][:, 1])
            F0.append(d["fission"][:, 0].real)
        if t.startswith("B"):                  # same seeds as A_g2 (first)
            blk.append(np.arange(len(x)))
        else:
            blk.append(nb + np.arange(len(x)))
            nb += len(x)
    return tuple(np.concatenate(v) for v in (dd, dF, F0, blk))


def ratio(num, den, blk):
    """<num>/<den> and the covariance of (Re, Im) of ln(ratio)."""
    u = num / num.mean() - den / den.mean()
    s = np.bincount(blk, u.real) + 1j * np.bincount(blk, u.imag)
    v = np.stack([s.real, s.imag]) / len(num)
    n = v.shape[1]
    v = v - v.mean(1, keepdims=True)
    return num.mean() / den.mean(), v @ v.T * n / (n - 1)


def fit(q, cov, model):
    """Least squares of ln q on ln K + ln shape(w tau)."""
    w = 2 * np.pi * F7
    L = [np.linalg.cholesky(np.linalg.inv(c)).T for c in cov]
    K0 = np.abs(q[LOW]).mean()

    def res(p):
        h = (np.exp(-1j * w * p[1] * 1e-3) if model == "delay"
             else 1 / (1 + 1j * w * p[1] * 1e-3))
        r = np.log(q / (K0 * np.exp(p[0]) * h))
        return np.concatenate([l @ [x.real, x.imag] for l, x in zip(L, r)])
    s = least_squares(res, [0.0, 0.5])
    e = np.sqrt(np.linalg.inv(s.jac.T @ s.jac)[1, 1])
    return s.x[1], e, 2 * s.cost, 2 * len(q) - 2


def wmean(v, e):
    w = 1 / np.asarray(e)**2
    return (w * v).sum() / w.sum(), w.sum()**-0.5


def results():
    dets = s9.detectors()
    data = [load(f, RUNS[f]) for f in F7]
    out = []
    for i, d in enumerate(dets):
        q, cov = zip(*[ratio(x[0][:, i], x[1], x[3]) for x in data])
        q, cov = np.array(q), np.array(cov)
        ph = np.degrees(np.angle(q))
        eph = np.degrees(np.sqrt(cov[:, 1, 1]))
        a, ea = np.log(np.abs(q)), np.sqrt(cov[:, 0, 0])
        a0, ea0 = wmean(a[LOW], ea[LOW])
        out.append({
            "name": d["name"], "r_cm": d["r_cm"],
            "azimuth": "210" if d["name"].startswith("det") else "140-165",
            "phase": ph, "e_phase": eph,
            "delay_ms": -ph / 360 / F7 * 1e3,
            "e_delay_ms": eph / 360 / F7 * 1e3,
            "amp": np.exp(a - a0), "e_amp": np.exp(a - a0) * np.where(
                LOW, np.sqrt(np.clip(ea**2 - ea0**2, 0, None)),
                np.hypot(ea, ea0)),
            "fit_delay": fit(q, cov, "delay"), "fit_pole": fit(q, cov, "pole"),
        })
    return out


def line(x, y, e):
    """Weighted straight line: slope, error, chi2 and the constant's chi2."""
    x, y, w = np.array(x), np.array(y), 1 / np.array(e)**2
    xm, ym = (w * x).sum() / w.sum(), (w * y).sum() / w.sum()
    sxx = (w * (x - xm)**2).sum()
    b = (w * (x - xm) * (y - ym)).sum() / sxx
    return (b, sxx**-0.5, (w * (y - ym - b * (x - xm))**2).sum(),
            (w * (y - ym)**2).sum())


def main():
    R = results()
    L = []

    def log(m=""):
        print(m, flush=True)
        L.append(m)
    log("Detector noise relative to the core fission noise, corrected rerun")
    log("replicas: " + ", ".join(f"{f:g} Hz {20 * len(RUNS[f])}" for f in F7))
    log("\nphase of delta d / delta F [deg] (negative: the detector lags)")
    log("  det    r[cm]  azim.    " + "".join(f"{f:>15g}" for f in F7))
    for x in R:
        log(f"  {x['name']:5s} {x['r_cm']:6.2f}  {x['azimuth']:8s}" + "".join(
            f"{p:+8.2f}+-{e:5.2f}" for p, e in zip(x["phase"], x["e_phase"])))
    log("\namplitude of delta d / delta F over its 0.1-3 Hz mean")
    for x in R:
        log(f"  {x['name']:5s} {x['r_cm']:6.2f}  {x['azimuth']:8s}" + "".join(
            f"{p:8.3f}+-{e:5.3f}" for p, e in zip(x["amp"], x["e_amp"])))
    log("\nimplied delay [ms]")
    for x in R:
        log(f"  {x['name']:5s} {x['r_cm']:6.2f}  {x['azimuth']:8s}" + "".join(
            f"{p:+8.2f}+-{e:5.2f}" for p, e in
            zip(x["delay_ms"][4:], x["e_delay_ms"][4:])) + "   (10, 30, 100)")
    log("\nfits over 0.1-100 Hz (12 dof): pure delay; one storage pole")
    for x in R:
        d, p = x["fit_delay"], x["fit_pole"]
        log(f"  {x['name']:5s} {x['r_cm']:6.2f}  delay {d[0]:.3f} +- "
            f"{d[1]:.3f} ms, chi2 {d[2]:5.1f}; pole {p[0]:.3f} +- {p[1]:.3f} ms, chi2 "
            f"{p[2]:5.1f} (p {chi2_dist.sf(p[2], p[3]):.3f})")
    log("\ntrend of the phase with radius [deg/cm] (positive: the lag shrinks "
        "outward; detectors treated as independent)")
    for f in (30.0, 100.0):
        n = list(F7).index(f)
        for grp in ("det", "arc"):
            g = [x for x in R if x["name"].startswith(grp)]
            b, eb, c1, c0 = line([x["r_cm"] for x in g],
                                 [x["phase"][n] for x in g],
                                 [x["e_phase"][n] for x in g])
            log(f"  {f:g} Hz, {grp}: {b:+.3f} +- {eb:.3f}; chi2 line {c1:.1f}"
                f" / 4, constant {c0:.1f} / 5")
    log("\nazimuth: phase at 210 deg minus phase at 140-165 deg, equal "
        "radius [deg]")
    for f in (30.0, 100.0):
        n = list(F7).index(f)
        dif = np.array([R[k]["phase"][n] - R[k + 6]["phase"][n]
                        for k in range(6)])
        err = np.array([np.hypot(R[k]["e_phase"][n], R[k + 6]["e_phase"][n])
                        for k in range(6)])
        m, e = wmean(dif, err)
        log(f"  {f:g} Hz: " + ", ".join(
            f"{a:+.2f}+-{b:.2f}" for a, b in zip(dif, err))
            + f"; weighted mean {m:+.2f} +- {e:.2f}")
    # paired trend: phase of arc_i relative to arc0 in the same replicas
    log("\nphase relative to arc0 in the same replicas [deg] (positive: lags "
        "less than arc0)")
    for f in (30.0, 100.0):
        dd, dF, _, blk = load(f, RUNS[f])
        t = []
        for i in range(12):
            if i == 6:
                continue
            q, c = ratio(dd[:, i], dd[:, 6], blk)
            t.append(f"{R[i]['name']} {np.degrees(np.angle(q)):+.1f}+-"
                     f"{np.degrees(c[1, 1]**.5):.1f}")
        log(f"  {f:g} Hz: " + ", ".join(t))
    (HERE / "stage9b_log_pool_lag.md").write_text(
        "# Pool-detector lag (brief R2)\n\n```\n" + "\n".join(L) + "\n```\n")
    (HERE / "stage9b_pool_lag.json").write_text(json.dumps(
        [{k: (v.tolist() if hasattr(v, "tolist") else v)
          for k, v in x.items()} for x in R], indent=1))


if __name__ == "__main__":
    main()
