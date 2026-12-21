"""R11 analysis: the spatial pattern of the adjoint noise rows G_d(omega)
against the static row (plan: stage9/r11_plan.md).

Row: G_dj = S_d / V_j sum_g chi_g T_dgj over ce_mg_triga's 570 fuel
segments, with chi and V_j from ce_mg_triga's static rows
(results/step3/adjoint/<det>/adjoint.json; chi is stored highest energy
first, the tally lowest first).

Metric: ce_mg_triga's prior covariance of the segment sources, Gp
(step4c_twin.prior_cov, defaults: sd 0.15, lengths 10 cm (xy) and 20 cm (z),
global scale 0.05, q0 from results/step3/G.npz). A detector's noise variance
scales its whole row, so for one row the noise-weighted angle is the angle
in the prior-preconditioned space, where H = Gp^1/2 G^T Gn^-1 G Gp^1/2
defines identifiability:
    cos theta = |a Gp b^H| / sqrt(a Gp a^H  b Gp b^H)    (phase-insensitive)
The plain angle over segments (Gp = 1) is logged beside it.

Errors: bootstrap over replicas (1000 resamples); the noise floor is the
angle between the two halves of the replicas over 2 (each half carries
sqrt(2) times the full set's noise, and their difference twice it).

    python stage9/r11_analyze.py   -> stage9/r11_log.md
"""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "prep9b"))
import run_n5 as n5  # noqa: E402

# installed channels first (brief amendment 2026-12-18), then the extra
# channel, then the first pilot's other detectors
DETS = ("az130", "az90", "az270", "E-11", "det0", "bp240_61", "det3")
FREQS = (1, 10, 30, 100, 300)
PRIOR = dict(sd=0.15, ell_xy=10.0, ell_z=20.0, scale_sd=0.05)
NBOOT = 1000


def static_row(det):
    sub = ("incore", "adjoint") if det == "E-11" else ("step3", "adjoint")
    a = json.loads((n5.triga_dir() / "results" / sub[0] / sub[1] / det
                    / "adjoint.json").read_text())
    return (np.array(a["G"]), np.array(a["G_std"]), np.array(a["chi"]),
            np.array(a["segment_volume_cm3"]), a["cells"])


def prior():
    T = n5.triga_dir()
    z = json.loads((T / "model_layout" / "zones.json").read_text())
    g = np.load(T / "results" / "step3" / "G.npz")
    cells = list(g["cells"])
    seg = {s["cell_id"]: s for s in z["fuel_segments"]}
    xyz = np.array([[*seg[c]["xy_cm"], 0.5 * (seg[c]["box_cm"][0][2]
                                              + seg[c]["box_cm"][1][2])]
                    for c in cells])
    q0 = g["q_ce"] / g["q_ce"].sum()
    d2 = (((xyz[:, None, :2] - xyz[None, :, :2])**2).sum(-1)
          / PRIOR["ell_xy"]**2
          + (xyz[:, None, 2] - xyz[None, :, 2])**2 / PRIOR["ell_z"]**2)
    K = PRIOR["sd"]**2 * np.exp(-0.5 * d2) + PRIOR["scale_sd"]**2
    return K * np.outer(q0, q0), cells


def rows(path, chi, V):
    """Replica rows (R, 570), complex."""
    d = np.load(path)
    return (float(d["S"]) / V)[None, :] * (d["T"] * chi[::-1]).sum(2), d


def angle(a, b, M):
    ab = abs(a @ M @ np.conj(b))
    aa = (a @ M @ np.conj(a)).real
    bb = (b @ M @ np.conj(b)).real
    return np.degrees(np.arccos(np.clip(ab / np.sqrt(aa * bb), 0, 1)))


def boot(X, ref, M, rng, ref_reps=None):
    """Angle of the replica mean of X to ref (fixed, or the mean of
    ref_reps), its bootstrap sd, and the split-half noise floor."""
    R = len(X)
    th = angle(X.mean(0), ref if ref_reps is None else ref_reps.mean(0), M)
    bs = []
    for _ in range(NBOOT):
        i = rng.integers(0, R, R)
        r = ref if ref_reps is None else \
            ref_reps[rng.integers(0, len(ref_reps), len(ref_reps))].mean(0)
        bs.append(angle(X[i].mean(0), r, M))
    h = R // 2
    floor = angle(X[:h].mean(0), X[h:2 * h].mean(0), M) / 2
    return th, np.std(bs), floor


def main():
    L = []

    def log(m=""):
        print(m, flush=True)
        L.append(m)
    rng = np.random.default_rng(1)
    Gp, cells = prior()
    one = np.eye(len(cells))
    log("Angles in degrees: prior metric (plain metric in brackets); +- is "
        "the bootstrap sd, 'floor' the angle that noise alone gives")
    for det in DETS:
        G0, E0, chi, V, c0 = static_row(det)
        if list(c0) != cells:
            raise SystemExit(f"{det}: segment order differs")
        log(f"\n{det}")
        ctrl = HERE / f"r11_{det}_1Hz_nofis.npz"
        Xc = None
        if ctrl.exists():
            Xc, _ = rows(ctrl, chi, V)
            r = Xc.real.mean(0).sum() / G0.sum()
            th, sd, fl = boot(Xc.real, G0, Gp, rng)
            log(f"  fission-free control vs ce_mg_triga G: sum ratio "
                f"{r:.4f}; angle {th:.2f} +- {sd:.2f} (floor {fl:.2f}) "
                f"[{angle(Xc.real.mean(0), G0, one):.2f}]")
        X = {}
        for f in FREQS:
            p = HERE / f"r11_{det}_{f}Hz.npz"
            if not p.exists():
                log(f"  {f:3d} Hz: no data")
                continue
            X[f], d = rows(p, chi, V)
            m = X[f].mean(0)
            th, sd, fl = boot(X[f], G0, Gp, rng)
            amp = abs(m @ Gp @ np.ones(len(m))) / abs(G0 @ Gp @ np.ones(
                len(m)))
            line = (f"  {f:3d} Hz: vs static {th:5.2f} +- {sd:.2f} (floor "
                    f"{fl:.2f}) [{angle(m, G0, one):5.2f}]")
            if Xc is not None:
                th2, sd2, _ = boot(X[f], None, Gp, rng, ref_reps=Xc.real)
                line += f"; vs control {th2:5.2f} +- {sd2:.2f}"
            if f != FREQS[0] and FREQS[0] in X:
                th3, sd3, _ = boot(X[f], None, Gp, rng, ref_reps=X[FREQS[0]])
                line += f"; vs {FREQS[0]} Hz {th3:5.2f} +- {sd3:.2f}"
            log(line + f"; |G q| / static {amp:.3g}; phase "
                f"{np.degrees(np.angle(m @ Gp @ np.conj(G0))):+.1f} deg; T "
                f"{d['times'].mean() / 3600:.2f} h")
    (HERE / "r11_log.md").write_text(
        "# R11: adjoint noise rows against the static row\n\n```\n"
        + "\n".join(L) + "\n```\n")


if __name__ == "__main__":
    main()
