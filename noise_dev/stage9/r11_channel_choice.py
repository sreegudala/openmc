"""R11 item 5 (brief noise_brief_12_18_26.md): choose the extra channel.

The brief: "Use the existing static rows to choose between bp180_61 (a
fixed beam-port position) and the in-core position E-11, then run only the
better one at the four frequencies."

Static rows from ce_mg_triga (v1): results/step3/adjoint/<det>/ for the
pool proxies, results/incore/adjoint/E-11/ for the in-core counter (He-3
(n,p) response with self-shielding, void canister). The count is
ce_mg_triga's step4d one: the number of eigenvalues above 1 of the
prior-whitened Hessian H = Gp^1/2 G^T Gn^-1 G Gp^1/2, computed through its
n_det x n_det form, with step4d's own prior, counting noise and model-error
covariances (independent and structured), at step4d's levels. The functions
are imported from ce_mg_triga unchanged.

A second count drops counting noise (model error only), since a noise
measurement's statistical error is a spectral-estimation error, not the
static count. The structured error uses the optical depth from det0, which
is not defined for an in-core position in the way task 2 fitted it; it is
shown, but the choice rests on the independent error.

Writes stage9/r11_channel_choice.md.

    python stage9/r11_channel_choice.py
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "prep9b"))
import run_n5 as n5  # noqa: E402

TRIGA = n5.triga_dir()
sys.path.insert(0, str(TRIGA))
from step4c_twin import (counts_per_unit, load, load_rows,  # noqa: E402
                         prior_cov, segment_geometry, strengths)
from step4d_harden import (LEVELS, h_eigs, info_gain, noise_cov,  # noqa: E402
                           task2_proportions)

INSTALLED = ["az130", "az90", "az270"]
CANDIDATES = ["bp180_61", "E-11"]
MODEL = "MGMC HIST32 CASMO-8"          # step4d default


def main():
    a = argparse.Namespace(sigma0=0.092, power_w=1.0, time_s=600.0)
    zones = load(TRIGA / "model_layout" / "zones.json")
    names = INSTALLED + ["bp180_61", "det0"] + [f"det{i}" for i in range(1, 6)]
    dets, cells, G, E = load_rows(TRIGA / "results" / "step3", names)
    inc = load(TRIGA / "results" / "incore" / "adjoint" / "E-11"
               / "adjoint.json")
    if inc["cells"] != cells:
        raise SystemExit("E-11 segment order differs from step3")
    dets = dets + ["E-11"]
    G = np.vstack([G, inc["G"]])
    E = np.vstack([E, inc["G_std"]])
    idx = {d: i for i, d in enumerate(dets)}

    q0, _ = strengths(TRIGA / "results" / "ce_source_v5"
                      / "source_strengths.json", cells)
    xyz, _, _, _ = segment_geometry(zones, cells)
    Gp = prior_cov(q0, xyz, 0.15, 10.0, 20.0, 0.05)
    y0 = G @ q0
    G_err = np.sqrt((E ** 2) @ q0 ** 2)
    A = counts_per_unit(a)
    C = G @ Gp @ G.T
    t = np.log(y0[idx["det0"]] / y0)
    line = [idx[f"det{i}"] for i in range(6)]
    r_line = np.array([d["r_cm"] for d in zones["detectors"]
                       if d["name"] in [f"det{i}" for i in range(6)]])
    mu = -np.polyfit(r_line, np.log(y0[line]), 1)[0]
    prop = task2_proportions(TRIGA / "results" / "step2_v5" / "compare"
                             / "compare.json", MODEL)
    prop["cm_per_efold"] = 1.0 / mu

    def count(members, lev, structured, poisson=True):
        ii = [idx[d] for d in members]
        N = noise_cov(y0[ii], G_err[ii], 1e300 if not poisson else A, lev,
                      t[ii], prop, structured)
        lam = h_eigs(C[np.ix_(ii, ii)], N)
        return int(np.sum(lam > 1)), lam, info_gain(C[np.ix_(ii, ii)], N)

    sets = {"installed": INSTALLED}
    sets.update({f"installed + {c}": INSTALLED + [c] for c in CANDIDATES})

    L = ["# R11 item 5: extra channel from the static rows (v1)", "",
         "Script: `stage9/r11_channel_choice.py`. Count of prior-whitened",
         "directions (Hessian eigenvalues above 1) as ce_mg_triga's",
         "step4d counts them: its prior (sd 0.15, 10 and 20 cm, scale 0.05),",
         "q0 from `results/ce_source_v5`, counting noise at 1 W for 600 s",
         "(σ0 0.092), and model error at each level. E-11's row is the",
         "He-3 counter in its void canister (`results/incore/adjoint/E-11`).",
         "",
         "Static signal, y0 = G q0 (relative to az90): "
         + ", ".join(f"{d} {y0[idx[d]] / y0[idx['az90']]:.3g}"
                     for d in INSTALLED + CANDIDATES) + ".", ""]
    for key, poisson in (("with counting noise", True),
                         ("model error only", False)):
        for structured in (False, True):
            lab = "structured" if structured else "independent"
            L += [f"## Directions, {lab} model error, {key}", "",
                  "| Set | " + " | ".join(f"{100 * x:g} %" for x in LEVELS)
                  + " |", "|---|" + "---|" * len(LEVELS)]
            for s, m in sets.items():
                L.append(f"| {s} | " + " | ".join(
                    str(count(m, lev, structured, poisson)[0])
                    for lev in LEVELS) + " |")
            L.append("")
    L += ["## Eigenvalues at 2 % independent error, with counting noise", "",
          "| Set | eigenvalues | information gain (nats) |", "|---|---|---|"]
    for s, m in sets.items():
        n, lam, g = count(m, 0.02, False)
        L.append(f"| {s} | " + ", ".join(f"{x:.3g}" for x in lam)
                 + f" | {g:.3f} |")
    L.append("")
    # angle between each candidate's prior-whitened row and the installed
    # channels' span: how much of the candidate is new
    W = np.linalg.cholesky(Gp + 1e-12 * np.eye(len(q0)) * Gp.diagonal().max())
    Ginst = (G[[idx[d] for d in INSTALLED]] @ W)
    Q, _ = np.linalg.qr(Ginst.T)
    L += ["## New part of each candidate", "",
          "Fraction of the candidate's prior-whitened row outside the span",
          "of the three installed channels' rows (1 = wholly new):", ""]
    for c in CANDIDATES:
        v = G[idx[c]] @ W
        r = v - Q @ (Q.T @ v)
        L.append(f"- {c}: {np.linalg.norm(r) / np.linalg.norm(v):.3f}")
    L.append("")
    text = "\n".join(L)
    (HERE / "r11_channel_choice.md").write_text(text + "\n")
    print(text)


if __name__ == "__main__":
    main()
