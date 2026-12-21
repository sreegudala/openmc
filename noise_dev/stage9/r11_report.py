"""R11 report items 2, 4 and 5 (brief noise_brief_12_18_26.md, amended
2026-12-18): the installed channels as noise detectors. Model v1.

Rows G_dj(omega) = S_d / V_j sum_g chi_g T_dgj from stage9/r11_<det>_<f>Hz.npz
(20 replicas), as r11_analyze.py builds them. Channels: az130 (NM-1000),
az90 (NPP-1000), az270 (NP-1000), and the extra channel E-11.

Item 2, opposite channels. The source is the brief's chi^T dS: a
fission-spectrum source of varying strength, so the response of detector i
to segment j is G_ij itself. Maps per fuel element (G summed over the
element's five axial segments with segment volumes, i.e. a source spread
along the element) and per segment. For the pairs az270-az90 and
az270-az130:
    dphi_e = arg(G_ie / G_je) - arg(G_i q0 / G_j q0)
    a_e    = |G_ie / G_je| / |G_i q0 / G_j q0|
relative to the core-wide source q0, so the map shows where a source is
told apart from the core-wide one. An element counts as separated at a
model phase error p (1 and 3 degrees) when |dphi_e| > p and |dphi_e| is
more than 2 Monte Carlo sd (jackknife over replicas) away from p.

Item 4, identifiability per frequency. Data y = G(omega) q for a real
source shape q with ce_mg_triga's step4d prior (q0 from
results/ce_source_v5, sd 0.15, 10 and 20 cm, scale 0.05; functions
imported unchanged). y is complex, so each channel gives two real data,
[Re; Im]. Model error per channel in the frame of y0_i = G_i q0: amplitude
2 % along y0_i and phase p (1 or 3 degrees) across it, independent between
channels and frequencies, plus the rows' Monte Carlo covariance. Counting
noise is left out: a noise measurement's statistical error is the
spectral-estimate error, set by the record length, not by the static
count. Directions: eigenvalues above 1 of the prior- and noise-whitened
Hessian (step4d's count), through the 2n x 2n form. Two cases:
  A  as the static analysis counts them (no nuisance);
  B  with the source's own amplitude and phase at each frequency unknown
     (sd 10 on a relative amplitude and 10 rad on a phase, marginalized),
     since a noise measurement sees only the channels' cross spectra.
The static rows (real; amplitude error only, so one datum per channel)
are counted the same way for comparison. Joint counts stack the
frequencies up to f, with the same source shape at every frequency.
Error bars: bootstrap over replicas.

300 Hz (plan amendment 2026-12-20) is run for the installed channels only,
at eta = 10; sets with E-11 stop at 100 Hz. The 300 Hz rows' own Monte
Carlo error is comparable to the model error, so the single-frequency
eigenvalues are also given without it (what converged rows would give) and
with the Monte Carlo bias of the signal term removed.

Item 3 (shim rod 2 vibration maps) is not done: the Stage 8 contraction
needs the rod's cross-section gradients on this model, which the layout
model does not carry.

Writes results/installed_channels_data.md (the tables; the summary and
reading are in results/installed_channels.md) and figures/r11_*.pdf/png.

    python stage9/r11_report.py
"""
import json
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(ROOT / "prep9b"))
import run_n5 as n5  # noqa: E402
from r11_analyze import rows, static_row  # noqa: E402

TRIGA = n5.triga_dir()
sys.path.insert(0, str(TRIGA))
from step4c_twin import (load, prior_cov, segment_geometry,  # noqa: E402
                         strengths)

INSTALLED = ("az130", "az90", "az270")
EXTRA = "E-11"
LABEL = {"az130": "az130 (NM-1000)", "az90": "az90 (NPP-1000)",
         "az270": "az270 (NP-1000)", "E-11": "E-11 (in-core)"}
FREQS = (1, 10, 30, 100, 300)
EXTRA_FMAX = 100                   # E-11 has no 300 Hz run
PAIRS = (("az270", "az90"), ("az270", "az130"))
PHASE_ERR = (1.0, 3.0)
AMP_ERR = 0.02
NUIS = (10.0, 10.0)                # sd of source amplitude, phase (rad)
NBOOT = 200
OUT = ROOT / "figures"
RES = ROOT / "results"

plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.3,
                     "savefig.bbox": "tight", "legend.fontsize": 8,
                     "figure.dpi": 100})


def save(fig, name):
    OUT.mkdir(exist_ok=True)
    fig.savefig(OUT / f"{name}.pdf")
    fig.savefig(OUT / f"{name}.png", dpi=300)
    plt.close(fig)


def freqs_for(dets):
    return [f for f in FREQS if EXTRA not in dets or f <= EXTRA_FMAX]


def load_all():
    X, cells0 = {}, None
    for d in INSTALLED + (EXTRA,):
        Gs, _, chi, V, cells = static_row(d)
        if cells0 is None:
            cells0 = cells
        elif cells != cells0:
            raise SystemExit(f"{d}: segment order differs")
        X[d] = {"static": Gs, "V": V}
        for f in freqs_for([d]):
            X[d][f], _ = rows(HERE / f"r11_{d}_{f}Hz.npz", chi, V)
    return X, cells0


# ------------------------------------------------------------ item 2

def jack(fun, A, B, wrap=False):
    """Value of fun(mean A, mean B) and its jackknife sd over replicas
    (wrap: fun is an angle in degrees)."""
    R = len(A)
    v = fun(A.mean(0), B.mean(0))
    vs = np.array([fun(np.delete(A, k, 0).mean(0),
                       np.delete(B, k, 0).mean(0)) for k in range(R)])
    if wrap:
        vs = v + (vs - v + 180) % 360 - 180
    return v, np.sqrt((R - 1) / R * ((vs - vs.mean(0))**2).sum(0))


def maps(X, i, j, f, W, q0):
    """Phase (deg) and amplitude maps of G_i / G_j relative to the q0
    contraction, aggregated by W (n_units x 570)."""
    def ph(a, b):
        r = (W @ a) / (W @ b)
        r0 = (a @ q0) / (b @ q0)
        return np.degrees(np.angle(r / r0))

    def am(a, b):
        r = (W @ a) / (W @ b)
        r0 = (a @ q0) / (b @ q0)
        return np.abs(r / r0)
    p, sp = jack(ph, X[i][f], X[j][f], wrap=True)
    a, sa = jack(am, X[i][f], X[j][f])
    return p, sp, a, sa


def separated(p, sp, thr):
    return (np.abs(p) > thr) & (np.abs(np.abs(p) - thr) > 2 * sp)


# ------------------------------------------------------------ item 4

def realify(G):
    return np.vstack([G.real, G.imag])


def noise_cov(G, Greps, q0, perr_deg, nuisance, mc=True):
    """2n x 2n covariance of [Re y; Im y] for the channels of G (n x 570)."""
    n = G.shape[0]
    y0 = G @ q0
    N = np.zeros((2 * n, 2 * n))
    pe = np.radians(perr_deg)
    for k in range(n):
        u = np.array([y0[k].real, y0[k].imag])
        v = np.array([-y0[k].imag, y0[k].real])
        idx = [k, n + k]
        N[np.ix_(idx, idx)] += AMP_ERR**2 * np.outer(u, u) \
            + pe**2 * np.outer(v, v)
    # Monte Carlo covariance of y0 from the replicas
    Y = np.hstack([(Greps @ q0).real, (Greps @ q0).imag])  # (R, 2n)
    if mc:
        N += np.cov(Y.T) / len(Y)
    if nuisance:
        a = np.concatenate([y0.real, y0.imag])
        b = np.concatenate([-y0.imag, y0.real])
        N += NUIS[0]**2 * np.outer(a, a) + NUIS[1]**2 * np.outer(b, b)
    return N


def eigs(M, N, Gp):
    L = np.linalg.cholesky(N)
    Li = np.linalg.inv(L)
    C = M @ Gp @ M.T
    return np.sort(np.linalg.eigvalsh(Li @ C @ Li.T))[::-1]


def hessian_eigs(X, dets, freqs, Gp, q0, perr, nuisance, boot=None):
    """Eigenvalues for the channels dets stacked over freqs (block-diagonal
    model error). boot: replica indices, or None for the means."""
    Ms, Ns = [], []
    for f in freqs:
        R = np.stack([X[d][f] if boot is None else X[d][f][boot]
                      for d in dets], 1)           # (R, n, 570)
        G = R.mean(0)
        Ms.append(realify(G))
        Ns.append(noise_cov(G, R, q0, perr, nuisance))
    M = np.vstack(Ms)
    N = np.zeros((M.shape[0],) * 2)
    o = 0
    for Nk in Ns:
        m = len(Nk)
        N[o:o + m, o:o + m] = Nk
        o += m
    return eigs(M, N, Gp)


def mc_variants(X, dets, f, Gp, q0, perr, nuisance):
    """Single-frequency eigenvalues without the rows' Monte Carlo
    covariance in the model error, and with the Monte Carlo bias of the
    signal term G Gp G^T removed; jackknife sd of both."""
    A = np.stack([X[d][f] for d in dets], 1)

    def two(R):
        n = len(R)
        M = realify(R.mean(0))
        D = [realify(x) - M for x in R]
        B = sum(d @ Gp @ d.T for d in D) / (n * (n - 1))
        out = []
        for mc in (False, True):
            Li = np.linalg.inv(np.linalg.cholesky(
                noise_cov(R.mean(0), R, q0, perr, nuisance, mc)))
            C = M @ Gp @ M.T - B
            out.append(np.sort(np.linalg.eigvalsh(Li @ C @ Li.T))[::-1])
        return np.array(out)
    n = len(A)
    J = np.array([two(np.delete(A, k, 0)) for k in range(n)])
    return two(A), np.sqrt((n - 1) / n * ((J - J.mean(0))**2).sum(0))


def static_eigs(X, dets, Gp, q0, nuisance):
    G = np.array([X[d]["static"] for d in dets])
    y0 = G @ q0
    N = np.diag((AMP_ERR * y0)**2)
    if nuisance:
        N += NUIS[0]**2 * np.outer(y0, y0)
    return eigs(G, N, Gp)


def count(lam):
    return int(np.sum(lam > 1))


def with_err(fun, rng, R):
    lam = fun(None)
    bs = np.array([fun(rng.integers(0, R, R)) for _ in range(NBOOT)])
    nb = np.array([count(b) for b in bs])
    return lam, bs.std(0), nb


# ------------------------------------------------------------ main

def main():
    rng = np.random.default_rng(20261220)
    X, cells = load_all()
    zones = load(TRIGA / "model_layout" / "zones.json")
    q0, _ = strengths(TRIGA / "results" / "ce_source_v5"
                      / "source_strengths.json", cells)
    xyz, rings, _, _ = segment_geometry(zones, cells)
    Gp = prior_cov(q0, xyz, 0.15, 10.0, 20.0, 0.05)
    seg = {s["cell_id"]: s for s in zones["fuel_segments"]}
    elem = np.array([seg[c]["fuel"] for c in cells])
    names = sorted(set(elem))
    V = X["az90"]["V"]
    W = np.array([(elem == e) * V for e in names], float)
    exy = np.array([xyz[elem == e][0, :2] for e in names])
    ering = np.array([rings[elem == e][0] for e in names])
    Wseg = np.diag(np.ones(len(cells)))
    R = len(X["az90"][1])

    L = ["# R11 tables: the installed channels as noise detectors (v1)", "",
         "Generated by `stage9/r11_report.py`; the reading is in",
         "`results/installed_channels.md`.", "",
         "Brief `briefs/noise_brief_12_18_26.md`, R11 (task 4.3b). Plan and",
         "amendments: `stage9/r11_plan.md`. Rows: `stage9/run_r11.py`",
         "(η = 3, and η = 10 at 300 Hz; CADIS windows, no cancellation,",
         "`noise.keff` 1.001392, 20 replicas × 100 batches × 10⁴), LS6 arrays",
         "3692270 (tasks 1–6), 3692726, 3692846 and 3699367 (300 Hz).",
         " Controls: `stage9/r11_controls.md`. Item 1:",
         "`stage9/r11_log.md` (`r11_analyze.py`). Items 2, 4, 5: this file,",
         "from `stage9/r11_report.py`. Everything here is v1 (the current",
         "layout model and the N5 library); az90's real chamber is raised,",
         "its proxy is at core mid-height.", ""]

    # ---- item 2
    L += ["## Item 2: opposite channels", "",
          "Phase and amplitude of G_i/G_j per fuel element, relative to the",
          "core-wide source q0 (dφ = 0 and a = 1 for a source shaped like",
          "q0). σ is the median jackknife sd of dφ. Separated: elements with",
          "|dφ| above the model phase error by more than 2σ.", "",
          "Amplitude: elements with |a − 1| above the 2 % model error by",
          "more than 2σ.", "",
          "| Pair | f (Hz) | arg(G_i q0 / G_j q0) | dφ range (deg) | σ (deg) "
          "| a range | elements > 1° | > 3° | segments > 1° | > 3° "
          "| elements \\|a − 1\\| > 2 % |",
          "|---|---|---|---|---|---|---|---|---|---|---|"]
    mapdata = {}
    for i, j in PAIRS:
        for f in FREQS:
            p, sp, a, sa = maps(X, i, j, f, W, q0)
            ps, sps, _, _ = maps(X, i, j, f, Wseg, q0)
            mapdata[(i, j, f)] = (p, sp, a, sa)
            g0 = np.degrees(np.angle((X[i][f].mean(0) @ q0)
                                     / (X[j][f].mean(0) @ q0)))
            ne = [int(separated(p, sp, t).sum()) for t in PHASE_ERR]
            ns = [int(separated(ps, sps, t).sum()) for t in PHASE_ERR]
            na = int(separated(a - 1, sa, AMP_ERR).sum())
            L.append(f"| {i}–{j} | {f} | {g0:+.2f} | {p.min():+.2f} to "
                     f"{p.max():+.2f} | {np.median(sp):.2f} | "
                     f"{a.min():.3f} to {a.max():.3f} | {ne[0]}/114 | "
                     f"{ne[1]}/114 | {ns[0]}/570 | {ns[1]}/570 | "
                     f"{na}/114 |")
    L.append("")
    # where: by ring, at 100 Hz
    L += ["Where, by ring (B innermost to G outermost): mean dφ (deg) and",
          "the number of elements separated at 1° / 3°.", "",
          "| Pair | f (Hz) | " + " | ".join(sorted(set(ering))) + " |",
          "|---|---|" + "---|" * len(set(ering))]
    for i, j in PAIRS:
        for f in FREQS:
            p, sp, _, _ = mapdata[(i, j, f)]
            cols = []
            for r in sorted(set(ering)):
                m = ering == r
                cols.append(f"{p[m].mean():+.2f} "
                            f"({int(separated(p[m], sp[m], 1).sum())}/"
                            f"{int(separated(p[m], sp[m], 3).sum())} of "
                            f"{m.sum()})")
            L.append(f"| {i}–{j} | {f} | " + " | ".join(cols) + " |")
    L.append("")
    for i, j in PAIRS:
        fig, ax = plt.subplots(2, len(FREQS), figsize=(21, 7.2),
                               constrained_layout=True)
        for c, f in enumerate(FREQS):
            p, sp, a, sa = mapdata[(i, j, f)]
            s1 = separated(p, sp, 1)
            s3 = separated(p, sp, 3)
            for r, (val, cm, lab) in enumerate(
                    ((p, "PuOr", "dφ (deg)"),
                     (np.log2(a), "BrBG", "log2 of amplitude ratio"))):
                lim = np.abs(val).max()     # each panel has its own scale
                axx = ax[r, c]
                sc = axx.scatter(exy[:, 0], exy[:, 1], c=val, cmap=cm,
                                 vmin=-lim, vmax=lim, s=55,
                                 edgecolors="0.4", linewidths=0.3,
                                 marker="h")
                if r == 0:
                    axx.scatter(exy[s1, 0], exy[s1, 1], s=10, marker=".",
                                c="k", label="> 1°")
                    axx.scatter(exy[s3, 0], exy[s3, 1], s=120,
                                marker="h", facecolors="none",
                                edgecolors="k", linewidths=1.2,
                                label="> 3°")
                axx.set_aspect("equal")
                axx.set_title(f"{f} Hz")
                axx.set_xlabel("x (cm)")
                if c == 0:
                    axx.set_ylabel("y (cm)")
                fig.colorbar(sc, ax=axx, shrink=0.75, label=lab
                             if c == len(FREQS) - 1 else None)
        ax[0, 0].legend(loc="lower left", fontsize=7)
        fig.suptitle(f"{i} / {j} relative to the core-wide source, per "
                     f"fuel element (v1). Top: phase; bottom: amplitude. "
                     f"Colour scales differ between panels.")
        save(fig, f"r11_map_{i}_{j}")

    # ---- item 4
    L += ["## Item 4: identifiability per frequency", "",
          "Eigenvalues of the prior- and noise-whitened Hessian (singular",
          "values are their square roots); directions = eigenvalues above 1.",
          "Model error 2 % in amplitude and 1° or 3° in phase per channel.",
          "A: as the static analysis counts them. B: the source's own",
          "amplitude and phase unknown at each frequency. ± is the bootstrap",
          "sd over replicas; the count is shown with its bootstrap range.", ""]
    sets = {"installed": list(INSTALLED),
            "installed + E-11": list(INSTALLED) + [EXTRA]}
    store = {}
    for case, nuis in (("A", False), ("B", True)):
        L += [f"### Case {case}", "",
              "| Channels | phase error | f (Hz) | eigenvalues | directions |",
              "|---|---|---|---|---|"]
        for sname, dets in sets.items():
            ls = static_eigs(X, dets, Gp, q0, nuis)
            L.append(f"| {sname} | (static, amplitude only) | 0 | "
                     + ", ".join(f"{x:.3g}" for x in ls if x > 1e-6)
                     + f" | {count(ls)} |")
            store[(case, sname, "static")] = ls
            for perr in PHASE_ERR:
                for f in freqs_for(dets):
                    lam, sd, nb = with_err(
                        lambda b: hessian_eigs(X, dets, [f], Gp, q0, perr,
                                               nuis, b), rng, R)
                    store[(case, sname, perr, f)] = (lam, sd)
                    keep = lam > 1e-6
                    L.append(
                        f"| {sname} | {perr:g}° | {f} | " + ", ".join(
                            f"{x:.3g} ± {s:.2g}" for x, s in
                            zip(lam[keep], sd[keep]))
                        + f" | {count(lam)} ({nb.min()}–{nb.max()}) |")
        L.append("")
    L += ["### Monte Carlo error of the rows", "",
          "First eigenvalue beyond the scale (the second in case A, the",
          "first in case B) with the rows' Monte Carlo",
          "covariance in the model error (as above) and without it (what",
          "converged rows would give), both with the Monte Carlo bias of the",
          "signal term removed. ± is the jackknife sd.", "",
          "| Case | Channels | phase error | f (Hz) | with | without |",
          "|---|---|---|---|---|---|"]
    for case, nuis in (("A", False), ("B", True)):
        k = 1 - nuis
        for sname, dets in sets.items():
            for perr in PHASE_ERR:
                for f in freqs_for(dets)[2:]:
                    v, e = mc_variants(X, dets, f, Gp, q0, perr, nuis)
                    L.append(f"| {case} | {sname} | {perr:g}° | {f} | "
                             f"{v[1, k]:.3g} ± {e[1, k]:.2g} | "
                             f"{v[0, k]:.3g} ± {e[0, k]:.2g} |")
    L.append("")
    # joint over frequencies
    L += ["### Joint over frequencies up to f", "",
          "| Case | Channels | phase error | ≤ 1 Hz | ≤ 10 Hz | ≤ 30 Hz | "
          "≤ 100 Hz | ≤ 300 Hz |", "|---|---|---|---|---|---|---|---|"]
    joint = {}
    for case, nuis in (("A", False), ("B", True)):
        for sname, dets in sets.items():
            for perr in PHASE_ERR:
                cs = []
                for k in range(len(freqs_for(dets))):
                    lam, sd, nb = with_err(
                        lambda b: hessian_eigs(X, dets, FREQS[:k + 1], Gp,
                                               q0, perr, nuis, b), rng, R)
                    cs.append(f"{count(lam)} ({nb.min()}–{nb.max()})")
                    joint[(case, sname, perr, FREQS[k])] = count(lam)
                cs += ["not run"] * (len(FREQS) - len(cs))
                L.append(f"| {case} | {sname} | {perr:g}° | "
                         + " | ".join(cs) + " |")
    L.append("")

    fig, ax = plt.subplots(1, 2, figsize=(11, 4), sharey=True,
                           constrained_layout=True)
    marks = {"installed": ("o", "-"), "installed + E-11": ("s", "--")}
    for c, case in enumerate(("A", "B")):
        axx = ax[c]
        for sname in sets:
            fs = freqs_for(sets[sname])
            for perr, fill in zip(PHASE_ERR, ("full", "none")):
                lam = np.array([store[(case, sname, perr, f)][0]
                                for f in fs])
                sd = np.array([store[(case, sname, perr, f)][1]
                               for f in fs])
                for k in range(lam.shape[1]):
                    if (lam[:, k] < 1e-4).all():
                        continue
                    m, ls = marks[sname]
                    axx.errorbar(fs, lam[:, k], yerr=sd[:, k], marker=m,
                                 ls=ls, color="k" if perr == 1 else "0.55",
                                 fillstyle=fill, ms=5, capsize=2, lw=0.9,
                                 label=f"{sname}, {perr:g}°" if k == 0
                                 else None)
        axx.axhline(1, color="0.3", lw=0.8, ls=":")
        axx.set_xscale("log")
        axx.set_yscale("log")
        axx.set_xlabel("frequency (Hz)")
        axx.set_title(f"case {case}: " + ("as the static count" if case ==
                      "A" else "source amplitude and phase unknown"))
    ax[0].set_ylabel("eigenvalue of the whitened Hessian")
    ax[0].legend(fontsize=7)
    save(fig, "r11_eigenvalues")

    # ---- item 5
    L += ["## Item 5: what an upgrade should add", ""]
    for case in ("A", "B"):
        for perr in PHASE_ERR:
            js = [joint[(case, "installed", perr, f)] for f in FREQS]
            add = [f for k, f in enumerate(FREQS)
                   if k > 0 and js[k] > js[k - 1]]
            fmax = add[-1] if add else None
            je = [joint[(case, "installed + E-11", perr, f)]
                  for f in freqs_for([EXTRA])]
            L.append(f"- Case {case}, {perr:g}°: installed channels, joint "
                     f"directions {js} at ≤ {', '.join(map(str, FREQS))} Hz; "
                     f"the highest frequency that adds one is "
                     + (f"{fmax} Hz, so sample at ≥ {2 * fmax} Hz"
                        if fmax else "none (nothing beyond 1 Hz)")
                     + f". With E-11 (to 100 Hz): {je}.")
    L.append("")
    text = "\n".join(L)
    RES.mkdir(exist_ok=True)
    (RES / "installed_channels_data.md").write_text(text + "\n")
    print(text)


if __name__ == "__main__":
    main()
