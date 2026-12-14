"""Figures for the proposal and the methods paper (brief R4).

Written as PDF and PNG to figures/, in the style of ce_mg_triga's
make_figures.py: physical units, 1 sigma Monte Carlo error bars, detectors
within 15 cm of the vacuum wall shaded, and series that still read in
greyscale (own marker and line style).

Inputs: prep9b/n5_refit.json (refit_g0.py), stage9/stage9b_pool_lag.json
(pool_lag.py), and the 9b forward and adjoint npz files for figure 3.

    python make_figures.py [--only 1 2 3]"""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
OUT = HERE / "figures"
STY = [dict(color="#000000", marker="o", ls="-"),
       dict(color="#1f5fa8", marker="s", ls="--"),
       dict(color="#c0392b", marker="^", ls="-.")]
SHADE_FROM = 90.0 - 15.0 - 1.27
plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.3,
                     "savefig.bbox": "tight", "legend.fontsize": 8,
                     "legend.framealpha": 0.9})


def save(fig, name):
    OUT.mkdir(exist_ok=True)
    fig.savefig(OUT / f"{name}.pdf")
    fig.savefig(OUT / f"{name}.png", dpi=300)
    plt.close(fig)
    print("wrote", OUT / name)


def fig1():
    """Bode plot of dF/F0 against G0 drho."""
    import sys
    sys.path.insert(0, str(HERE / "reference"))
    sys.path.insert(0, str(HERE / "prep9b"))
    import ref_g0
    import run_n5 as n5
    d = json.loads((HERE / "prep9b" / "n5_refit.json").read_text())[
        "corrected|N5 errors"]
    f = np.array(d["f"])
    r = np.array(d["re"]) + 1j * np.array(d["im"])
    ff = np.logspace(-1.3, 2.3, 300)
    g = ref_g0.g0(2 * np.pi * ff, n5.BETA_EFF_K, n5.LAMBDA_K,
                  n5.LAMBDA_EFF) * d["drho"]
    # drho < 0: plot the response per unit of drho's sign
    r, g = -r, -g
    fig, ax = plt.subplots(2, 2, figsize=(10, 5), sharex=True,
                           gridspec_kw={"height_ratios": [2.4, 1],
                                        "hspace": 0.08, "wspace": 0.26})
    s = STY[0]
    for a, y, e, t in (
            (ax[0, 0], 100 * np.abs(r), np.abs(r) * np.array(d["e_amp"]),
             100 * np.abs(g)),
            (ax[0, 1], np.degrees(np.angle(r)), d["e_phase"],
             np.degrees(np.angle(g)))):
        a.plot(ff, t, color=STY[1]["color"], lw=2,
               label=r"point kinetics, $G_0(\omega)\,\delta\rho$")
        a.errorbar(f, y, e, color=s["color"], marker=s["marker"], ls="none",
                   ms=6, capsize=3, label="OpenMC noise mode (TRIGA)")
    ax[0, 0].set(ylabel=r"$|\delta F/F_0|$ (%)", yscale="log")
    ax[0, 0].set_yticks([1, 2, 5], ["1", "2", "5"])
    ax[0, 0].minorticks_off()
    ax[0, 0].set_title("(a) amplitude", fontsize=10)
    ax[0, 1].set(ylabel=r"phase of $-\delta F/F_0$ (deg)")
    ax[0, 1].set_title("(b) phase", fontsize=10)
    for a, y, e, lab in ((ax[1, 0], d["amp"], d["e_amp"],
                          "ratio − 1 (%)"),
                         (ax[1, 1], d["phase"], d["e_phase"],
                          "difference (deg)")):
        a.axhline(0, color=STY[1]["color"], lw=1.5)
        a.errorbar(f, y, e, color=s["color"], marker=s["marker"], ls="none",
                   ms=5, capsize=3)
        a.set(xlabel="frequency (Hz)", xscale="log", xlim=(0.06, 170),
              ylabel=lab)
        a.set_xticks([0.1, 1, 10, 100], ["0.1", "1", "10", "100"])
    ax[1, 0].set_ylim(-2.6, 2.6)
    ax[1, 1].set_ylim(-1.3, 1.3)
    ax[0, 0].legend(loc="lower left")
    save(fig, "fig1_triga_bode")


def fig2():
    """Phase of the pool detectors relative to the core fission noise."""
    R = {x["name"]: x for x in json.loads(
        (HERE / "stage9" / "stage9b_pool_lag.json").read_text())}
    f = np.array([0.1, 0.3, 1, 3, 10, 30, 100])
    fig, ax = plt.subplots(1, 2, figsize=(10, 4),
                           gridspec_kw={"wspace": 0.24})
    for k, n in enumerate(("arc0", "arc2", "arc4")):
        x, s = R[n], STY[k]
        ax[0].errorbar(f, x["phase"], x["e_phase"], color=s["color"],
                       marker=s["marker"], ls=s["ls"], lw=1.5, ms=6,
                       capsize=3, label=f"r = {x['r_cm']:.1f} cm")
    ax[0].set(xscale="log", xlabel="frequency (Hz)", xlim=(0.07, 150),
              ylabel="detector phase − core phase (deg)")
    ax[0].set_xticks([0.1, 1, 10, 100], ["0.1", "1", "10", "100"])
    ax[0].legend(loc="lower left", title="arc detectors, 140–165°",
                 title_fontsize=8)
    ax[0].set_title("(a) against frequency", fontsize=10)
    for k, n in enumerate((5, 6)):
        s = STY[k]
        for grp, dx, mfc, lab in (("arc", 0.0, s["color"], "arcs, 140–165°"),
                                  ("det", 0.7, "white", "points, 210°")):
            g = [R[f"{grp}{i}"] for i in range(6)]
            ax[1].errorbar([x["r_cm"] + dx for x in g],
                           [x["phase"][n] for x in g],
                           [x["e_phase"][n] for x in g], color=s["color"],
                           marker=s["marker"], mfc=mfc, ms=6, capsize=3,
                           ls=s["ls"] if grp == "arc" else "none", lw=1.5,
                           label=f"{f[n]:g} Hz, {lab}")
    ax[1].axvspan(SHADE_FROM, 84, color="0.85", zorder=0, lw=0)
    ax[1].text(SHADE_FROM + 0.4, 0.03, "< 15 cm\nfrom wall", fontsize=7,
               transform=ax[1].get_xaxis_transform(), color="0.3")
    ax[1].set(xlabel="detector radius (cm)", xlim=(54, 84), ylim=(-33, 1))
    ax[1].set_title("(b) against radius", fontsize=10)
    ax[1].legend(loc="lower center", ncol=2, fontsize=7,
                 bbox_to_anchor=(0.5, 1.07))
    ax[0].axhline(0, color="0.5", lw=0.8)
    ax[1].axhline(0, color="0.5", lw=0.8)
    save(fig, "fig2_triga_pool_lag")


def fig3():
    """Sum of |w| per fission generation, forward and adjoint TRIGA games."""
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.8), sharey=True,
                           gridspec_kw={"wspace": 0.08})
    S9 = HERE / "stage9"
    for a, pat, title in (
            (ax[0], "stage9b_fwd_A_g2_{}Hz.npz",
             "(a) forward, with cancellation"),
            (ax[1], "stage9b_adj_arc0_cadis_cnone_s7001_g2_{}Hz.npz",
             "(b) adjoint (arc0), windows, no cancellation")):
        for k, f in enumerate(("0.1", "1", "100")):
            d = np.load(S9 / pat.format(f))
            # sum over all batches: a batch whose chain has ended adds zero
            y = d["gen_sum_abs_wgt"].sum(0)
            y = y / y[0]
            m = (d["gen_n_batches"].sum(0)
                 >= 0.1 * d["gens_per_batch"].size)
            a.plot(np.arange(len(y))[m], y[m], color=STY[k]["color"],
                   ls=STY[k]["ls"], lw=1.8, label=f"{f} Hz")
        a.set(yscale="log", xlabel="fission generation")
        a.set_title(title, fontsize=10)
    ax[0].set_ylabel(r"$\Sigma|w|$ per batch / first generation")
    ax[0].legend()
    save(fig, "fig3_triga_sumw")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--only", type=int, nargs="+", default=[1, 2, 3])
    for n in p.parse_args().only:
        {1: fig1, 2: fig2, 3: fig3}[n]()


if __name__ == "__main__":
    main()
