"""Check 3: Lambda_eff and beta_eff of the multigroup library, by static
eigenvalue runs (OpenMC has no IFP in multigroup mode).

  Lambda  add alpha/v to the absorption of every material. First-order
          perturbation theory gives d(1/k)/d(alpha) = <a, phi/v> / <a, F phi>
          at alpha = 0, a the adjoint flux: Lambda_eff as OpenMC's IFP
          defines it.
  beta    scale the delayed yields by 1 + b. d(ln k)/db at b = 0 is
          <a, F_d phi> / <a, F phi> = beta_eff. 1 - k_p/k is the secant to
          b = -1 and differs from it at second order.

Both slopes come from a parabola through three points, 0 included.

  test    both, on Check 2's slab with S_N, against the adjoint integrals
  run     the MG eigenvalue runs on the library of check3_library.py
          (needs its `mg` and `mg_prompt` statepoints)
  fit     the slopes against CE IFP -> check3_kinetics.md

The parabola is biased when k bends faster with alpha than on the slab, as it
does here (long-lived neutrons in the reflector and pool). So the same alpha
is also applied in CE, where Lambda_eff is known from IFP:
  ce      CE runs with alpha/v from added B10 (sigma v constant within 0.1 %
          up to 1 eV and 0.6 % at 100 eV)
  cefit   MG against CE at equal alpha, and the parabola's bias in CE
          -> check3_alpha_ce.md
"""
import argparse
import os
import shutil
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
ALPHAS = [400.0, 800.0]                   # 1/s
BS = [-1.0, 2.0]                          # -1 is check3_library's mg_prompt


def slope(x1, x2):
    """Weights (w0, w1, w2) of the derivative at 0 of the parabola through
    (0, x1, x2)."""
    w1, w2 = x2 / (x1 * (x2 - x1)), -x1 / (x2 * (x2 - x1))
    return -w1 - w2, w1, w2


# ------------------------------------------------------------- S_N test

def cmd_test(a):
    sys.path[:0] = [str(ROOT / d) for d in ("common", "reference")]
    sys.path.insert(0, str(HERE))
    from check2_slab import REGIONS, XS, material
    from noise_common import Material
    from ref_sn1d import Slab

    def slab(alpha=0.0, b=0.0):
        mats = {}
        for m in XS:
            x = material(m)
            mats[m] = Material(x.total + alpha * x.inv_v, x.scatter, x.inv_v,
                               x.nu_fission_p, x.nu_fission_d * (1 + b),
                               x.chi_p, x.chi_d, x.lam)
        return Slab([(w, mats[m], int(4 * w)) for w, m in REGIONS],
                    bc=("reflective", "reflective"), n_angles=16)

    fwd, adj = slab(), slab()
    k0, phi = fwd.eigenvalue()
    adj.eigenvalue(adjoint=True)
    psi, psia = fwd.static_angular(), adj.static_angular()
    n = psi.shape[1] // 2                 # adjoint direction is -mu
    psia = np.concatenate([psia[:, n:], psia[:, :n]], axis=1)
    iv = fwd.materials[0].inv_v
    # <a, phi/v> over angle, <a, F phi> isotropic (source S/2 per unit mu)
    num = np.einsum("i,m,img,img,g->", fwd.h, fwd.w, psia, psi, iv)
    P = D = 0.0
    for i, j in enumerate(fwd.mat_index):
        m, aw = fwd.materials[j], adj.phi0[i] * fwd.h[i] / 2
        d = sum((aw @ m.chi_d[q]) * (m.nu_fission_d[q] @ phi[i])
                for q in range(m.lam.size))
        P += (aw @ m.chi_p) * (m.nu_fission_p @ phi[i]) + d
        D += d
    L, B = num / P, D / P
    print(f"S_N slab: k {k0:.7f}, adjoint integrals Lambda {L:.6e} s, "
          f"beta_eff {B:.6e}")

    def inv(alpha):
        return 1 / slab(alpha).eigenvalue()[0]

    def lnk(b):
        return np.log(slab(b=b).eigenvalue()[0])
    for h in (1.0, 200.0, 400.0, 800.0):
        s = (inv(h) - 1 / k0) / h
        w = slope(h, 2 * h)
        q = w[0] / k0 + w[1] * inv(h) + w[2] * inv(2 * h)
        print(f"  alpha {h:g}: secant {100 * (s / L - 1):+.4f} %, parabola "
              f"(0, {h:g}, {2 * h:g}) {100 * (q / L - 1):+.4f} %")
    for b in (1e-3, -1.0, 2.0):
        print(f"  b {b:g}: secant of ln k "
              f"{100 * ((lnk(b) - np.log(k0)) / b / B - 1):+.4f} %")
    w = slope(*BS)
    q = w[0] * np.log(k0) + w[1] * lnk(BS[0]) + w[2] * lnk(BS[1])
    print(f"  b parabola (0, {BS[0]:g}, {BS[1]:g}): {100 * (q / B - 1):+.4f}"
          " %")


# ------------------------------------------------------------- MG runs

def perturb(src, dst, alpha=0.0, b=0.0):
    """Copy a library, adding alpha/v to absorption and total and scaling
    the delayed yields by 1 + b."""
    import h5py
    tmp = dst.with_suffix(".tmp")
    shutil.copyfile(src, tmp)
    n = 0
    with h5py.File(tmp, "r+") as f:
        for g in f.values():
            if not isinstance(g, h5py.Group):
                continue
            for name, t in g.items():
                if not name.endswith("K") or "absorption" not in t:
                    continue
                n += 1
                if alpha:
                    iv = t["inverse-velocity"][...]
                    for q in ("absorption", "total"):
                        t[q][...] = t[q][...] + alpha * iv.reshape(
                            t[q].shape)
                if b and "delayed-nu-fission" in t:
                    t["delayed-nu-fission"][...] *= 1 + b
    os.replace(tmp, dst)
    return n


def cases():
    return ([(f"mg_a{x:g}", dict(alpha=x)) for x in ALPHAS]
            + [(f"mg_b{x:g}", dict(b=x)) for x in BS if x != -1])


def cmd_run(a):
    import check3_library as c3
    lib = (a.out / c3.FORWARD).resolve()
    for name, kw in cases():
        plib = lib.with_name(f"{name}.h5")
        if not plib.exists():
            print(f"{plib.name}: {perturb(lib, plib, **kw)} data sets, {kw}",
                  flush=True)
        a.seed += 1                       # independent of the mg run
        c3.execute(c3.mg_model(plib, a), a.out / name, a)


def cmd_fit(a):
    import check3_library as c3
    from uncertainties import umath
    N = a.inactive + a.active

    def rd(sub):
        return c3.read(a.out / sub / f"statepoint.{N}.h5")
    ce = rd("ce")
    k = {n: rd(n)["k"] for n in ["mg", "mg_prompt"] + [c[0] for c in cases()]}
    L = []

    def log(x=""):
        print(x, flush=True)
        L.append(x)
    log("# Check 3: Lambda_eff and beta_eff of the multigroup library")
    log("")
    log(f"{a.particles} x {a.active} active histories per run; host "
        f"{os.uname().nodename}; openmc-dev {c3.git(c3.SRC)}.")
    log("")
    log("| run | k |")
    log("|---|---|")
    for n, x in k.items():
        log(f"| {n} | {x.n:.5f} ± {x.s:.5f} |")
    log("")
    k0 = k["mg"]
    ka = [k[f"mg_a{x:g}"] for x in ALPHAS]
    w = slope(*ALPHAS)
    lam = w[0] / k0 + w[1] / ka[0] + w[2] / ka[1]
    w = slope(*BS)
    beta = (w[0] * umath.log(k0) + w[1] * umath.log(k["mg_prompt"])
            + w[2] * umath.log(k[f"mg_b{BS[1]:g}"]))
    kin = ce["kin"]
    log("| quantity | CE (IFP) | MG | MG/CE - 1 |")
    log("|---|---|---|---|")
    for n, c, m in (("Lambda_eff (s)", kin.generation_time, lam),
                    ("beta_eff", kin.beta_effective, beta)):
        r = m / c - 1
        log(f"| {n} | {c.n:.4e} ± {c.s:.1e} | {m.n:.4e} ± {m.s:.1e} | "
            f"{100 * r.n:+.2f} ± {100 * r.s:.2f} % |")
    log("")
    log("Secants 1/k: " + ", ".join(
        f"alpha {x:g}: {(1 / q - 1 / k0) / x:.4e} s"
        for x, q in zip(ALPHAS, ka)))
    (HERE / f"check3_kinetics{a.tag}.md").write_text("\n".join(L) + "\n")


# ------------------------------------------------------------- CE runs

SIGMA_V = 3843.1065e-24 * 2.2000495e5      # B10 absorption, ENDF/B-VII.1


def add_boron(m, alpha):
    """Add B10 with alpha = N sigma v to a material, other atom densities
    unchanged."""
    import openmc
    n = alpha / SIGMA_V * 1e-24                             # atom/b-cm
    kinds = {x.percent_type for x in m.nuclides}
    if len(kinds) != 1:
        raise SystemExit(f"material {m.id}: mixed percent types")
    kind, = kinds
    total = sum(x.percent for x in m.nuclides)
    old = sum(m.get_nuclide_atom_densities().values())
    rho = n * openmc.data.atomic_mass("B10") / openmc.data.AVOGADRO * 1e24
    if m.density_units == "atom/b-cm" and kind == "ao":
        x, d = total * n / old, m.density + n
    elif m.density_units == "g/cm3":
        x = total * (n / old if kind == "ao" else rho / m.density)
        d = m.density + rho
    else:
        raise SystemExit(f"material {m.id}: {m.density_units}, {kind}")
    x += sum(y.percent for y in m.nuclides if y.name == "B10")
    if "B10" in m.get_nuclides():
        m.remove_nuclide("B10")
    m.add_nuclide("B10", x, kind)
    m.set_density(m.density_units, d)
    return n


def cmd_ce(a):
    import check3_library as c3
    for alpha in ALPHAS:
        model = c3.deck()
        worst = 0.0
        for m in c3.materials_of(model):
            r = m.get_nuclide_atom_densities()
            n = add_boron(m, alpha)
            q = m.get_nuclide_atom_densities()
            r["B10"] = r.get("B10", 0.0) + n
            worst = max([worst] + [abs(q[i] / r[i] - 1) for i in r])
        print(f"alpha {alpha:g}: {n:.4e} B10 atom/b-cm in "
              f"{len(c3.materials_of(model))} materials; largest relative "
              f"error of an atom density {worst:.1e}", flush=True)
        if worst > 1e-9:
            raise SystemExit("atom densities changed")
        c3.size(model, a)
        a.seed += 1
        c3.execute(model, a.out / f"ce_a{alpha:g}", a)


def cmd_cefit(a):
    import check3_library as c3
    N = a.inactive + a.active
    L = []

    def log(x=""):
        print(x, flush=True)
        L.append(x)

    def rd(sub):
        return c3.read(a.out / sub / f"statepoint.{N}.h5")
    ref = rd("ce")["kin"].generation_time
    k = {x: [rd(x)["k"]] + [rd(f"{x}_a{q:g}")["k"] for q in ALPHAS]
         for x in ("ce", "mg")}
    sec = {x: [(1 / q - 1 / v[0]) / al for al, q in zip(ALPHAS, v[1:])]
           for x, v in k.items()}
    log("# Check 3: the added absorption alpha/v in CE and in MG")
    log("")
    log(f"{a.particles} x {a.active} active histories per run; host "
        f"{os.uname().nodename}; openmc-dev {c3.git(c3.SRC)}. CE: alpha/v "
        "from B10.")
    log("")
    log("| alpha (1/s) | k CE | k MG | (1/k - 1/k0)/alpha CE (s) | MG (s) | "
        "MG/CE - 1 |")
    log("|---|---|---|---|---|---|")
    log(f"| 0 | {k['ce'][0].n:.5f} | {k['mg'][0].n:.5f} | | | |")
    for i, al in enumerate(ALPHAS):
        c, m = sec["ce"][i], sec["mg"][i]
        r = m / c - 1
        log(f"| {al:g} | {k['ce'][i + 1].n:.5f} | {k['mg'][i + 1].n:.5f} | "
            f"{c.n:.4e} ± {c.s:.1e} | {m.n:.4e} ± {m.s:.1e} | "
            f"{100 * r.n:+.2f} ± {100 * r.s:.2f} % |")
    log("")
    w = slope(*ALPHAS)
    par = {x: w[0] / v[0] + w[1] / v[1] + w[2] / v[2] for x, v in k.items()}
    r = par["ce"] / ref - 1
    log(f"Parabola in CE: {par['ce'].n:.4e} ± {par['ce'].s:.1e} s, against "
        f"IFP {ref.n:.4e} s: {100 * r.n:+.2f} ± {100 * r.s:.2f} % (the "
        "method's bias).")
    r = par["mg"] / par["ce"] - 1
    log(f"Parabola, MG/CE - 1: {100 * r.n:+.2f} ± {100 * r.s:.2f} %.")
    (HERE / f"check3_alpha_ce{a.tag}.md").write_text("\n".join(L) + "\n")


def main():
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("steps", nargs="+",
                   choices=["test", "run", "fit", "ce", "cefit"])
    p.add_argument("--particles", type=int, default=1000000)
    p.add_argument("--inactive", type=int, default=50)
    p.add_argument("--active", type=int, default=400)
    p.add_argument("--seed", type=int, default=101)
    p.add_argument("--threads", type=int, default=None, help="per rank")
    p.add_argument("--mpi-args", default=None, help='e.g. "ibrun"')
    p.add_argument("--tag", default="")
    a = p.parse_args()
    a.out = HERE / f"work_check3/lib{a.tag}"
    for s in a.steps:
        print(f"== {s}", flush=True)
        globals()[f"cmd_{s}"](a)


if __name__ == "__main__":
    main()
