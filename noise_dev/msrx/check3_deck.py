"""Check 3: msrnoise's TRIGA deck with every fuel cell cut at z = -10 cm, and
the four noise cases of configs/tfm/triga_h_R1.yaml on it.

msrnoise's nu_lower and nu_upper scale the production in the halves
[-40, -10) and [-10, 20) cm of its mesh R1. A noise perturbation here acts
on whole cells, and each of the 114 fuel cells spans the full fuel height,
so each is cut into two cells with the same material. The deck itself is
read from the msrnoise checkout and not modified.

Cases (production detector, per unit steady birth rate, k the static k):
  nu, nu_lower, nu_upper   `fission` = 1 in all / lower / upper fuel cells.
      K = T1 / T0 + S, with T1 and T0 the nu-fission rates of the noise and
      static phases and S the region's share of T0 (msrnoise's direct term:
      the extra neutrons at the fission instant)
  src   external source: prompt sites of the static fission bank.
      K = T1 / k per source neutron, no direct term

  check   the split against the original deck: axial limits, material and
          half at random points, and a static MG run in which the halves'
          cell tallies must equal the mesh tallies -> check3_deck.md
  source  prompt sites of the static MG run -> src_prompt.h5
  norm    normalisation of the cases, with noise.keff = 2: the chains die in
          a few generations and the responses are known -> check3_norm.md
  noise   replicas of the cases -> check3_noise_<case>_<omega><tag>.npz
          (before the gate is set: for smoke runs only)

Uses the library and statepoints of check3_library.py (--tag selects them).
"""
import argparse
import os
import re
import sys
from pathlib import Path

import numpy as np
import openmc

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import check3_library as c3  # noqa: E402
from harness import run_replicas  # noqa: E402

Z_CUT = -10.0
UPPER_ID = 100000                        # upper cell: id of the lower + this
CASES = ("nu", "nu_lower", "nu_upper", "src")


# ------------------------------------------------------------- split

def fuel_cells(geometry, names):
    """Cells filled with one of the named fuel materials, by id."""
    return [c for _, c in sorted(geometry.get_all_cells().items())
            if isinstance(c.fill, openmc.Material) and c.fill.name in names]


def z_offset(cell, cells):
    """Global z of the origin of the cell's universe. Only pure
    translations are expected on the way down."""
    if len(cell.paths) != 1:
        raise SystemExit(f"fuel cell {cell.id} has {len(cell.paths)} "
                         "instances, expected 1")
    if any(int(x) for x in re.findall(r"l\d+\([-\d]+,[-\d]+,([-\d]+)\)",
                                      cell.paths[0])):
        raise SystemExit(f"fuel cell {cell.id}: axial lattice levels")
    dz = 0.0
    for i in re.findall(r"c(\d+)", cell.paths[0]):
        c = cells[int(i)]
        if c.rotation is not None:
            raise SystemExit(f"cell {c.id} above fuel cell {cell.id} is "
                             "rotated")
        if c.translation is not None:
            dz += float(c.translation[2])
    return dz


def split_fuel(model, names):
    """Cut the fuel cells at Z_CUT in place. The lower part keeps the cell
    and its id. Returns (lower, upper) lists of cells."""
    g = model.geometry
    g.determine_paths()
    cells = g.get_all_cells()
    owner = {i: u for u in g.get_all_universes().values() for i in u.cells}
    planes, lower, upper = {}, [], []
    for c in fuel_cells(g, names):
        z = round(Z_CUT - z_offset(c, cells), 10)
        if z not in planes:
            planes[z] = openmc.ZPlane(z, surface_id=UPPER_ID + len(planes))
        up = openmc.Cell(cell_id=UPPER_ID + c.id, name=f"{c.name} upper",
                         fill=c.fill, region=c.region & +planes[z])
        up.temperature = c.temperature
        c.region = c.region & -planes[z]
        owner[c.id].add_cell(up)
        lower.append(c)
        upper.append(up)
    return lower, upper


def fuel_names():
    m = c3.deck()
    return {x.name for x in m.geometry.get_all_materials().values()
            if "U235" in x.get_nuclides()}


def split_mg_model(a, library=None):
    lib = library or (a.out / c3.FORWARD).resolve()
    if not lib.exists():
        # OpenMC would otherwise generate a library of its own
        raise SystemExit(f"no library {lib}")
    model = c3.mg_model(lib, a)
    lower, upper = split_fuel(model, fuel_names())
    if len(lower) != 114:
        raise SystemExit(f"{len(lower)} fuel cells found, expected 114")
    return model, lower, upper


# ------------------------------------------------------------- cases

def eta_default(w):
    """Provisional: growth of sum|w|, about w Lambda / (2 eta) per
    generation, kept below a third of beta (check2_log.md, amendment 1)."""
    return max(1.0, float(np.ceil(1.5 * w * 5.13e-5 / 7.16e-3)))


def noise_model(case, w, k, a):
    """Model of one case at angular frequency w (rad/s)."""
    model, lower, upper = split_mg_model(a)
    s = model.settings
    s.run_mode = "fixed source"
    s.inactive = 0
    s.particles, s.batches = a.n_particles, a.n_batches
    noise = {"frequency": w / (2 * np.pi), "eta": a.eta or eta_default(w),
             "keff": k}
    if case == "src":
        s.source = [openmc.FileSource(str((a.out / "src_prompt.h5")
                                          .resolve()))]
    else:
        cells = {"nu": lower + upper, "nu_lower": lower,
                 "nu_upper": upper}[case]
        noise.update(nskip=a.nskip, static_inactive=a.static_inactive,
                     perturbations=[{"cells": cells, "fission": 1.0}])
    if a.cancel:
        cm = openmc.RegularMesh()
        cm.lower_left, cm.upper_right = c3.R1[0], c3.R1[1]
        cm.dimension = [int(x) for x in a.cancel.split(",")]
        noise["cancellation_mesh"] = cm
    s.noise = noise
    # layers of R1; its x-y extent holds all the fuel
    mesh = openmc.RegularMesh()
    mesh.lower_left, mesh.upper_right = c3.R1[0], c3.R1[1]
    mesh.dimension = (1, 1, 10)
    t = openmc.Tally(name="prod")
    t.filters = [openmc.MeshFilter(mesh), openmc.NoisePhaseFilter(),
                 openmc.ComplexPartFilter()]
    t.scores = ["nu-fission"]
    model.tallies = openmc.Tallies([t])
    return model


def response(case, v, k):
    """K per replica from the tally (replica, layer, phase)."""
    if case == "src":
        return v.reshape(len(v), 10, -1)[:, :, -1].sum(1) / k
    T0, T1 = v[:, :, 0].real, v[:, :, 1]
    share = {"nu": T0.sum(1), "nu_lower": T0[:, :5].sum(1),
             "nu_upper": T0[:, 5:].sum(1)}[case]
    return (T1.sum(1) + share) / T0.sum(1)


# ------------------------------------------------------------- steps

def mg_statepoint(a):
    return a.out / "mg" / f"statepoint.{a.inactive + a.active}.h5"


def cmd_check(a):
    L = []

    def log(x=""):
        print(x, flush=True)
        L.append(x)
    names = fuel_names()
    ref, new = c3.deck(), c3.deck()
    n0 = len(ref.geometry.get_all_cells())
    lower, upper = split_fuel(new, names)
    g = new.geometry
    log("# Check 3: the deck with the fuel cut at z = -10 cm")
    log("")
    log(f"msrnoise {c3.git(c3.MSRNOISE)}, openmc-dev {c3.git(c3.SRC)}, host "
        f"{os.uname().nodename}.")
    log("")
    log(f"- {len(lower)} fuel cells cut; cells {n0} -> "
        f"{len(g.get_all_cells())}. Local cut planes: "
        + ", ".join(f"{s.z0:.5f}" for i, s in
                    sorted(g.get_all_surfaces().items()) if i >= UPPER_ID)
        + " cm (the fuel universes are shifted in z).")

    # random points: same material, and the half given by z
    rng = np.random.default_rng(1)
    lo, hi = np.array(c3.R1[0]), np.array(c3.R1[1])
    lo_ids, up_ids = {c.id for c in lower}, {c.id for c in upper}
    n = {"fuel": 0, "other": 0, "bad": 0}
    zf = []
    near = rng.uniform(lo, hi, (a.points, 3))
    near[::4, 2] = Z_CUT + rng.normal(0, 1e-3, near[::4].shape[0])
    for p in near:
        x, y = (h.find(tuple(p))[-1] for h in (ref.geometry, g))
        same = getattr(x.fill, "id", None) == getattr(y.fill, "id", None)
        if x.id in lo_ids:
            n["fuel"] += 1
            zf.append(p[2])
            ok = same and y.id == x.id + UPPER_ID * (p[2] > Z_CUT)
        else:
            n["other"] += 1
            ok = same and y.id == x.id
        n["bad"] += not ok
    log(f"- {len(near)} random points in R1, a quarter of them within "
        f"about 10 microns of the cut: {n['fuel']} in fuel (z {min(zf):.2f} to "
        f"{max(zf):.2f} cm), {n['other']} elsewhere, {n['bad']} wrong.")

    # static MG run: cells against the mesh in the same run
    model, lower, upper = split_mg_model(a)
    t = openmc.Tally(name="halves")
    t.filters = [openmc.CellFilter(lower + upper)]
    t.scores = ["nu-fission"]
    model.tallies.append(t)
    sub = a.out / "mg_split"
    model.settings.seed = a.seed + 50     # independent of the uncut run
    sp = c3.execute(model, sub, a)
    d = c3.read(sp)
    with openmc.StatePoint(sp) as s:
        c = s.get_tally(name="halves").mean.ravel()
    h = np.array([c[:len(lower)].sum(), c[len(lower):].sum()])
    m = np.array([d["P"][:5].sum(), d["P"][5:].sum()])
    out = (sub / "openmc.out").read_text()
    lost = len(re.findall(r"could not be located|lost", out))
    log(f"- Static MG run, {a.particles} x ({a.inactive} + {a.active}): "
        f"halves from cells against mesh R1, relative difference "
        f"{h[0] / m[0] - 1:+.1e} (lower), {h[1] / m[1] - 1:+.1e} (upper); "
        f"lost particles {lost}.")
    r = c3.read(mg_statepoint(a))
    dk = d["k"] - r["k"]
    s0 = r["P"][:5].sum() / r["P"].sum()
    log(f"- Against the uncut deck: k {dk.n * 1e5:+.0f} ± {dk.s * 1e5:.0f} "
        f"pcm; lower half's share {m[0] / m.sum():.4f} against {s0:.4f}.")
    ok = (n["bad"] == 0 and np.abs(h / m - 1).max() < 1e-9 and lost == 0
          and abs(dk.n) < 3 * dk.s and len(lower) == 114)
    log("")
    log(f"Split: {'PASS' if ok else 'FAIL'}")
    (HERE / f"check3_deck{a.tag}.md").write_text("\n".join(L) + "\n")


def cmd_source(a):
    """Prompt sites of the last static MG generation. An MG statepoint holds
    the group index (0 fastest) in place of the energy, while a source file
    is read in eV, so the index becomes the group's middle energy."""
    import h5py
    with h5py.File(a.out / c3.FORWARD, "r") as f:
        e = np.sort(f.attrs["group structure"])[::-1]      # fastest first
    mid = (e[1:] + e[:-1]) / 2
    with h5py.File(mg_statepoint(a), "r") as f:
        b = f["source_bank"][()]
    p = b[b["delayed_group"] == 0].copy()
    if (p["E"] != p["E"].astype(int)).any() or p["E"].max() >= len(mid):
        raise SystemExit("the statepoint does not hold group indices")
    p["E"] = mid[p["E"].astype(int)]
    dst = a.out / "src_prompt.h5"
    parts = [openmc.SourceParticle(r=tuple(x["r"]), u=tuple(x["u"]),
                                   E=float(x["E"])) for x in p]
    openmc.write_source_file(parts, dst)
    r = c3.read(mg_statepoint(a))
    print(f"wrote {dst}: {len(p)} prompt of {len(b)} sites (delayed "
          f"{1 - len(p) / len(b):.2e}); share below {Z_CUT:g} cm "
          f"{(p['r']['z'] < Z_CUT).mean():.4f} ± "
          f"{0.5 / len(p)**0.5:.4f}, tally "
          f"{r['P'][:5].sum() / r['P'].sum():.4f}; mean energy "
          f"{p['E'].mean() / 1e6:.2f} MeV", flush=True)


def cmd_norm(a):
    """With noise.keff = K far above k, x = k N(s) F(s) / K is the ratio of
    one fission generation to the last. For a source with the shape of the
    static one: src (k / K) F / (1 - x), nu 1 + F x / (1 - x), F the flight
    factor 1 / (1 + s Lambda). nu_lower + nu_upper must equal nu. The static
    mode is the exact one only for F and N near 1, so w is small."""
    K, w = 2.0, 1.0
    k = c3.read(a.kfrom or mg_statepoint(a))["k"].n
    s, lam, b = 1j * w, np.array(c3_lambda()), np.array(c3_beta())
    # beta_eff, not the physical fraction: the response weights the delayed
    # source by its importance
    N = 1 - (b * 7.16e-3 * s / (s + lam)).sum()
    F = 1 / (1 + s * 5.134e-5)
    x = k * N * F / K
    want = {"src": k / K * F / (1 - x), "nu": 1 + F * x / (1 - x)}
    a.k, a.omegas, a.eta, a.label = K, f"{w:g}", 1.0, a.label + "_norm"
    a.nskip, a.n_batches, a.cases = 2, 10, ",".join(CASES)
    a.static_inactive = 30
    res = cmd_noise(a)
    want["nu_lower + nu_upper"] = want["nu"]
    res["nu_lower + nu_upper"] = res["nu_lower"] + res["nu_upper"]
    L = ["# Check 3: normalisation of the noise cases", "",
         f"noise.keff {K:g}, {w:g} rad/s, k {k:.5f}; {a.reps} replicas; host "
         f"{os.uname().nodename}, openmc-dev {c3.git(c3.SRC)}.", "",
         "| case | expected | result | z (Re, Im) |", "|---|---|---|---|"]
    ok = True
    for c, e in want.items():
        m = res[c].mean()
        u = [f(res[c]).std(ddof=1) / a.reps**0.5 for f in (np.real, np.imag)]
        z = (m - e).real / u[0], (m - e).imag / u[1]
        ok &= max(map(abs, z)) < 3
        L.append(f"| {c} | {e:.5f} | {m:.5f} ± {u[0]:.5f} ± {u[1]:.5f}j | "
                 f"{z[0]:+.2f}, {z[1]:+.2f} |")
    L += ["", f"Normalisation: {'PASS' if ok else 'FAIL'}"]
    print("\n".join(L), flush=True)
    (HERE / f"check3_norm{a.tag}.md").write_text("\n".join(L) + "\n")


def cmd_noise(a):
    res = {}
    sys.path.insert(0, str(HERE.parent / "stage6"))
    import run_stage6 as s6
    k = a.k or c3.read(mg_statepoint(a))["k"].n
    beta = 7.16e-3
    for case in a.cases.split(","):
        for w in [float(x) for x in a.omegas.split(",")]:
            tag = f"{case}_{w:g}{a.tag}{a.label}"
            model = noise_model(case, w, k, a)   # only the seed changes
            out = run_replicas(
                lambda: model, a.out / f"noise_{tag}",
                n_rep=a.reps, tally_names=("prod",), base_seed=a.base_seed,
                extra=None if case == "src" else s6.read_source)
            v = out["values"]["prod"].reshape(a.reps, 10, -1)
            K = response(case, v, k)
            se = K.std(ddof=1) / a.reps**0.5
            s = 1j * w
            lam, b = np.array(c3_lambda()), np.array(c3_beta())
            D = s * 5.134e-5 + (b * beta * s / (s + lam)).sum()
            pk = (1 / D if case == "src" else (1 + s * 5.134e-5) / D)
            line = (f"{case}, {w:g} rad/s, eta {a.eta or eta_default(w):g}: "
                    f"K = {K.mean():.4g} (se {se:.2g})")
            if case in ("nu", "src") and not a.label.endswith("_norm"):
                line += f"; one-point estimate {pk:.4g}"
            src = None
            if case != "src":
                src = np.array([e["source"][0] for e in out["extras"]])
                T0 = v[:, :, 0].real
                part = {"nu": slice(0, 10), "nu_lower": slice(0, 5),
                        "nu_upper": slice(5, 10)}[case]
                N = 1 - (b * a.beta0 * s / (s + lam)).sum()
                q = src / (T0[:, part].sum(1) / k * N)
                line += (f"; source over N(s) x static production / k: "
                         f"{q.mean():.4f} (se "
                         f"{q.std(ddof=1) / a.reps**0.5:.1g})")
            print(line + f"; {out['times'].mean():.0f} s per replica",
                  flush=True)
            np.savez(HERE / f"check3_noise_{tag}.npz", v=v, K=K, k=k, w=w,
                     src=0 if src is None else src, times=out["times"])
            res[case] = K
    return res


def c3_lambda():
    """Family decay constants of the library (first fuel material)."""
    return _family()[0]


def c3_beta():
    """Family shares of the delayed yield (sum 1)."""
    return _family()[1]


def _family(_cache={}):
    import h5py
    if not _cache:
        with h5py.File(_family.lib, "r") as f:
            g = next(f[n] for n in f if n.startswith("fuel"))
            t = g[next(x for x in g if x.endswith("K"))]
            d = t["delayed-nu-fission"][()][:, -1]
            _cache["x"] = t["decay-rate"][()], d / d.sum()
    return _cache["x"]


def main():
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("steps", nargs="+",
                   choices=["check", "source", "norm", "noise"])
    p.add_argument("--tag", default="")
    p.add_argument("--particles", type=int, default=1000000)
    p.add_argument("--inactive", type=int, default=50)
    p.add_argument("--active", type=int, default=400)
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--threads", type=int, default=None, help="per rank")
    p.add_argument("--mpi-args", default=None)
    p.add_argument("--points", type=int, default=20000)
    p.add_argument("--cases", default=",".join(CASES))
    p.add_argument("--omegas", default="1,100", help="rad/s")
    p.add_argument("--reps", type=int, default=20)
    p.add_argument("--n-particles", type=int, default=20000)
    p.add_argument("--n-batches", type=int, default=20)
    p.add_argument("--nskip", type=int, default=20)
    p.add_argument("--static-inactive", type=int, default=100)
    p.add_argument("--base-seed", type=int, default=71001)
    p.add_argument("--eta", type=float, default=None)
    p.add_argument("--cancel", default=None,
                   help="weight-cancellation bins over R1, nx,ny,nz")
    p.add_argument("--k", type=float, default=None, help="noise keff")
    p.add_argument("--kfrom", default=None,
                   help="norm: statepoint for the static k")
    p.add_argument("--label", default="", help="suffix of noise outputs")
    p.add_argument("--beta0", type=float, default=6.4638e-3,
                   help="physical delayed fraction (check3_library.md)")
    a = p.parse_args()
    a.out = HERE / f"work_check3/lib{a.tag}"
    _family.lib = a.out / c3.FORWARD
    for s in a.steps:
        print(f"== {s}", flush=True)
        globals()[f"cmd_{s}"](a)


if __name__ == "__main__":
    main()
