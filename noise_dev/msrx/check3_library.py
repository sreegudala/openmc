"""Check 3: multigroup kinetics library for msrnoise's TRIGA deck, and its
static comparison with continuous energy.

The library has the form of the branch's TRIGA library (N5): CASMO-70, one
set per material, 32 equal scattering-angle bins, six delayed families with
their own spectra, inverse velocity. It is made with ce_mg_triga's functions,
imported unchanged (step1d_mgxs, repair_mgxs, step1e_kinetics_mgxs). The deck
is read from the msrnoise checkout, which is not modified.

  run     CE eigenvalue run with all library tallies, IFP and nu-fission on
          the TFM mesh R1
  prompt  CE eigenvalue run without delayed neutrons (for 1 - k_p/k)
  build   the libraries from the statepoint, with repairs; then the copy with
          one multiplicity per row (stage 9b: OpenMC samples that exactly)
  static  MG eigenvalue runs, with and without delayed neutrons, and the
          comparison table -> check3_library.md

Libraries and statepoints stay in work_check3/ (ignored by git and by the
copy-back rsync). Locations: TRIGA_DIR (ce_mg_triga), MSRNOISE_DIR.
"""
import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path
from types import SimpleNamespace

import h5py
import numpy as np
import openmc

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
FLAVOUR = "hist32"
GROUPS = "CASMO-70"
R1 = ((-26.0, -26.0, -40.0), (26.0, 26.0, 20.0), (10, 10, 10))


def first_dir(env, probe, *cands):
    if os.environ.get(env):
        cands = (Path(os.environ[env]),)
    for c in cands:
        if (c / probe).exists():
            return c
    raise SystemExit(f"{probe} not found; set {env} (looked in "
                     + ", ".join(map(str, cands)) + ")")


SRC = ROOT.parent                       # openmc-dev
TRIGA = first_dir("TRIGA_DIR", "step1e_kinetics_mgxs.py",
                  SRC.parent.parent / "ce_mg_triga",
                  SRC.parent / "ce_mg_triga")
MSRNOISE = first_dir("MSRNOISE_DIR", "reactors/TRIGA-OpenMC_v0/geometry.xml",
                     SRC.parent / "msrnoise", Path.home() / "msrnoise")
DECK = MSRNOISE / "reactors/TRIGA-OpenMC_v0"
sys.path[:0] = [str(TRIGA), str(ROOT / "common")]
import step1d_mgxs as s1d  # noqa: E402
import step1e_kinetics_mgxs as s1e  # noqa: E402
import repair_mgxs  # noqa: E402
import adjoint_noise_lib as anl  # noqa: E402

BASE = f"mgxs_{GROUPS}_{FLAVOUR}.h5"
FORWARD = "casmo70_hist32_kin_cm.h5"    # the library for forward runs


def git(d):
    return subprocess.run(["git", "-C", str(d), "rev-parse", "--short",
                           "HEAD"], capture_output=True,
                          text=True).stdout.strip() or "?"


FIX_OVERLAP = False           # see fix_overlap; the default is the shipped deck


def fix_overlap(model):
    """Exclude the shroud from the graphite reflector, as CoreForge does
    since its commit e0ed48b. In the deck msrnoise ships (as of 0.5.0) the
    two overlap for z = -28 to 3.3 cm, the lower part of the core included,
    and the material a neutron sees there depends on how its cell was
    found."""
    cells = {c.name: c for c in model.geometry.get_all_cells().values()}
    r, s = cells["reflector"], cells["shroud"]
    probe = (0.0, -13.5, -10.0)
    if probe not in r.region:
        return False
    r.region = r.region & ~s.region
    if probe in r.region or probe not in s.region:
        raise SystemExit("the reflector still overlaps the shroud")
    return True


def deck():
    model = openmc.Model.from_xml(*[DECK / f"{n}.xml" for n in
                                    ("geometry", "materials", "settings")])
    model.tallies = openmc.Tallies()
    if FIX_OVERLAP:
        fix_overlap(model)
    return model


def materials_of(model):
    return sorted(model.geometry.get_all_materials().values(),
                  key=lambda m: m.id)


def static_tallies():
    mesh = openmc.RegularMesh()
    mesh.lower_left, mesh.upper_right, mesh.dimension = R1
    prod = openmc.Tally(name="prod R1")
    prod.filters = [openmc.MeshFilter(mesh)]
    prod.scores = ["nu-fission"]
    tot = openmc.Tally(name="prod total")
    tot.scores = ["nu-fission", "delayed-nu-fission"]
    return [prod, tot]


def size(model, a):
    s = model.settings
    s.particles = a.particles
    s.inactive = a.inactive
    s.batches = a.inactive + a.active
    s.seed = a.seed
    s.output = {"summary": True, "tallies": False}


def execute(model, cwd, a):
    """Run in cwd unless its final statepoint exists already."""
    cwd.mkdir(parents=True, exist_ok=True)
    sp = cwd / f"statepoint.{model.settings.batches}.h5"
    if sp.exists():
        print(f"{sp} exists: not rerun", flush=True)
        return sp
    model.export_to_model_xml(cwd / "model.xml")
    cmd = (a.mpi_args.split() if a.mpi_args else []) + ["openmc"]
    if a.threads:
        cmd += ["-s", str(a.threads)]
    print(f"{time.ctime()}: {' '.join(cmd)} in {cwd}", flush=True)
    t0 = time.time()
    with open(cwd / "openmc.out", "w") as fh:
        r = subprocess.run(cmd, cwd=cwd, stdout=fh, stderr=subprocess.STDOUT)
    if r.returncode or not sp.exists():
        tail = (cwd / "openmc.out").read_text().splitlines()[-25:]
        raise SystemExit(f"OpenMC failed in {cwd} (code {r.returncode}):\n"
                         + "\n".join(tail))
    print(f"{time.ctime()}: done, {time.time() - t0:.0f} s", flush=True)
    return sp


# ------------------------------------------------------------- CE

def cmd_run(a):
    model = deck()
    a.out.mkdir(parents=True, exist_ok=True)
    model.export_to_model_xml(a.out / "deck.xml")     # step1e's input
    mats = materials_of(model)
    size(model, a)
    model.settings.ifp_n_generation = 10
    lib = s1d.make_library(model.geometry, mats, GROUPS, FLAVOUR)
    lib.add_to_tallies(model.tallies, merge=True)
    K, _, _ = s1e.delayed_families()
    for x in s1e.libraries(model.geometry, mats, K):
        x.add_to_tallies(model.tallies, merge=True)
    ifp = openmc.Tally(name="ifp")
    ifp.scores = ["ifp-time-numerator", "ifp-beta-numerator",
                  "ifp-denominator"]
    model.tallies.extend([ifp] + static_tallies())
    print(f"{len(mats)} materials, {len(model.tallies)} tallies, {K} delayed "
          f"families, {a.particles} x ({a.inactive} + {a.active})",
          flush=True)
    execute(model, a.out / "ce", a)


def cmd_prompt(a):
    model = deck()
    size(model, a)
    model.settings.create_delayed_neutrons = False
    execute(model, a.out / "ce_prompt", a)


# ------------------------------------------------------------- library

def ce_statepoint(a, sub="ce"):
    return a.out / sub / f"statepoint.{a.inactive + a.active}.h5"


def cmd_build(a):
    if (a.out / FORWARD).exists():
        print(f"{a.out / FORWARD} exists: not rebuilt", flush=True)
        return
    model = openmc.Model.from_model_xml(a.out / "deck.xml")
    mats = materials_of(model)
    names = [s1d.library_name(m) for m in mats]
    lib = s1d.make_library(model.geometry, mats, GROUPS, FLAVOUR)
    base = a.out / BASE
    with openmc.StatePoint(ce_statepoint(a)) as sp:
        lib.load_from_statepoint(sp)
    lib.create_mg_library(xs_type="macro",
                          xsdata_names=names).export_to_hdf5(base)
    s1d.check_chi(base)
    quality = {"quality": {f"{GROUPS}_{FLAVOUR}":
                           s1d.quality(lib, FLAVOUR, mats)}}
    (a.out / "mgxs_quality.json").write_text(json.dumps(quality))
    log = repair_mgxs.repair(base, quality)
    (a.out / "repair_log.json").write_text(json.dumps({base.name: log}))
    print(f"wrote {base}; {len(log)} materials replaced by a donor",
          flush=True)
    s1e.cmd_build(SimpleNamespace(model=a.out / "deck.xml", base=base,
                                  statepoint=ce_statepoint(a),
                                  old_statepoint=None, out=a.out))
    tmp = a.out / "cm.tmp.h5"
    rep = anl.constant_multiplicity_library(a.out / s1e.VECTOR, tmp)
    os.replace(tmp, a.out / FORWARD)
    print(f"wrote {a.out / FORWARD}: {rep}", flush=True)


# ------------------------------------------------------------- MG

def mg_model(library, a):
    model = deck()
    model.convert_to_multigroup(method="material_wise", groups=GROUPS,
                                mgxs_path=str(library),
                                overwrite_mgxs_library=False)
    model.materials.cross_sections = str(library)
    model.tallies = openmc.Tallies(static_tallies())
    size(model, a)
    model.settings.run_mode = "eigenvalue"
    return model


def prompt_only(src, dst):
    shutil.copyfile(src, dst)
    with h5py.File(dst, "r+") as f:
        for g in f.values():
            for k, t in g.items() if isinstance(g, h5py.Group) else ():
                if k.endswith("K") and "delayed-nu-fission" in t:
                    t["delayed-nu-fission"][...] = 0.0


def read(sp):
    with openmc.StatePoint(sp) as s:
        o = {"k": s.keff}
        try:
            t = s.get_tally(name="prod R1")
            o["P"], o["s"] = (x.reshape(10, 10, 10)
                              for x in (t.mean, t.std_dev))
            t = s.get_tally(name="prod total").mean.ravel()
            o["beta0"] = t[1] / t[0]
            o["kin"] = s.get_kinetics_parameters()
        except LookupError:
            pass
        return o


def cmd_static(a):
    lib = (a.out / FORWARD).resolve()
    plib = lib.with_name("prompt_only.h5")
    if not plib.exists():
        prompt_only(lib, plib)
    mg = read(execute(mg_model(lib, a), a.out / "mg", a))
    mgp = read(execute(mg_model(plib, a), a.out / "mg_prompt", a))
    ce = read(ce_statepoint(a))
    cep = read(ce_statepoint(a, "ce_prompt"))
    chk = json.loads((a.out / s1e.CHECKS).read_text())
    q = json.loads((a.out / "mgxs_quality.json").read_text())
    L = []

    def log(x=""):
        print(x, flush=True)
        L.append(x)
    log("# Check 3: multigroup library for msrnoise's TRIGA deck")
    log("")
    log(f"{GROUPS}, {FLAVOUR}, per material, from {a.particles} x {a.active} "
        f"active CE histories; the same number for the other runs. Host "
        f"{os.uname().nodename}, {a.threads or 'default'} threads per rank, "
        f"launcher '{a.mpi_args or 'none'}'. openmc-dev {git(SRC)}, "
        f"ce_mg_triga {git(TRIGA)}, msrnoise {git(MSRNOISE)}, data "
        f"{Path(os.environ['OPENMC_CROSS_SECTIONS']).parent.name}.")
    log("")
    for n in ("geometry", "materials"):
        h = hashlib.sha256((DECK / f"{n}.xml").read_bytes()).hexdigest()
        log(f"- {n}.xml sha256 {h[:16]}")
    for f in (s1e.VECTOR, FORWARD):
        h = hashlib.sha256((a.out / f).read_bytes()).hexdigest()
        log(f"- {f} sha256 {h[:16]}")
    log("")
    log("| quantity | CE | MG | MG - CE |")
    log("|---|---|---|---|")
    d = mg["k"] - ce["k"]
    log(f"| k | {ce['k']:.5f} | {mg['k']:.5f} | {d.n * 1e5:+.0f} ± "
        f"{d.s * 1e5:.0f} pcm |")
    b = [1 - x["k"] / y["k"] for x, y in ((cep, ce), (mgp, mg))]
    r = b[1] / b[0] - 1
    log(f"| 1 - k_p/k | {b[0].n:.4e} ± {b[0].s:.1e} | {b[1].n:.4e} ± "
        f"{b[1].s:.1e} | {100 * r.n:+.2f} ± {100 * r.s:.2f} % |")
    log(f"| physical delayed fraction | {ce['beta0']:.4e} | "
        f"{mg['beta0']:.4e} | "
        f"{100 * (mg['beta0'] / ce['beta0'] - 1):+.2f} % |")
    p = [x["P"] / x["P"].sum() for x in (ce, mg)]
    e = [x["s"] / x["P"].sum() for x in (ce, mg)]
    lo = [x[:5].sum() for x in p]
    log(f"| production in z [-40, -10) | {lo[0]:.5f} | {lo[1]:.5f} | "
        f"{100 * (lo[1] / lo[0] - 1):+.2f} % |")
    log("")
    log(f"CE IFP: beta_eff {ce['kin'].beta_effective:.4e}, Lambda_eff "
        f"{ce['kin'].generation_time:.4e} s (published 7.166e-3 ± 0.24 %, "
        "5.1335e-5 s ± 0.07 %; k 0.99473). Lambda_eff in MG is not measured "
        "here: OpenMC has no IFP in multigroup mode.")
    log("")
    log("Axial production by 6 cm layer from z = -40 (share, MG/CE - 1):")
    z = [x.sum((1, 2)) for x in p]
    log("  " + "; ".join(f"{100 * u:.2f} % {100 * (v / u - 1):+.2f} %"
                         for u, v in zip(*z)))
    m = p[0] > 1e-3 * p[0].max()
    sg = np.hypot(e[0], e[1])[m]
    dp = (p[1] - p[0])[m]
    w = p[0][m]
    log(f"R1 bins above 1e-3 of the peak ({m.sum()}): production-weighted "
        f"rms of MG/CE - 1 {100 * np.sqrt((dp**2 / w).sum() / w.sum()):.2f} "
        f"%, of its statistical error "
        f"{100 * np.sqrt((sg**2 / w).sum() / w.sum()):.2f} %; largest "
        f"difference {100 * np.abs(dp / w).max():.1f} %.")
    log("")
    log("Library quality:")
    fuel = set(chk["fuel_materials"])
    Q = q["quality"][f"{GROUPS}_{FLAVOUR}"]
    for tag, sel in (("fuel", fuel), ("other", set(Q) - fuel)):
        v = sorted(((Q[n]["max_rel_err_total"], n) for n in sel),
                   reverse=True)
        log(f"- {tag} ({len(v)}): largest relative error of a group total, "
            f"median {np.median([x for x, _ in v]):.3f}; worst "
            + ", ".join(f"{n} {x:.2f}" for x, n in v[:4]))
    rep = json.loads((a.out / "repair_log.json").read_text())[BASE]
    log(f"- {len(rep)} materials with an empty group, replaced whole by a "
        "donor of the same name: "
        + (", ".join(f"{x['material']} ({len(x['empty_groups'])} groups)"
                     for x in rep) or "none"))
    iv = chk["inverse_velocity"]
    log(f"- 1/v: {iv['pooled_entries']} entries above 5 % error replaced by "
        "the pooled group value")
    sp = chk["split"]
    log(f"- prompt + delayed against nu-fission of the same run: largest "
        f"relative difference {sp['max_rel_vs_same_run_nu_fission']:.1e}")
    log("- fission data OpenMC reads: "
        + chk["files"]["vector"]["readable_fission_keys"][0]["path"])
    (HERE / f"check3_library{a.tag}.md").write_text("\n".join(L) + "\n")


def main():
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("steps", nargs="+",
                   choices=["run", "prompt", "build", "static"])
    p.add_argument("--particles", type=int, default=1000000)
    p.add_argument("--inactive", type=int, default=50)
    p.add_argument("--active", type=int, default=400)
    p.add_argument("--seed", type=int, default=1)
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
