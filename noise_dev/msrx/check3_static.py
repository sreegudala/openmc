"""Check 3, static step: k, beta_eff and Lambda_eff of the deck that msrnoise
ships (reactors/TRIGA-OpenMC_v0), continuous energy, with this branch's
OpenMC, against the values msrnoise publishes for it.

The deck is read from the msrnoise checkout and copied to a work directory;
nothing is written there. Added to it: IFP and tallies (kinetics scores,
nu-fission on the TFM mesh R1). Data: ENDF/B-VII.1, as msrnoise.

    python msrx/check3_static.py [--particles 20000] [--batches 150]
"""
import argparse
import hashlib
import os
import subprocess
import time
from pathlib import Path

import numpy as np
import openmc

HERE = Path(__file__).resolve().parent
DECK = Path.home() / "msrnoise/reactors/TRIGA-OpenMC_v0"
XS = Path.home() / "openmc-data/endfb-vii.1-hdf5/cross_sections.xml"
# docs/TRIGA_OPENMC_TFM.md and registers/triga_h.yaml at 365de00: k of the
# clean-base run; IFP means of 20 replicas with their relative errors
PUB = {"k": (0.99473, None), "beta": (7.166e-3, 0.236e-2 * 7.166e-3),
       "Lambda": (5.1335e-5, 0.072e-2 * 5.1335e-5)}
R1 = ((-26.0, -26.0, -40.0), (26.0, 26.0, 20.0), (10, 10, 10))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--particles", type=int, default=20000)
    p.add_argument("--batches", type=int, default=150)
    p.add_argument("--inactive", type=int, default=50)
    p.add_argument("--ifp", type=int, default=10)
    p.add_argument("--threads", type=int, default=12)
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--cross-sections", default=str(XS))
    p.add_argument("--deck", default=str(DECK))
    p.add_argument("--tag", default="")
    a = p.parse_args()
    openmc.config["cross_sections"] = a.cross_sections
    deck = Path(a.deck)
    model = openmc.Model.from_xml(*[deck / f"{n}.xml" for n in
                                    ("geometry", "materials", "settings")])
    s = model.settings
    s.particles, s.batches, s.inactive = a.particles, a.batches, a.inactive
    s.seed = a.seed
    s.ifp_n_generation = a.ifp
    ifp = openmc.Tally(name="ifp")
    ifp.scores = ["ifp-time-numerator", "ifp-beta-numerator",
                  "ifp-denominator"]
    mesh = openmc.RegularMesh()
    mesh.lower_left, mesh.upper_right, mesh.dimension = R1
    prod = openmc.Tally(name="prod")
    prod.filters = [openmc.MeshFilter(mesh)]
    prod.scores = ["nu-fission", "delayed-nu-fission"]
    tot = openmc.Tally(name="tot")
    tot.scores = ["nu-fission", "delayed-nu-fission"]
    model.tallies = openmc.Tallies([ifp, prod, tot])
    work = HERE / f"work_check3/static{a.tag}"
    work.mkdir(parents=True, exist_ok=True)
    model.export_to_model_xml(work / "model.xml")
    env = dict(os.environ, OPENMC_CROSS_SECTIONS=a.cross_sections)
    t0 = time.time()
    with open(work / "openmc.out", "w") as fh:
        subprocess.run(["openmc", "-s", str(a.threads)], cwd=work, env=env,
                       stdout=fh, stderr=subprocess.STDOUT, check=True)
    wall = time.time() - t0
    with openmc.StatePoint(work / f"statepoint.{a.batches}.h5") as sp:
        k = sp.keff
        kin = sp.get_kinetics_parameters()
        P = sp.get_tally(name="prod").mean.reshape(10, 10, 10, 2)
        T = sp.get_tally(name="tot").mean.ravel()
    L = []

    def log(x=""):
        print(x, flush=True)
        L.append(x)
    ver = subprocess.run(["openmc", "-v"], capture_output=True,
                         text=True).stdout.splitlines()[1].strip()
    log("# Check 3, static step (continuous energy)")
    log("")
    log(f"Deck {deck.name}, msrnoise 365de00; {a.particles} x "
        f"({a.batches} - {a.inactive}) histories, seed {a.seed}, IFP over "
        f"{a.ifp} generations; {Path(a.cross_sections).parent.name}; host "
        f"{os.uname().nodename}, {a.threads} threads, {wall:.0f} s; "
        f"OpenMC {ver}")
    for n in ("geometry", "materials", "settings"):
        h = hashlib.sha256((deck / f"{n}.xml").read_bytes()).hexdigest()
        log(f"- {n}.xml sha256 {h[:16]}")
    log("")
    log("| quantity | this branch | published | difference | z |")
    log("|---|---|---|---|---|")
    ours = {"k": k, "beta": kin.beta_effective, "Lambda": kin.generation_time}
    for q, (v, sv) in PUB.items():
        m, e = ours[q].nominal_value, ours[q].std_dev
        d = (f"{(m - v) * 1e5:+.0f} pcm" if q == "k"
             else f"{100 * (m / v - 1):+.2f} %")
        z = (m - v) / np.hypot(e, sv or 0.0)
        log(f"| {q} | {m:.5e} ± {e:.1e} | {v:.5e} | {d} | {z:+.2f} |")
    log("")
    log("z uses the published standard errors for beta and Lambda; none is "
        "quoted with k, so its z counts only this run's.")
    # tally order is x fastest: axes (z, y, x)
    F = P[..., 0].sum()
    log(f"Production inside mesh R1: {F / T[0]:.6f} of the total; lower half "
        f"z in [-40, -10) {P[:5, ..., 0].sum() / F:.4f}, upper half "
        f"[-10, 20) {P[5:, ..., 0].sum() / F:.4f}; physical delayed "
        f"fraction {T[1] / T[0]:.4e}")
    (HERE / f"check3_static{a.tag}.md").write_text("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
