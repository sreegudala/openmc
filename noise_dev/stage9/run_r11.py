"""R11 (brief noise_brief_12_18_26.md; first written for the pilot of
noise_next_brief.md, now redirected to the facility's installed channels).
Adjoint noise rows G_d(omega) on ce_mg_triga's 570 fuel segments.

ce_mg_triga's layout model (model_layout: the zoned model plus virtual
detectors that share their host cell's material, so transport is unchanged),
the N5 CASMO-70 transposed library, and Stage 9b's adjoint game: eta = 3,
CADIS windows from the random-ray forward map (stage9b_ww.npz) with a
per-detector constant, no cancellation, noise.keff 1.001392. The source is
uniform in the detector cylinder (r 1.27 cm, height 10 cm), groups by the
1/v response R_g of the host material; S = V sum_g R_g.

The row is ce_mg_triga's G definition (step3a_adjoint.py) at frequency f:
    G_dj(omega) = S_d / V_j * sum_g chi_g T_dgj
with T the adjoint flux per source particle in segment j and group g. The
analysis takes chi and V_j from ce_mg_triga's static rows.

Modes:
  windows  window constants C_d for every detector -> r11_ww.json (merged)
  adjoint  20 replicas for one detector and frequency
           -> r11_{det}_{f}Hz[_nofis]{tag}.npz: T (R, 570, G, Re + i Im),
           times, sum|w| per generation
           --nofission: the same game on a fission-free copy of the
           transposed library (the static, fission-free row on this
           library and game, as a control for ce_mg_triga's G)

    python stage9/run_r11.py windows
    python stage9/run_r11.py adjoint --detector det0 --freq 30
"""
import argparse
import json
import shutil
import sys
from pathlib import Path

import h5py
import numpy as np
import openmc

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run_stage9b as s9  # noqa: E402  (sets the paths to common/, prep9b/)
import run_n5 as n5  # noqa: E402
from harness import run_replicas  # noqa: E402

# det0..bp240_61: the first pilot; az130, az270 (and az90): the installed
# channels (brief amendment 2026-12-18); bp180_61 and E-11: candidates for
# the extra channel (E-11 chosen, r11_channel_choice.md)
DETS = ("det0", "det3", "az90", "bp240_61", "az130", "az270", "bp180_61",
        "E-11")
INCORE = ("E-11",)                 # ce_mg_triga step10d in-core counter
R_DET, H_DET = 1.27, 10.0          # cm, ce_mg_triga's point detectors
KEFF = 1.001392                    # noise.keff of the corrected 9b gate
ETA = 3.0
FISSION_KEYS = ("prompt-nu-fission", "delayed-nu-fission", "beta-tallied",
                "decay-rate", "chi-reference", "nu-fission-reference")


def layout():
    d = n5.triga_dir() / "model_layout"
    return d / "model.xml", json.loads((d / "zones.json").read_text())


def segments():
    """Fuel segment cell ids, in ce_mg_triga's static-row order."""
    _, z = layout()
    return [s["cell_id"] for s in z["fuel_segments"]]


def incore_detector(name):
    """ce_mg_triga's in-core counter (step10d_incore.py): its model (the
    layout model plus the void canister, same materials), the counter
    cylinder, and its stored response (He-3 (n,p) with self-shielding,
    per group, highest energy first, as the library)."""
    d = n5.triga_dir() / "results" / "incore"
    a = json.loads((d / "adjoint" / name / "adjoint.json").read_text())
    ph = a["placeholder"]
    xy = json.loads((d / "sites.json").read_text())["sites"][name]["xy_cm"]
    r, h = ph["detector_radius_cm"], ph["active_length_cm"]
    return {"name": name, "xyz": np.array([*xy, ph["z_centre_cm"]]),
            "material": "void (counter)", "r": r, "h": h,
            "volume": np.pi * r**2 * h,
            "response": np.array(a["response"]),
            "model": d / "adjoint" / name / "model.xml"}


def detector(name):
    if name in INCORE:
        return incore_detector(name)
    _, z = layout()
    d = next(x for x in z["detectors"] if x["name"] == name)
    model = openmc.Model.from_model_xml(layout()[0])
    fill = model.geometry.get_all_cells()[d["cell_id"]].fill
    return {"name": name, "xyz": np.array(d["xyz_cm"]),
            "material": f"{fill.name}_{fill.id}",
            "r": R_DET, "h": H_DET, "volume": np.pi * R_DET**2 * H_DET,
            "model": layout()[0]}


def response(det):
    if "response" in det:
        return det["response"]
    with h5py.File(s9.vector_library(), "r") as f:
        g = f[det["material"]]
        invv = g[next(k for k in g if k != "kTs")]["inverse-velocity"][()]
    return s9.V0 * invv                         # library order


def nofission_library(src, work):
    dst = (work / f"{Path(src).stem}_nofis.h5").resolve()
    if dst.exists() and dst.stat().st_mtime >= Path(src).stat().st_mtime:
        return dst
    shutil.copy(src, dst)
    with h5py.File(dst, "r+") as f:
        for name in f:
            if not isinstance(f[name], h5py.Group) or "kTs" not in f[name]:
                continue
            g = f[name]
            if not g.attrs.get("fissionable", False):
                continue
            for t in (g[k] for k in g if k != "kTs"):
                for k in FISSION_KEYS:
                    if k in t:
                        del t[k]
            g.attrs["fissionable"] = False
    s9.log(f"fission removed: {src.name} -> {dst.name}")
    return dst


def cylinder_points(det, n, seed=1):
    rng = np.random.default_rng(seed)
    r = det["r"] * np.sqrt(rng.uniform(size=n))
    t = rng.uniform(0, 2 * np.pi, n)
    h = det["h"]
    return det["xyz"] + np.stack([r * np.cos(t), r * np.sin(t),
                                  rng.uniform(-h / 2, h / 2, n)], 1)


def source(det, edges, R):
    space = openmc.stats.CylindricalIndependent(
        r=openmc.stats.PowerLaw(0.0, det["r"], 1),
        phi=openmc.stats.Uniform(0.0, 2 * np.pi),
        z=openmc.stats.Uniform(-det["h"] / 2, det["h"] / 2),
        origin=tuple(det["xyz"]))
    mid = np.sqrt(np.maximum(edges[:-1], 1e-5) * edges[1:])[::-1]
    return openmc.IndependentSource(
        space=space, energy=openmc.stats.Discrete(mid, R / R.sum()),
        angle=openmc.stats.Isotropic())


def model_for(det, f, particles, batches, nofission, eta=ETA,
              max_gen=None):
    work = HERE / "work_stage9b_lib"
    work.mkdir(exist_ok=True)
    lib = n5.adjoint_library("vector", work)
    if nofission:
        lib = nofission_library(lib, work)
    model = openmc.Model.from_model_xml(det["model"])
    model.tallies = openmc.Tallies([])
    model.convert_to_multigroup(method="material_wise", groups="CASMO-70",
                                mgxs_path=str(lib),
                                overwrite_mgxs_library=False)
    model.materials.cross_sections = str(lib)
    if det["name"] in INCORE:
        # the stored model is ce_mg_triga's MG adjoint run: drop its seed,
        # statepoint list and window checkpoints
        old = model.settings
        model.settings = openmc.Settings()
        model.settings.temperature = old.temperature
        model.settings.energy_mode = "multi-group"
    s = model.settings
    s.run_mode = "fixed source"
    s.particles, s.batches, s.inactive = particles, batches, 0
    s.noise = {"frequency": f, "eta": eta, "keff": KEFF,
               "growth_limit": 1.0e6}
    if max_gen:
        s.noise["max_generations"] = max_gen
    edges = s9.library_data()[0]
    s.source = [source(det, edges, response(det))]
    d = np.load(HERE / "stage9b_ww.npz")
    mesh = s9.window_mesh(model)
    if tuple(mesh.dimension) != tuple(d["dimension"]):
        raise SystemExit("window mesh differs from stage9b_ww.npz")
    C = json.loads((HERE / "r11_ww.json").read_text())[det["name"]]
    lower = C * d["inv_phi"].astype(float)
    s.weight_windows = [openmc.WeightWindows(
        mesh, lower_ww_bounds=lower, upper_ww_bounds=lower * s9.WW_RATIO,
        energy_bounds=s9.ww_energy(), particle_type="neutron")]
    s.weight_windows_on = True
    s.max_history_splits = 10000
    t = openmc.Tally(name="rows")
    t.filters = [openmc.CellFilter(segments()),
                 openmc.EnergyFilter(edges), openmc.ComplexPartFilter()]
    t.scores = ["flux"]
    model.tallies = openmc.Tallies([t])
    return model


def run_windows(args):
    """C_d as in run_stage9b.run_windows: the R-weighted forward map at the
    detector over 3, so a source particle starts at its window centre."""
    _, _, phi = s9.importance_map(argparse.Namespace(importance="rr"))
    phi = np.where(phi > 0, phi, np.nan)
    phi = np.where(np.isnan(phi), np.nanmin(phi, axis=0)[None, :], phi)
    model = openmc.Model.from_model_xml(layout()[0])
    mesh = s9.window_mesh(model)
    edges = s9.library_data()[0]
    e8 = s9.ww_energy()
    mid = np.sqrt(np.maximum(edges[:-1], 1e-5) * edges[1:])
    G8 = np.clip(np.searchsorted(e8, mid) - 1, 0, e8.size - 2)
    ll = np.array(mesh.lower_left)
    dim = np.array(mesh.dimension)
    width = (np.array(mesh.upper_right) - ll) / dim
    path = HERE / "r11_ww.json"
    out = json.loads(path.read_text()) if path.exists() else {}
    for name in DETS:
        det = detector(name)
        R8 = np.bincount(G8, weights=response(det)[::-1],
                         minlength=e8.size - 1)
        ijk = np.floor((cylinder_points(det, 20000) - ll) / width) \
            .astype(int)
        flat = ijk[:, 0] + dim[0] * (ijk[:, 1] + dim[1] * ijk[:, 2])
        out[name] = float((R8[None, :] * phi[flat]).sum(1).mean()
                          / R8.sum() / 3.0)
        s9.log(f"windows {name}: host {det['material']}, C {out[name]:.3e}")
    path.write_text(json.dumps(out, indent=1) + "\n")


def run_adjoint(args):
    det = detector(args.detector)
    f = args.freq
    tag = (f"{det['name']}_{f:g}Hz" + ("_nofis" if args.nofission else "")
           + args.tag)
    work = HERE / f"work_r11_{tag}"
    work.mkdir(exist_ok=True)
    out = run_replicas(
        lambda: model_for(det, f, args.particles, args.batches,
                          args.nofission, args.eta, args.max_gen),
        work / "reps", n_rep=args.reps, tally_names=("rows",),
        base_seed=args.base_seed, extra=s9.read_noise)
    G = s9.library_data()[0].size - 1
    ex = out["extras"]
    path = HERE / f"r11_{tag}.npz"
    np.savez(path, T=out["values"]["rows"].reshape(args.reps, -1, G),
             cells=np.array(segments()), times=out["times"], frequency=f,
             S=det["volume"] * response(det).sum(), eta=args.eta, keff=KEFF,
             gen_sum_abs_wgt=s9.pad_stack([e["gen_sum_abs_wgt"]
                                           for e in ex]),
             gen_n_batches=s9.pad_stack([e["gen_n_batches"] for e in ex]))
    s9.log(f"r11 {tag}: T {out['times'].sum():.0f}s -> {path.name}")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("mode", choices=["windows", "adjoint"])
    p.add_argument("--detector", choices=DETS, default="det0")
    p.add_argument("--freq", type=float, default=1.0)
    p.add_argument("--nofission", action="store_true")
    p.add_argument("--reps", type=int, default=20)
    p.add_argument("--particles", type=int, default=10000)
    p.add_argument("--batches", type=int, default=100)
    p.add_argument("--base-seed", type=int, default=11001)
    p.add_argument("--tag", default="")
    p.add_argument("--eta", type=float, default=ETA)
    p.add_argument("--max-gen", type=int, default=None,
                   help="noise.max_generations (probes only)")
    a = p.parse_args()
    {"windows": run_windows, "adjoint": run_adjoint}[a.mode](a)


if __name__ == "__main__":
    main()
