"""70-group layered slab from the real N5 library (TRIGA fuel and water,
histogram angular scatter, delayed data, row-varying multiplicity).
Core |x| < 24: fuel 3.6 cm / water 0.8 cm layers around a 1 cm central
water gap (the prescribed source); water reflector to |x| = 60 (vacuum);
thermal-ish detector at x = 30-35. y, z reflective (+-5).
Windows: 5 cm cells x CASMO-8, lower = imp(0)/(3 imp(x)), imp =
exp(-|x - 32.5|/L), capped at 100. Cancellation: the same 5 cm cells
(nested), 70 groups.
Reproducer of the 9b windows x cancellation bias (round 9).
argv: k [lib] | noise label canc win reps particles batches keff [L] [lib]"""
import sys
import h5py
import numpy as np
import openmc
import openmc.mgxs

from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "prep9b"))
import run_n5 as n5  # noqa: E402
LIB = str((n5.lib_dir() / n5.LIBS["vector"]).resolve())
FUEL, WATER = 'fuel_10146_2337', 'Water_2295'
with h5py.File(LIB) as f:
    E70 = np.array(f.attrs['group structure'])
E8 = np.array(openmc.mgxs.GROUP_STRUCTURES['CASMO-8'])
mid = np.sqrt(np.maximum(E70[:-1], 1e-3) * E70[1:])


def model(N, B, inactive=0, lib=LIB):
    fu = openmc.Material(name='fuel'); fu.add_macroscopic(FUEL)
    wa = openmc.Material(name='water'); wa.add_macroscopic(WATER)
    mats = openmc.Materials([fu, wa]); mats.cross_sections = lib
    # layer boundaries, x >= 0, mirrored
    xb = [0.5]
    while xb[-1] + 4.4 <= 24.0 + 1e-9:
        xb += [xb[-1] + 3.6, xb[-1] + 4.4]
    xs = sorted(set([-v for v in xb] + xb + [-60.0, 60.0, 30.0, 35.0]))
    planes = [openmc.XPlane(v) for v in xs]
    planes[0].boundary_type = planes[-1].boundary_type = 'vacuum'
    yz = (+openmc.YPlane(-5, boundary_type='reflective')
          & -openmc.YPlane(5, boundary_type='reflective')
          & +openmc.ZPlane(-5, boundary_type='reflective')
          & -openmc.ZPlane(5, boundary_type='reflective'))
    fuel_iv = set()
    for k in range(0, len(xb) - 1, 2):
        fuel_iv.add((xb[k], xb[k + 1])); fuel_iv.add((-xb[k + 1], -xb[k]))
    cells, det = [], None
    for a, b, pa, pb in zip(xs[:-1], xs[1:], planes[:-1], planes[1:]):
        c = openmc.Cell(fill=fu if (a, b) in fuel_iv else wa,
                        region=+pa & -pb & yz)
        cells.append(c)
        if (a, b) == (30.0, 35.0):
            det = c
    geom = openmc.Geometry(cells)
    s = openmc.Settings(); s.energy_mode = 'multi-group'
    s.particles, s.batches, s.inactive = N, B, inactive
    m = openmc.Model(geom, mats, s)
    return m, det


if sys.argv[1] == 'k':
    md, _ = model(20000, 120, 20,
                  lib=sys.argv[2] if len(sys.argv) > 2 else LIB)
    md.settings.source = openmc.IndependentSource(
        space=openmc.stats.Box((-24, -5, -5), (24, 5, 5)),
        energy=openmc.stats.Discrete([1.0e6], [1]))
    sp = md.run(threads=8, output=False)
    with openmc.StatePoint(sp) as f:
        print(f"slab70 k {f.keff.nominal_value:.6f} +- {f.keff.std_dev:.6f}")
    sys.exit()

(label, canc, win, reps, N, B, keff) = (
    sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]),
    int(sys.argv[6]), int(sys.argv[7]), float(sys.argv[8]))
L = float(sys.argv[9]) if len(sys.argv) > 9 else 6.0
lib = sys.argv[10] if len(sys.argv) > 10 else LIB
therm = mid < 0.625
vals, fis, gens, times = [], [], [], []
for r in range(reps):
    md, det = model(N, B, lib=lib)
    s = md.settings; s.run_mode = 'fixed source'; s.seed = 1 + 7919 * r
    mesh = openmc.RegularMesh()
    mesh.lower_left = (-60, -5, -5); mesh.upper_right = (60, 5, 5)
    mesh.dimension = (24, 1, 1)
    src = openmc.IndependentSource(
        space=openmc.stats.Box((-0.5, -5, -5), (0.5, 5, 5)),
        energy=openmc.stats.Discrete(mid[therm], np.ones(therm.sum())))
    src.phase = np.pi
    s.source = src
    s.noise = {'frequency': 1.0, 'eta': 1.0, 'keff': keff}
    if canc:
        s.noise['cancellation_mesh'] = mesh
    if win:
        xc = np.linspace(-57.5, 57.5, 24)
        imp = np.exp(-np.abs(xc - 32.5) / L)
        lo = np.minimum(np.exp(-32.5 / L) / (3.0 * imp), 100.0)
        lower = np.repeat(lo[:, None], 8, axis=1)
        s.weight_windows = openmc.WeightWindows(
            mesh, lower_ww_bounds=lower.ravel(),
            upper_ww_bounds=5.0 * lower.ravel(), energy_bounds=E8,
            particle_type='neutron')
        s.weight_windows_on = True
        s.max_history_splits = 10000
    t = openmc.Tally(name='det')
    t.filters = [openmc.CellFilter([det]), openmc.ComplexPartFilter()]
    t.scores = ['flux']
    tf = openmc.Tally(name='fis')
    tf.filters = [openmc.ComplexPartFilter()]; tf.scores = ['fission']
    md.tallies = openmc.Tallies([t, tf])
    sp = md.run(threads=8, output=False)
    with openmc.StatePoint(sp) as f:
        v = f.get_tally(name='det').mean.ravel()
        w = f.get_tally(name='fis').mean.ravel()
        times.append(f.runtime['total'])
    with h5py.File(sp) as f:
        gens.append(f['noise/generations_per_batch'][()].mean())
    vals.append(v[0] + 1j * v[1]); fis.append(w[0] + 1j * w[1])
    print(f"  {label} rep {r}: det {vals[-1]:.4e} fis {fis[-1]:.4e} "
          f"gens {gens[-1]:.0f} t {times[-1]:.0f}s", flush=True)


def ms(v):
    v = np.array(v); m = v.mean()
    se = np.hypot(v.real.std(ddof=1), v.imag.std(ddof=1))
    return m, se / np.sqrt(len(v))


(dm, ds), (fm, fs) = ms(vals), ms(fis)
print(f"{label:10s}: det {dm.real:.4e}{dm.imag:+.4e}i +- {ds:.2e} "
      f"({ds/abs(dm):.3f}); fis {fm.real:.4e}{fm.imag:+.4e}i +- {fs:.2e} "
      f"({fs/abs(fm):.3f}); gens {np.mean(gens):.0f}; "
      f"t/rep {np.mean(times):.0f}s", flush=True)
