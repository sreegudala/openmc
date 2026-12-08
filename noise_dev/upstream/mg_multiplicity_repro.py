"""OpenMC MG: row-varying scattering multiplicity is counted twice.
Two groups, infinite medium. Fast scatter: to fast M = 1, to thermal M = 2.
scatter_matrix holds nu-scatter (as openmc.mgxs exports it)."""
import numpy as np
import openmc

S = np.array([[0.20, 0.10],       # true scatter Sigma_s(g -> g'), [g][g']
              [0.00, 0.90]])
M = np.array([[1.0, 2.0],
              [1.0, 1.0]])
NS = S * M                         # nu-scatter
sa = np.array([0.05, 0.10])
st = sa + S.sum(1)                 # total = absorption + true scatter
nf = np.array([0.0, 0.12]); chi = np.array([1.0, 0.0])

# analytic k_inf: (diag(st) - NS^T) phi = chi nf.phi / k
A = np.diag(st) - NS.T
phi = np.linalg.solve(A, chi)
k_true = nf @ phi
# what OpenMC samples: outgoing group from the NS row, weight * M
NS_eff = S.sum(1, keepdims=True) * NS / NS.sum(1, keepdims=True) * M
phi2 = np.linalg.solve(np.diag(st) - NS_eff.T, chi)
k_dc = nf @ phi2

groups = openmc.mgxs.EnergyGroups([0.0, 0.625, 20.0e6])
xs = openmc.XSdata('m', groups); xs.order = 0
xs.set_total(st); xs.set_absorption(sa)
xs.set_scatter_matrix(NS[:, :, None]); xs.set_multiplicity_matrix(M)
xs.set_nu_fission(nf); xs.set_chi(chi)
lib = openmc.MGXSLibrary(groups); lib.add_xsdata(xs); lib.export_to_hdf5('m.h5')
mat = openmc.Material(); mat.add_macroscopic('m')
mats = openmc.Materials([mat]); mats.cross_sections = 'm.h5'
box = openmc.model.RectangularParallelepiped(-5, 5, -5, 5, -5, 5,
                                             boundary_type='reflective')
geom = openmc.Geometry([openmc.Cell(fill=mat, region=-box)])
s = openmc.Settings(); s.energy_mode = 'multi-group'
s.particles, s.batches, s.inactive = 20000, 120, 20
s.source = openmc.IndependentSource(space=openmc.stats.Point(),
                                    energy=openmc.stats.Discrete([1e6], [1]))
sp = openmc.Model(geom, mats, s).run(threads=8, output=False)
with openmc.StatePoint(sp) as f:
    k = f.keff
print(f"analytic k_inf {k_true:.5f}; with the double count {k_dc:.5f}; "
      f"OpenMC {k.nominal_value:.5f} +- {k.std_dev:.5f}")
