"""msrnoise side of Check 2: a stationary heterogeneous slab through the
public fv2d API, run with msrnoise's own venv.

    ~/msrnoise/.venv/bin/python -I check2_msrnoise.py in.json out.json

Slab in fv2d's transverse direction x, one axial cell, every face
reflecting, every column stagnant (profile 0, inlet 'open', cells=...).
system_2d makes it critical at its own eigenvalue (nu_sigma_f scaled by s =
1/k1). Input in msrnoise's conventions. Returns k1 and, on the bins of the
input, phi0_g and dphi_g for the source -dsigma_a,g phi0_g in one region.
"""
import json
import sys

import numpy as np

import msrnoise
from msrnoise import fv2d


def run(c):
    edges = [0.0]
    mat = []
    for i, (width, m, n) in enumerate(c["regions"]):
        edges += list(edges[-1] + width * np.arange(1, n + 1) / n)
        mat += [(m, i)] * n
    edges = np.array(edges)
    M = c["materials"]
    nx = len(mat)

    def cells(key):
        return np.array([M[m][key] for m, _ in mat]).T.reshape(-1, nx, 1)
    S = np.array([M[m]["scatter"] for m, _ in mat])         # (nx, to, from)
    med = {k: cells(k) for k in ("D", "v", "sigma_a", "nu_sigma_f",
                                 "chi_prompt")}
    med["scatter"] = S.transpose(1, 2, 0)[..., None]
    grid = fv2d.grid_xz(edges[-1], 1.0, nz=1, x_edges=edges)
    w = 2 * np.pi * np.array(c["freqs"])
    faces = ("reflecting", "reflecting")
    sys2 = fv2d.system_2d(grid, 0.0, "open", cells=med,
                          precursors=c["precursors"], faces_x=faces,
                          faces_z=faces,
                          verified_band_rad_s=(w.min() / 2, w.max() * 2))
    phi0 = sys2.phi0
    inreg = np.array([i == c["perturbed_region"] for _, i in mat])
    q = -(np.array(c["dsigma_a"])[:, None, None] * phi0 * inreg[None, :, None])
    h = np.diff(edges)
    per = nx // c["n_bins"]

    def bins(a):                       # mean over each bin, uniform bins
        b = np.searchsorted(c["bin_edges"], 0.5 * (edges[1:] + edges[:-1]),
                            side="right") - 1
        return np.array([[(x[b == j] * h[b == j]).sum() / h[b == j].sum()
                          for j in range(c["n_bins"])] for x in a[:, :, 0]])
    out = dict(k=float(np.real(sys2.k1)), phi0=bins(phi0).tolist(), dphi={},
               nx=nx, cells_per_bin=per, version=msrnoise.__version__
               if hasattr(msrnoise, "__version__") else "?")
    for f, om in zip(c["freqs"], w):
        r = fv2d.solve(sys2, om, source_n=q)
        d = bins(r["phi"])
        out["dphi"][repr(f)] = dict(re=d.real.tolist(), im=d.imag.tolist(),
                                    backward=float(r["backward_error"]))
    return out


if __name__ == "__main__":
    cs = json.loads(open(sys.argv[1]).read())
    open(sys.argv[2], "w").write(json.dumps([run(c) for c in cs]))
