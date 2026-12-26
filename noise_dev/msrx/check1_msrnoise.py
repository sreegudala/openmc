"""msrnoise side of Check 1 (briefs/msrnoise_crosscheck_brief.md): the
infinite medium through msrnoise.uzero, run with msrnoise's own venv.

    ~/msrnoise/.venv/bin/python -I check1_msrnoise.py in.json out.json

Reads the case in msrnoise's conventions (scatter[to, from], nu_sigma_f
total, beta per family, chi per family, v in cm/s, omega in rad/s). Imports
only numpy and msrnoise. Made critical from its own block: with nu_sigma_f
scaled by s the u = 0 block at omega = 0 is A0 + s A1, and s is the smallest
positive real root of det(A0 + s A1) = 0 (k = 1/s). phi0 is that null
vector. Then for each omega the uniform source
q_g = -dsigma_a,g phi0_g is solved on a reflecting slab of a few cells
(diffusion is exact for a flat solution) and dphi_g / phi0_g returned.
"""
import json
import subprocess
import sys

import numpy as np
import scipy.linalg as la

import msrnoise
from msrnoise.mesh import Mesh1D
from msrnoise.uzero import coupled_block, solve_coupled

NCELL, WIDTH = 4, 1.0


def mesh():
    w = np.full(NCELL, WIDTH)
    return Mesh1D(np.cumsum(w) - w / 2, w, NCELL * WIDTH)


def medium(c, scale):
    return dict(D=c["D"], v=c["v"], sigma_a=c["sigma_a"],
                nu_sigma_f=list(np.array(c["nu_sigma_f"]) * scale), u=0.0,
                scatter=c["scatter"], chi_prompt=c["chi_prompt"])


def critical(c, fam):
    m = mesh()
    A0 = coupled_block(m, medium(c, 0.0), fam, 0.0).toarray()
    A1 = coupled_block(m, medium(c, 1.0), fam, 0.0).toarray() - A0
    s, X = la.eig(A0, -A1)
    ok = np.isfinite(s) & (np.abs(s.imag) < 1e-9 * np.abs(s)) & (s.real > 0)
    i = np.flatnonzero(ok)[np.argmin(s.real[ok])]
    x = X[:, i].real
    G = len(c["D"])
    phi0 = np.array([x[g * NCELL:(g + 1) * NCELL].mean() for g in range(G)])
    spread = max(np.ptp(x[g * NCELL:(g + 1) * NCELL]) / abs(phi0[g])
                 for g in range(G))
    return float(s[i].real), phi0 / phi0[0], float(spread)


def main():
    c = json.loads(open(sys.argv[1]).read())
    fam = c["precursors"]
    s, phi0, spread = critical(c, fam)
    out = dict(s=s, k=1 / s, phi0=list(phi0), phi0_spread=spread, resp={},
               msrnoise_version=getattr(msrnoise, "__version__", "?"))
    try:
        out["msrnoise_commit"] = subprocess.run(
            ["git", "-C", c["msrnoise_dir"], "rev-parse", "--short", "HEAD"],
            capture_output=True, text=True, check=True).stdout.strip()
    except Exception as e:  # noqa: BLE001
        out["msrnoise_commit"] = f"unknown ({e})"
    q = -np.array(c["dsigma_a"]) * phi0
    for f in c["freqs"]:
        w = 2 * np.pi * f
        phi, _ = solve_coupled(mesh(), medium(c, s), fam, w, source_n=q)
        r = [complex(np.mean(p)) / phi0[g] for g, p in enumerate(phi)]
        sp = max(float(np.ptp(np.abs(p)) / np.abs(np.mean(p))) for p in phi)
        out["resp"][repr(f)] = dict(re=[x.real for x in r],
                                    im=[x.imag for x in r], spread=sp)
    open(sys.argv[2], "w").write(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
