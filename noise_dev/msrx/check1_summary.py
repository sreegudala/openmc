"""Check 1: joint statistics of the branch replicas (check1_mc_<f>.npz).

Per frequency: Hotelling T2 of (Re, Im) of both groups against the closed
form (F-distributed, 4 and R - 4 degrees of freedom); the group ratio
(dphi2/phi02) / (dphi1/phi01), in which the common amplitude cancels; and
dF/F0 = sum nuSf_g dphi_g / sum nuSf_g phi0_g. Fisher's method combines the
frequencies (independent seeds).

    python msrx/check1_summary.py
"""
import numpy as np
from scipy import stats

import check1_inf as c

k, phi = c.closed_k()
L = ["# Check 1: joint statistics of the branch replicas", "",
     "| f (Hz) | dF/F0, branch | closed form | z (Re, Im) | group ratio - 1, "
     "branch | closed form | z (Re, Im) | Hotelling p |",
     "|---|---|---|---|---|---|---|---|"]


def z(x, ref):
    n = np.sqrt(len(x))
    return ((x.real.mean() - ref.real) / (x.real.std(ddof=1) / n),
            (x.imag.mean() - ref.imag) / (x.imag.std(ddof=1) / n))


ps, dev = [], []
for f in c.FREQS[1:]:
    d = np.load(c.HERE / f"check1_mc_{f:g}.npz")
    r, p0 = d["ratio"], d["phi0"]
    ref = c.closed_resp(2 * np.pi * f, k, phi)
    R = len(r)
    X = np.hstack([r.real, r.imag]) - np.concatenate([ref.real, ref.imag])
    m = X.mean(0)
    T2 = R * m @ np.linalg.solve(np.cov(X.T), m)
    p = stats.f.sf(T2 * (R - 4) / (4 * (R - 1)), 4, R - 4)
    ps.append(p)
    F = (r * p0 * c.NUSF).sum(1) / (p0 * c.NUSF).sum(1)
    Fr = (ref * phi * c.NUSF).sum() / (phi * c.NUSF).sum()
    q, qr = r[:, 1] / r[:, 0] - 1, ref[1] / ref[0] - 1
    zf, zq = z(F, Fr), z(q, qr)
    dev.append(abs(F.mean() - Fr) / abs(Fr))
    L.append(f"| {f:g} | {F.mean():.4e} | {Fr:.4e} | {zf[0]:+.2f}, "
             f"{zf[1]:+.2f} | {q.mean():.4e} | {qr:.4e} | {zq[0]:+.2f}, "
             f"{zq[1]:+.2f} | {p:.2f} |")
chi = -2 * np.log(ps).sum()
L += ["", f"Fisher over the six frequencies: p = "
      f"{stats.chi2.sf(chi, 2 * len(ps)):.2f}. Largest |dF/F0| difference "
      f"{100 * max(dev):.2f} %."]
print("\n".join(L))
(c.HERE / "check1_summary.md").write_text("\n".join(L) + "\n")
