"""Pooled phase and amplitude of forward / contraction at arc0, 30 Hz
(stage9b_gate.md, "30 Hz phase measurement"). Run from noise_dev/:

    python stage9/phase30.py

Forward replicas and adjoint replicas are each pooled with equal weight. The
ratio is q = <dd> / B(<F0>, <A>), B the bilinear P0 + P1 contraction, so
noise in F0 and A does not bias it at second order. Errors come from the
linearised replica influences; a forward replica enters through dd and F0
together, which keeps their covariance."""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run_stage9b as s9  # noqa: E402

DET = "arc0"
FWD_NEW = ["_p30a", "_p30b", "_p30c", "_p30d"]
ADJ_NEW = ["s9101_p30", "s9201_p30"]
SETS = {
    "primary: all fresh, eta 3": (["_h30"] + FWD_NEW,
                                  ["s9001_h30e3"] + ADJ_NEW),
    "new runs only": (FWD_NEW, ADJ_NEW),
    "h30 only, eta 3": (["_h30"], ["s9001_h30e3"]),
    "h30 only, eta 1": (["_h30"], ["s9001_h30e1"]),
    "gate rerun, eta 1": (["_g2"], ["s7001_g2"]),
}


def fwd_path(tag):
    return HERE / f"stage9b_fwd_A{tag}_30Hz.npz"


def adj_path(tag):
    return HERE / f"stage9b_adj_{DET}_cadis_cnone_{tag}_30Hz.npz"


def load(fwd, adj):
    """Replica-wise dd, F0 (library group order) and adjoint moments."""
    _, invv, _, _ = s9.library_data()
    dets = s9.detectors()
    i = [d["name"] for d in dets].index(DET)
    Rg = s9.response(dets[i], invv)[::-1]
    dd, F, A = [], [], []
    for t in fwd:
        with np.load(fwd_path(t)) as f:
            dd.append((f["det"][:, i, :, 1] * Rg).sum(-1))
            F.append(f["pt"][:, :, ::-1, :])
    for t in adj:
        with np.load(adj_path(t)) as f:
            A.append(f["pt"][:, :, ::-1, :])
    return np.concatenate(dd), np.concatenate(F), np.concatenate(A)


def ratio(dd, F, A, S, dSt):
    """ln q and its standard error, Re (amplitude) and Im (phase, rad)."""
    def B(f, a):
        f, a = np.broadcast_arrays(f, a)
        return s9.contraction(f, a, S, dSt).sum(1)
    Fm, Am = F.mean(0, keepdims=True), A.mean(0, keepdims=True)
    c = B(Fm, Am)[0]
    inf_f = dd / dd.mean() - B(F, Am) / c
    inf_a = B(Fm, A) / c
    lnq = np.log(dd.mean() / c)
    se = [np.sqrt(p(inf_f).var(ddof=1) / len(inf_f)
                  + p(inf_a).var(ddof=1) / len(inf_a))
          for p in (np.real, np.imag)]
    return lnq, se


def main():
    _, invv, sa, _ = s9.library_data()
    det = {d["name"]: d for d in s9.detectors()}[DET]
    S = det["volume"] * s9.response(det, invv).sum()
    for name, (fwd, adj) in SETS.items():
        missing = [p.name for p in ([fwd_path(t) for t in fwd]
                                    + [adj_path(t) for t in adj])
                   if not p.exists()]
        if missing:
            print(f"{name}: missing {', '.join(missing)}")
            continue
        dd, F, A = load(fwd, adj)
        lnq, se = ratio(dd, F, A, S, s9.EPS * sa)
        ph, eph = np.degrees(lnq.imag), np.degrees(se[1])
        print(f"{name} ({len(dd)} forward, {len(A)} adjoint replicas): "
              f"amplitude {100 * lnq.real:+.2f} +- {100 * se[0]:.2f} %, "
              f"phase {ph:+.2f} +- {eph:.2f} deg ({ph / eph:+.1f} sigma)")


if __name__ == "__main__":
    main()
