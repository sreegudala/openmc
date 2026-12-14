"""Second-moment radius of every N5 library material (brief R8).
Run from noise_dev/:  python prep9b/second_moment.py

adjoint_noise_lib.second_moment_radius, unchanged: scattering only, omega =
0, implicit capture, infinite medium. At 1 or above, the variance of a
history's score is infinite without leakage or splitting.

Libraries: the constant-multiplicity forward (what the corrected 9b forward
runs used), its transpose, and the matrix-form transpose. The plain forward
library is evaluated with the sampling OpenMC really does."""
import sys
import tempfile
from pathlib import Path

import h5py
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run_n5 as n5  # noqa: E402

anl = n5.anl


def peak_group(op):
    """Group that carries the dominant mode, and its own f^2 p(g, g)."""
    f = (1 - op["absorption"] / op["total"])[:, None] * op["multiplicity"]
    Q = op["p_out"] * f**2
    w, v = np.linalg.eig(Q)
    g = int(np.argmax(np.abs(v[:, np.argmax(np.abs(w))])))
    return g, float(Q[g, g]), float(op["multiplicity"][g].max())


def main():
    L = []

    def log(m=""):
        print(m, flush=True)
        L.append(m)
    with tempfile.TemporaryDirectory() as t:
        t = Path(t)
        vec, mat = (n5.lib_dir() / n5.LIBS[k] for k in ("vector", "matrix"))
        anl.constant_multiplicity_library(vec, t / "cm.h5")
        anl.make_adjoint_noise_library(vec, t / "adj_v.h5")
        anl.make_adjoint_noise_library(mat, t / "adj_m.h5")
        cols = (("plain fwd", vec, "openmc"), ("cm fwd", t / "cm.h5",
                "openmc"), ("adj vector", t / "adj_v.h5", "openmc"),
                ("adj matrix", t / "adj_m.h5", "openmc"))
        with h5py.File(vec, "r") as f:
            names = [n for n in f if isinstance(f[n], h5py.Group)]
            edges = np.array(f.attrs["group structure"])[::-1]
            fis = {n: bool(f[n].attrs.get("fissionable", False))
                   for n in names}
        R = {}
        for n in names:
            R[n] = [anl.second_moment_radius(anl.effective_operator(
                p, n, sampling=s)) for _, p, s in cols]
            R[n].append(peak_group(anl.effective_operator(
                t / "adj_v.h5", n)))
    A = np.array([r[:4] for r in R.values()])
    log(f"{len(names)} materials; at or above 1: " + ", ".join(
        f"{c[0]} {int((A[:, i] >= 1).sum())}" for i, c in enumerate(cols)))
    log("maximum: " + ", ".join(
        f"{c[0]} {A[:, i].max():.3f}" for i, c in enumerate(cols)))
    log(f"\n{'material':24s} {'fiss':4s} " + " ".join(
        f"{c[0]:>10s}" for c in cols)
        + "  dominant group (adj vector): index, E range, own term, max M")
    for n in sorted(names, key=lambda x: -R[x][2]):
        g, q, m = R[n][4]
        log(f"{n:24s} {'yes' if fis[n] else 'no':4s} " + " ".join(
            f"{x:10.3f}" for x in R[n][:4])
            + f"  {g:2d}  {edges[g + 1]:.3g}-{edges[g]:.3g} eV  {q:.3f}  "
            f"{m:.3f}")
    (HERE / "n5_log_second_moment.md").write_text(
        "# Second-moment radius of the N5 library (brief R8)\n\n```\n"
        + "\n".join(L) + "\n```\n")


if __name__ == "__main__":
    main()
