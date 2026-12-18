"""Cost of a TRIGA pool adjoint and of the forward run (brief R6).
Run from noise_dev/:  python stage9/cost_model.py

Node-hours for a 1 % standard error on the amplitude of the detector
response: T (sigma / 1 %)^2, where T is the mean replica time of a job that
fills one LS6 node with 20 replicas, and sigma the relative error of the
20-replica mean. Adjoint: the P0 + P1 contraction with the mean static
forward of mesh A, so sigma is the adjoint's alone. Forward: delta d from
its own replicas. A job's wall time is set by its slowest replica, so the
last column gives the factor by which the node is held longer. A run whose
mean disagrees with the windowed result is marked unusable instead."""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run_stage9b as s9  # noqa: E402

F7 = (0.1, 0.3, 1, 3, 10, 30, 100)
# eta: the driver's default is 1 up to 30 Hz and 3 above
ADJ = [("windows, cancellation A, eta 1 (3 at 100 Hz)", "s5001", "", F7),
       ("windows, no cancellation, eta 1 (3 at 100 Hz)",
        "cnone_s7001_g2", "_g2", F7),
       ("windows, no cancellation, eta 1 (fresh)", "cnone_s9001_h30e1",
        "_g2", (30,)),
       ("windows, no cancellation, eta 3", "cnone_s9001_h30e3", "_g2",
        (30,)),
       ("windows, no cancellation, eta 3 (r6)", "cnone_s9501_r6e3", "_g2",
        (1, 10)),
       ("no windows, no cancellation, eta 1 (r6)", "none_cnone_s9501_r6",
        "_g2", (1,)),
       ("no windows, no cancellation, eta 3 (r6)", "none_cnone_s9501_r6e3",
        "_g2", (30,)),
       ("no windows, cancellation A, eta 1, 3 at 100 Hz (r6)",
        "none_s9501_r6", "_g2", (1, 100))]


# Reference for the mean: windows, no cancellation, eta 1 (the corrected
# gate's adjoints). Listed before the runs it checks. A run whose mean is
# more than 5 sigma from it gets no node-hours: its sigma does not describe
# the error (the no-window adjoints, whose chains rarely reach the core).
REF_SFX = "cnone_s7001_g2"
REF = {}


def cost(x, times):
    """Relative sigma of the mean amplitude (with its own error) and the
    node-hours to 1 %."""
    s = (x / x.mean()).real.std(ddof=1) / len(x)**0.5
    T = times.mean() / 3600
    es = s / np.sqrt(2 * (len(x) - 1))
    nh = T * (s / 0.01)**2
    return s, nh, 2 * nh * es / s, times.max() / times.mean()


def main():
    L = []

    def log(m=""):
        print(m, flush=True)
        L.append(m)
    _, invv, sa, _ = s9.library_data()
    dets = {d["name"]: d for d in s9.detectors()}
    names = list(dets)
    dSt = s9.EPS * sa
    Fm = {}
    for tag in ("", "_g2"):
        for f in F7:
            with np.load(HERE / f"stage9b_fwd_A{tag}_{f:g}Hz.npz") as d:
                Fm[tag, f] = d["pt"].mean(0, keepdims=True)[:, :, ::-1, :]
    log("node-hours for 1 % (1 sigma) on |delta d|; +- is the sampling "
        "error of a 20-replica sigma")
    for label, sfx, tag, freqs in ADJ:
        log(f"\nadjoint, {label}")
        for det in ("arc0", "arc3", "arc5"):
            S = dets[det]["volume"] * s9.response(dets[det], invv).sum()
            for f in freqs:
                ww = "" if sfx.startswith("none") else "cadis_"
                p = HERE / f"stage9b_adj_{det}_{ww}{sfx}_{f:g}Hz.npz"
                if not p.exists():
                    if "r6" not in label:
                        log(f"  {det} {f:g} Hz: not run")
                    continue
                with np.load(p) as d:
                    A, t = d["pt"][:, :, ::-1, :], d["times"]
                c = s9.contraction(np.broadcast_to(Fm[tag, f], A.shape), A,
                                   S, dSt).sum(1)
                ref = REF.get((det, f))
                if ref is not None and sfx != REF_SFX:
                    q = c / ref.mean()
                    e = np.hypot(q.real.std(ddof=1), (ref / ref.mean()).real
                                 .std(ddof=1)) / len(q)**0.5
                    if abs(q.real.mean() - 1) > 5 * e:
                        log(f"  {det} {f:5g} Hz: unusable, mean "
                            f"{q.real.mean():.2e} of the windowed result "
                            f"({(q.real.mean() - 1) / e:+.0f} sigma); T "
                            f"{t.mean() / 3600:5.2f} h")
                        continue
                s, nh, e, r = cost(c, t)
                if sfx == REF_SFX:
                    REF[det, f] = c
                log(f"  {det} {f:5g} Hz: sigma {100 * s:5.2f} %, T "
                    f"{t.mean() / 3600:5.2f} h, {nh:7.1f} +- {e:5.1f} "
                    f"node-h, slowest/mean {r:.2f}")
    log("\nforward, cancellation A, eta 1, 3 at 100 Hz (one run "
        "gives all 12 detectors)")
    for f in F7:
        with np.load(HERE / f"stage9b_fwd_A_g2_{f:g}Hz.npz") as d:
            t = d["times"]
            out = []
            for n in ("arc0", "arc3", "arc5", "det0", "det3", "det5"):
                w = s9.response(dets[n], invv)[::-1]
                x = (d["det"][:, names.index(n), :, 1] * w).sum(-1)
                s, nh, e, _ = cost(x, t)
                out.append(f"{n} {nh:6.2f}+-{e:.2f}")
        log(f"  {f:5g} Hz: T {t.mean() / 3600:.2f} h; " + ", ".join(out))
    (HERE / "stage9b_log_cost.md").write_text(
        "# Cost model (brief R6)\n\n```\n" + "\n".join(L) + "\n```\n")


if __name__ == "__main__":
    main()
