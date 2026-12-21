"""R11 control for the 300 Hz runs (r11_plan.md, amendment 2026-12-20):
az90 at 100 Hz with eta = 10 against the eta = 3 row. Passes if the angle
between the rows (prior metric) is within twice the combined replica floor
and the core-wide response |G q0| agrees within 2 sigma.

    python stage9/r11_eta_control.py
"""
import numpy as np

from r11_analyze import HERE, boot, n5, prior, rows, static_row

rng = np.random.default_rng(3)
Gp, _ = prior()
G0, _, chi, V, _ = static_row("az90")
q0 = np.load(n5.triga_dir() / "results" / "step3" / "G.npz")["q_ce"]
X, amp = {}, {}
for eta, name in ((3, "r11_az90_100Hz"), (10, "r11_az90_100Hz_eta10")):
    X[eta], d = rows(HERE / f"{name}.npz", chi, V)
    if float(d["eta"]) != eta:
        raise SystemExit(f"{name}: eta is {float(d['eta'])}")
    g = X[eta] @ q0
    m = g.mean()
    # component of each replica along the mean: |m| and its error
    along = (g * np.conj(m)).real / abs(m)
    amp[eta] = abs(m), along.std(ddof=1) / np.sqrt(len(g))
    print(f"eta {eta:2d}: |G q0| {amp[eta][0]:.5f} +- {amp[eta][1]:.5f}, "
          f"phase {np.degrees(np.angle(m)):.2f} deg, "
          f"{d['times'].mean() / 3600:.2f} h per replica")
th, sd, _ = boot(X[10], None, Gp, rng, ref_reps=X[3])
fl = np.hypot(*(boot(X[e], G0, Gp, rng)[2] for e in (3, 10)))
r = amp[10][0] / amp[3][0]
sr = r * np.hypot(amp[10][1] / amp[10][0], amp[3][1] / amp[3][0])
print(f"angle {th:.2f} +- {sd:.2f} deg, limit {2 * fl:.2f}: "
      f"{'pass' if th <= 2 * fl else 'FAIL'}")
print(f"|G q0| ratio {r:.4f} +- {sr:.4f} ({(r - 1) / sr:+.1f} sigma): "
      f"{'pass' if abs(r - 1) <= 2 * sr else 'FAIL'}")
