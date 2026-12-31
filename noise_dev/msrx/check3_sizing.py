"""Check 3: sizes of the noise runs (eta, cancellation, histories).

Not a comparison: no response is compared with msrnoise or a one-point value.

  growth   for each probe w:eta:cancel (rad/s; cancel is nx,ny,nz over R1 or
           `no`), run `src` with one large batch for a fixed time and read
           the sum of |w| and the number of sites per fission generation from
           the output -> check3_growth<tag>.npz and a table on stdout

  overlap  the growth probes on the shipped deck and on the deck without the
           reflector/shroud overlap, each with its own static k. At 1 rad/s
           the number of copies (about w eta) must not change the decay
           -> check3_overlap<tag>.md
  size     blind variance runs. Each probe case:w:eta:cancel is run as
           replicas; the report gives the relative error, the time, the node
           time for the target error, and the ratio to the first probe of the
           same case and frequency (bias of cancellation or eta). No response
           is printed or stored -> check3_size<tag>.md, .npz
  kstat    independent static MG runs (seeds) for the k used in the noise
           runs -> check3_kstat<tag>.md. An error dk of noise.keff moves the
           response by about dk / |D|: 5 pcm is 0.8 % at 1 rad/s, 0.6 % at
           100, 0.1 % at 1000

The sum of |w| should decay by a = a0 - w Lambda / (2 eta) per generation
without cancellation, a0 = sum beta_j (1 - |lam_j / (lam_j + i w)|), plus a
shift common to all probes from the error of the k in use.
"""
import argparse
import os
import re
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import check3_deck as d  # noqa: E402
import check3_library as c3  # noqa: E402

LAM, BETA = 5.134e-5, 7.16e-3
LINE = re.compile(r"Noise fission generation (\d+)\s+sites: (\d+)\s+"
                  r"sum\|w\|: (\S+)")


def a0(w):
    lam, b = np.array(d.c3_lambda()), np.array(d.c3_beta())
    return BETA * (b * (1 - abs(lam / (lam + 1j * w)))).sum()


def run(cwd, seconds, threads):
    """Run OpenMC in cwd for a time; rows (generation, sites, sum|w|, t)."""
    p = subprocess.Popen(["nice", "stdbuf", "-oL", "openmc", "-s",
                          str(threads)], cwd=cwd, text=True,
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    rows, t0, tail = [], None, []
    for line in p.stdout:
        tail = tail[-20:] + [line]
        m = LINE.search(line)
        if m:
            t0 = t0 or time.time()
            rows.append((int(m[1]), int(m[2]), float(m[3]),
                         time.time() - t0))
            if rows[-1][3] > seconds:
                p.terminate()
                break
    p.wait()
    if not rows:
        raise SystemExit("".join(tail))
    return np.array(rows)


def fit(r, skip):
    """Decay of ln sum|w| per generation after `skip` generations, with the
    error of a random walk: each step carries independent noise."""
    y = np.log(r[skip:, 2])
    s = np.diff(y)
    return -s.mean(), s.std(ddof=1) / len(s)**0.5, len(s)


def particles(w, eta, cancel, a):
    """Source particles per replica for about a.seconds of node time, from
    static MG runs at a.rate histories/s. Copies make a history longer, and
    each source particle gives about 1.9 sites per generation at the start."""
    decay = max(a0(w) - w * LAM / 2 / eta, 1e-3)
    if cancel:
        decay = max(decay, (w * LAM)**2 / 3 / (1 + (w * LAM)**2))
    sites = a.seconds * a.rate / (1 + 2e-6 * w * eta) / a.reps
    return max(200, int(sites * decay / 1.9 / a.n_batches)), decay


def cmd_size(a):
    k = a.k or c3.read(d.mg_statepoint(a))["k"].n
    L, res, first = [], {}, {}

    def log(x=""):
        print(x, flush=True)
        L.append(x)
        (HERE / f"check3_size{a.tag}{a.label}.md").write_text(
            "\n".join(L) + "\n")
    log("# Check 3: sizing of the noise runs (blind)")
    log("")
    log(f"k {k:.5f}; {a.reps} replicas of {a.n_batches} batches, "
        f"{d.run_replicas.__globals__['JOBS']} at a time on "
        f"{d.run_replicas.__globals__['THREADS']} threads; host "
        f"{os.uname().nodename}, openmc-dev {c3.git(c3.SRC)}. Error: "
        "standard error of the mean of K over |K|, both parts together. "
        "No response is shown.")
    log("")
    log(f"| case | rad/s | eta | cancel | particles | error | minutes | "
        f"node h for {100 * a.target:g} % | ratio to first - 1 (Re, Im) |")
    log("|---|---|---|---|---|---|---|---|---|")
    for probe in a.probes.split():
        case, w, eta, cancel = probe.split(":")
        w, a.eta = float(w), float(eta)
        a.cancel = None if cancel == "no" else cancel
        a.n_particles, _ = particles(w, a.eta, a.cancel, a)
        m = d.noise_model(case, w, k, a)
        t = time.time()
        out = d.run_replicas(lambda: m, a.out / "size" / re.sub(
            "[:,]", "_", probe), n_rep=a.reps, tally_names=("prod",),
            base_seed=a.base_seed + 100 * len(res))
        t = time.time() - t
        K = d.response(case, out["values"]["prod"].reshape(a.reps, 10, -1),
                       k)
        ref = first.setdefault((case, w), K / K.mean())
        scale = first.setdefault((case, w, "mean"), K.mean())
        x = K / scale                       # only relative values are kept
        e = ((x.real.var(ddof=1) + x.imag.var(ddof=1)) / a.reps)**0.5 \
            / abs(x.mean())
        if x is ref or np.allclose(x, ref):
            r = "first"
        else:
            u = [((f(x).var(ddof=1) + f(ref).var(ddof=1)) / a.reps)**0.5
                 for f in (np.real, np.imag)]
            q = x.mean() - 1
            r = (f"{100 * q.real:+.1f} ± {100 * u[0]:.1f}, "
                 f"{100 * q.imag:+.1f} ± {100 * u[1]:.1f} %")
        log(f"| {case} | {w:g} | {a.eta:g} | {cancel} | {a.n_particles} | "
            f"{100 * e:.2f} % | {t / 60:.1f} | "
            f"{t / 3600 * (e / a.target)**2:.2f} | {r} |")
        res[probe] = x
        np.savez(HERE / f"check3_size{a.tag}{a.label}.npz", **res)


def cmd_kstat(a):
    from uncertainties import unumpy
    lib = (a.out / c3.FORWARD).resolve()
    ks = [c3.read(d.mg_statepoint(a))["k"]]           # the library job's run
    for i in range(a.kruns):
        a.seed = a.kseed + i
        c3.execute(c3.mg_model(lib, a), a.out / f"mg_s{a.seed}", a)
        ks.append(c3.read(a.out / f"mg_s{a.seed}"
                          / f"statepoint.{a.inactive + a.active}.h5")["k"])
    v = unumpy.nominal_values(ks)
    n, sd = len(v), v.std(ddof=1)
    L = ["# Check 3: static k of the multigroup library", "",
         f"{n} independent runs of {a.particles} x {a.active} active "
         f"histories; host {os.uname().nodename}, openmc-dev "
         f"{c3.git(c3.SRC)}.", "",
         "k by run: " + ", ".join(f"{x:.6f}" for x in v), "",
         f"Mean {v.mean():.6f} ± {sd / n**0.5:.6f}. Spread between runs "
         f"{1e5 * sd:.1f} pcm (relative error of this spread "
         f"{100 / (2 * (n - 1))**0.5:.0f} %), error OpenMC reports per run "
         f"{1e5 * unumpy.std_devs(ks).mean():.1f} pcm."]
    print("\n".join(L), flush=True)
    (HERE / f"check3_kstat{a.tag}.md").write_text("\n".join(L) + "\n")


def cmd_overlap(a):
    lib = (a.out / c3.FORWARD).resolve()
    L = ["# Check 3: effect of the reflector/shroud overlap", "",
         f"Host {os.uname().nodename}, openmc-dev {c3.git(c3.SRC)}. Decay of "
         "the sum of |w| per fission generation, `src` case. Both decks use "
         "the library made on the shipped deck.", "",
         "| deck | static k | rad/s | eta | generations | sites | decay | "
         "expected | difference |", "|---|---|---|---|---|---|---|---|---|"]
    for fixed in (False, True):
        c3.FIX_OVERLAP = fixed
        name = "corrected" if fixed else "shipped"
        k = c3.read(d.mg_statepoint(a))["k"]
        if fixed:
            b = argparse.Namespace(**vars(a))
            b.particles, b.seed = a.particles // 5, 401
            k = c3.read(c3.execute(c3.mg_model(lib, b),
                                   a.out / "mg_fixed", b))["k"]
        for probe in a.probes.split():
            w, eta = map(float, probe.split(":"))
            a.eta, a.cancel, a.n_batches = eta, None, 1
            m = d.noise_model("src", w, k.n, a)
            m.settings.seed = a.base_seed
            cwd = a.out / "overlap" / f"{name}_{w:g}_{eta:g}"
            cwd.mkdir(parents=True, exist_ok=True)
            m.export_to_model_xml(cwd / "model.xml")
            r = run(cwd, a.seconds, a.threads)
            g, e, n = fit(r, min(a.skip, len(r) // 3))
            e = (e**2 + k.s**2)**0.5
            x = a0(w) - w * LAM / 2 / eta
            L.append(f"| {name} | {k.n:.5f} ± {k.s:.5f} | {w:g} | {eta:g} | "
                     f"{len(r)} | {r[:, 1].sum():.2g} | {g:+.5f} ± {e:.5f} |"
                     f" {x:+.5f} | {g - x:+.5f} ({(g - x) / e:+.1f} sigma) |")
            print(L[-1], flush=True)
            (HERE / f"check3_overlap{a.tag}.md").write_text(
                "\n".join(L) + "\n")


def cmd_growth(a):
    k = a.k or c3.read(d.mg_statepoint(a))["k"].n
    res = {}
    print(f"k {k:.5f}; {a.n_particles} source particles; host "
          f"{os.uname().nodename}, openmc-dev {c3.git(c3.SRC)}")
    print("| rad/s | eta | cancel | gen | sites, first to last | decay per "
          "gen | expected without cancellation | us per site |")
    print("|---|---|---|---|---|---|---|---|", flush=True)
    for probe in a.probes.split():
        w, eta, cancel = probe.split(":")
        w, eta = float(w), float(eta)
        a.eta, a.cancel, a.n_batches = eta, None if cancel == "no" else \
            cancel, 1
        m = d.noise_model("src", w, k, a)
        m.settings.seed = a.base_seed
        cwd = a.out / "growth" / probe.replace(":", "_")
        cwd.mkdir(parents=True, exist_ok=True)
        m.export_to_model_xml(cwd / "model.xml")
        r = run(cwd, a.seconds, a.threads)
        res[probe] = r
        g, e, n = fit(r, min(a.skip, len(r) // 3))
        us = r[-1, 3] / r[:-1, 1].sum() * 1e6
        print(f"| {w:g} | {eta:g} | {cancel} | {len(r)} | {r[0, 1]:.0f} to "
              f"{r[-1, 1]:.0f} | {g:+.5f} ± {e:.5f} | "
              f"{a0(w) - w * LAM / 2 / eta:+.5f} | {us:.1f} |", flush=True)
        np.savez(HERE / f"check3_growth{a.tag}{a.label}.npz", **res)


def main():
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("steps", nargs="+",
                   choices=["growth", "overlap", "size", "kstat"])
    p.add_argument("--tag", default="")
    p.add_argument("--label", default="")
    p.add_argument("--probes", default="100:1:no")
    p.add_argument("--seconds", type=float, default=100)
    p.add_argument("--skip", type=int, default=15)
    p.add_argument("--n-particles", type=int, default=100000)
    p.add_argument("--threads", type=int, default=12)
    p.add_argument("--k", type=float, default=None)
    p.add_argument("--base-seed", type=int, default=73001)
    p.add_argument("--particles", type=int, default=1000000,
                   help="of the static statepoint")
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--inactive", type=int, default=50)
    p.add_argument("--active", type=int, default=400)
    p.add_argument("--nskip", type=int, default=20)
    p.add_argument("--static-inactive", type=int, default=100)
    p.add_argument("--reps", type=int, default=16)
    p.add_argument("--n-batches", type=int, default=2)
    p.add_argument("--rate", type=float, default=2e5,
                   help="static MG histories/s of the machine")
    p.add_argument("--target", type=float, default=0.005)
    p.add_argument("--kruns", type=int, default=8)
    p.add_argument("--kseed", type=int, default=301)
    p.add_argument("--mpi-args", default=None, help="kstat only")
    a = p.parse_args()
    a.out = HERE / f"work_check3/lib{a.tag}"
    d._family.lib = a.out / c3.FORWARD
    for s in a.steps:
        globals()[f"cmd_{s}"](a)


if __name__ == "__main__":
    main()
