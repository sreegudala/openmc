# Brief: cross-verification of `mg-complex-weight-noise-solver` and `msrnoise`

**For:** the Claude Code agent on the noise branch. **Written:** 2026-12-26.
**Other code:** https://github.com/ondrejch/msrnoise, release 0.4.1 (commit `365de00`), MPL-2.0, by O. Chvala.
**Basis:** msrnoise was read and partly run. The noise branch was not read; what is said about it comes from the project briefs, so confirm it against the code.

## What overlaps

| | noise branch | msrnoise |
|---|---|---|
| Method | complex-weight MG Monte Carlo | finite-volume diffusion; also a transient fission matrix (TFM) built from OpenMC CE tallies |
| Fuel | stationary | mainly flowing; also exact stationary paths (`uzero.py`, `fv2d.py`) |

Only the zero-flow cases can be compared. The branch cannot check msrnoise's precursor drift, loop, temperature feedback or void models.

## Conventions to fix first

- Harmonic sign: msrnoise uses exp(+iωt). Confirm the branch does too.
- Groups: index 0 is the fastest.
- Scatter: msrnoise stores `scatter[to, from]`; OpenMC MGXS stores from, then to.
- Removal: `sigma_a` plus out-scatter; self-scatter is left out.
- `nu_sigma_f` is total; prompt is (1−β) of it, with `chi_prompt`.
- Frequencies: msrnoise takes rad/s.
- Compare relative responses (δφ/φ₀, δF/F₀) and record how each code was made critical. Near DC the response goes as 1/ω, so a small mismatch in k shows.

## Check 1: infinite medium (do first)

- Two groups, six families, stationary, with a uniform δΣa in the thermal group.
- Compare the branch, `uzero.solve_coupled` (reflecting faces), `reference/ref_inf.py` and a closed form.
- Diffusion is exact here, so any gap is a bug or a convention.
- At f = 0.001, 0.1, 10, 1000 and 10⁴ Hz, `uzero` already matched an independently written closed form to 4e-13 relative or better (2026-12-26, one two-group data set).
- Gate: the branch's usual replica criteria.

## Check 2: heterogeneous slab with a local absorber

- Three solvers: branch (MC), `reference/ref_sn1d.py` (transport), msrnoise (diffusion).
- Branch against S_N tests the branch. msrnoise against S_N measures diffusion error, which should fall as the features get wider in mean free paths. If it does not, one of the two is wrong.
- Use isotropic scattering, D = 1/(3Σt), low absorption, reflecting faces.
- The per-cell stationary assembly I found is `fv2d._stagnant_block`, which is private. Ask O. Chvala for the intended public entry point, including the critical static solve.

## Check 3: TRIGA, against the TFM (the most informative)

The TFM is a transport-based, continuous-energy route to the same frequency response, with no complex weights.

- **Deck:** msrnoise ships `reactors/TRIGA-OpenMC_v0/` (CoreForge export). It is not the branch's v1 or the v2 rebuild. Generate an MG library from this deck and run the branch on it.
- **Compare first:** k, β_eff, Λ_eff. A gap here sets the plateau gain and the break, so explain it before comparing curves.
- **Cases** (`configs/tfm/triga_h_R1.yaml`):
  - `src`: external prompt-born source shaped as the static fission source;
  - `nu`, `nu_lower`, `nu_upper`: uniform and axial-half νΣf perturbations (prompt and delayed), halves z ∈ [−40, −10) and [−10, 20) cm;
  - detector `production`, to compare with δF. `births` is a different observable.
- **Check** that the branch can apply a fission perturbation; `src` needs only an external source.
- **Take the mesh extents and source normalization** from the config and exports, not from this brief.
- **Missing from the release:** the OpenMC runs and TFM exports behind the kernels. Ask O. Chvala for the `run_tfm` outputs with their uncertainties. Rerunning needs his OpenMC fork (`github.com/ondrejch/openmc`, branches `tfm-tallies`, `tfm-tallies-p7b`) and a set of replica runs.
- **Scope:** the detectors are births, production and absorption in the fuel mesh. This does not check ex-core or pool detectors.
- **Gates:** set before looking, from both sides' Monte Carlo errors plus an MG-to-CE allowance measured on static quantities.

## Independence

- Both routes use OpenMC and its nuclear data, so agreement does not test either.
- MG (branch) against CE (TFM) is a real difference and has to be budgeted.
- Anchor checks 1 and 2 on closed forms and S_N, not only on each other.

## Running on WSL or TACC (Lonestar6)

Either machine may be used. Pick by size, and log the machine, node type, msrnoise commit, OpenMC commit and thread count with every result.

| Work | WSL | Lonestar6 |
|---|---|---|
| Check 1 | msrnoise, `ref_inf.py`, closed form; small branch runs | branch replica sets that are slow locally |
| Check 2 | msrnoise, `ref_sn1d.py`, smoke MC | production MC replicas |
| Check 3 | post-processing, small `run_tfm` cases | MG library, branch runs, any TFM rerun, TRIGA `run_tfm` (12 threads) |

On Lonestar6, run nothing heavy on a login node: use `idev` or `sbatch`. Install from a login node. Take the branch's run commands from its own README and job scripts.

### Installed (2026-12-26, reported by the user)

msrnoise is installed on both machines:

- WSL: `/home/sg44769/msrnoise`
- Lonestar6: `/home1/07667/sg44769/scratch_secure/sree/OpenMC/msrnoise`

No smoke-test result has been reported for either. Before the first run, check the venv location and `git rev-parse --short HEAD` (expected `365de00`), then run the smoke test below. The install commands are kept for reinstalling. The TFM OpenMC fork has not been reported as installed.

### Paths

| | WSL | Lonestar6 |
|---|---|---|
| msrnoise | `~/msrnoise` | `$OPENMC_ROOT/msrnoise` |
| msrnoise venv | `~/msrnoise/.venv` | `$OPENMC_ROOT/venvs/msrnoise` |
| TFM OpenMC source | `~/git/openmc-tfm` | `$OPENMC_ROOT/openmc-tfm` |
| TFM OpenMC install | `~/opt/openmc-tfm` | `$OPENMC_ROOT/venvs/msrnoise` |

On Lonestar6 the noise branch runs from the user's `~/openmc-dev.bashrc`, which sets `OPENMC_ROOT` and the modules. Source it for branch runs, and `~/msrnoise.bashrc` (below) for msrnoise, each in a fresh shell.

Keep this OpenMC apart from the development and noise-branch builds.

### msrnoise (both)

Needs Python 3.12 or later. The commands below are for WSL; Lonestar6 is in the next section.

```bash
git clone https://github.com/ondrejch/msrnoise ~/msrnoise
cd ~/msrnoise && git checkout 365de00
python3.12 -m venv .venv
.venv/bin/python -m pip install -e '.[test,io]' -c constraints.txt
```

On Ubuntu, `venv` may need `sudo apt install python3.12-venv`. If no Python 3.12 is available, install one by any route the user approves (`uv` is one).

### Lonestar6: `~/msrnoise.bashrc`

Follows `openmc-dev.bashrc`, with its own venv.

```bash
export OPENMC_ROOT=/home1/07667/sg44769/scratch_secure/sree/OpenMC
export MSRNOISE_SRC=$OPENMC_ROOT/msrnoise
export MSRNOISE_VENV=$OPENMC_ROOT/venvs/msrnoise

module reset > /dev/null 2>&1
module load gcc/11.2.0 impi/19.0.9 cmake/4.1.1 hdf5/1.14.6 python/3.12.11
deactivate 2> /dev/null || true
unset PYTHONPATH
[ -f "$MSRNOISE_VENV/bin/activate" ] && source "$MSRNOISE_VENV/bin/activate"
export LD_LIBRARY_PATH=$MSRNOISE_VENV/lib:$MSRNOISE_VENV/lib64:$LD_LIBRARY_PATH
export OPENMC_CROSS_SECTIONS=/corral-secure/utexas/ASC23046/OpenMC_XS_Libraries/endfb-vii.1-hdf5/cross_sections.xml

export OMP_NUM_THREADS=6 OPENBLAS_NUM_THREADS=6 MKL_NUM_THREADS=6
export NUMEXPR_NUM_THREADS=6 VECLIB_MAXIMUM_THREADS=6 BLIS_NUM_THREADS=6
export OPENBLAS_CORETYPE=Haswell OPENBLAS_L2_SIZE=512
export NPY_DISABLE_CPU_FEATURES="X86_V4 AVX512_ICL AVX512_SPR"
```

One-time install:

```bash
source ~/msrnoise.bashrc
git clone https://github.com/ondrejch/msrnoise "$MSRNOISE_SRC"
cd "$MSRNOISE_SRC" && git checkout 365de00
python3 -m venv "$MSRNOISE_VENV"
source "$MSRNOISE_VENV/bin/activate"
python -m pip install -e '.[test,io]' -c constraints.txt
```

In the commands below, `.venv/bin/python` means `python` on Lonestar6.

### Environment (WSL; source before every run)

```bash
export OMP_NUM_THREADS=6 OPENBLAS_NUM_THREADS=6 MKL_NUM_THREADS=6
export NUMEXPR_NUM_THREADS=6 VECLIB_MAXIMUM_THREADS=6 BLIS_NUM_THREADS=6
# The test tolerances were set on AVX2 code. The L2 line also avoids an
# OpenBLAS crash on AMD AVX-512 processors.
export OPENBLAS_CORETYPE=Haswell OPENBLAS_L2_SIZE=512
export NPY_DISABLE_CPU_FEATURES="X86_V4 AVX512_ICL AVX512_SPR"
```

The TRIGA cases use 12 threads; set the first two lines accordingly.

### Smoke test (from the msrnoise directory; on Lonestar6 inside `idev -p development -N 1 -n 1 -t 01:00:00`)

```bash
.venv/bin/python -m msrnoise.workflows.run_case configs/cases/t1_flowing_slab_1g.yaml --output-dir out/smoke_case
.venv/bin/python -m msrnoise.workflows.run_tfm configs/tfm/v5_fv_manufactured_1g.yaml --output-dir out/smoke_v5
.venv/bin/python -m pytest tests/test_operators.py tests/test_fv2d_regions.py -q
```

Both workflows should exit 0; output directories must be new. On 2026-12-26, in a cloud Linux workspace (not WSL or Lonestar6), both exited 0 and the two test modules gave 108 passed.

### TFM OpenMC fork (only to regenerate TFM kernels; not yet built or tested by us)

First ask O. Chvala which commit produced the kernels. `tfm-tallies-p7b` was at `e38e81c7` on 2026-12-26.

WSL:

```bash
sudo apt install -y g++ cmake libhdf5-dev libpng-dev
git clone -b tfm-tallies-p7b https://github.com/ondrejch/openmc ~/git/openmc-tfm
cd ~/git/openmc-tfm
cmake -S . -B build -DOPENMC_FORCE_FETCHCONTENT=ON -DCMAKE_INSTALL_PREFIX=$HOME/opt/openmc-tfm
cmake --build build -j 8 --target install
~/msrnoise/.venv/bin/python -m pip install ~/git/openmc-tfm
```

Lonestar6 (same toolchain as the development build, without MPI):

```bash
source ~/msrnoise.bashrc
git clone -b tfm-tallies-p7b https://github.com/ondrejch/openmc $OPENMC_ROOT/openmc-tfm
cd $OPENMC_ROOT/openmc-tfm
CXX=g++ cmake -S . -B build -DCMAKE_BUILD_TYPE=RelWithDebInfo \
  -DHDF5_ROOT="$TACC_HDF5_DIR" -DCMAKE_INSTALL_PREFIX="$MSRNOISE_VENV"
cmake --build build -j 8 && cmake --install build
python -m pip install .
```

Call the binary by its full path (`~/opt/openmc-tfm/bin/openmc` on WSL, `$MSRNOISE_VENV/bin/openmc` on Lonestar6) and set `OPENMC_CROSS_SECTIONS` to an ENDF/B-VII.1 `cross_sections.xml`.

### Lonestar6 job template

```bash
#!/bin/bash
#SBATCH -J msrx
#SBATCH -p normal          # vm-small (16 cores) suits msrnoise-only jobs
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 02:00:00
#SBATCH -o %x.%j.out
# add #SBATCH -A <project> if the login has more than one allocation
source ~/msrnoise.bashrc
cd $MSRNOISE_SRC
python -m msrnoise.workflows.run_tfm <config> --output-dir $SCRATCH/msrx/$SLURM_JOB_ID
```

`$SCRATCH` is purged of files not accessed for ten days: copy results to `$WORK` when the job ends. Copy between machines with `rsync`, keeping the run log with the results.

## Order

1. Check 1: before the January 8 draft only if R1–R4 are done.
2. Check 2: with the methods-paper items.
3. Check 3: after O. Chvala supplies kernels, and after agreeing how results may be used in the March 2027 methods paper.

## Rules

As in `noise_next_brief.md`: no gate record rewritten, nothing posted outside the repository. Pin the msrnoise commit in every log. Findings about msrnoise go in a draft for the user to send.
