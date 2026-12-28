#!/bin/bash
# msrnoise Check 3: the added absorption alpha/v in continuous energy, from
# two CE eigenvalue runs with trace B10 (msrx/check3_kinetics.py, steps ce
# and cefit), about 40 min each on one node. Compared with the MG runs of
# tacc/check3_kinetics.slurm, whose statepoints must be in
# msrx/work_check3/lib/. A resubmission skips every finished run.
#
# Submit from noise_dev/:   sbatch tacc/check3_alpha_ce.slurm
#
# Output: msrx/check3_alpha_ce.md.
#SBATCH -J c3ace
#SBATCH -p NuclearEnergy
#SBATCH -A ASC23046
#SBATCH -N 1
#SBATCH -n 2
#SBATCH -t 03:00:00
#SBATCH -o slurm_%x_%j.out
#SBATCH -e slurm_%x_%j.err

set -eo pipefail
source ~/openmc-dev.bashrc
set -u
cd "$SLURM_SUBMIT_DIR"

# No depletion chain is needed.
unset OPENMC_CHAIN_FILE
# 2 MPI ranks x 64 threads on 128 cores, as the library job
export OMP_NUM_THREADS=64 OMP_PROC_BIND=spread OMP_PLACES=cores
export PYTHONDONTWRITEBYTECODE=1

echo "host:     $(hostname)"
echo "commit:   $(git log -1 --format='%h %s')"
echo "data:     $OPENMC_CROSS_SECTIONS"
echo "start:    $(date)"
status=0
python -u -W ignore msrx/check3_kinetics.py ce cefit \
    --seed 201 --threads 64 --mpi-args ibrun "$@" || status=$?
echo "end:      $(date)   exit: $status"
exit $status
