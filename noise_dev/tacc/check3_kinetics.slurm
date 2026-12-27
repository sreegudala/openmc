#!/bin/bash
# msrnoise Check 3: Lambda_eff and beta_eff of the multigroup library, from
# three MG eigenvalue runs (msrx/check3_kinetics.py), about 40 min each on
# one node. Needs the finished library job (tacc/check3_library.slurm): its
# library and statepoints in msrx/work_check3/lib/. A resubmission skips
# every run that has its final statepoint.
#
# Submit from noise_dev/:   sbatch tacc/check3_kinetics.slurm
#
# Output: msrx/check3_kinetics.md.
#SBATCH -J c3kin
#SBATCH -p NuclearEnergy
#SBATCH -A ASC23046
#SBATCH -N 1
#SBATCH -n 2
#SBATCH -t 05:00:00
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
python -u -W ignore msrx/check3_kinetics.py test run fit \
    --threads 64 --mpi-args ibrun "$@" || status=$?
echo "end:      $(date)   exit: $status"
exit $status
