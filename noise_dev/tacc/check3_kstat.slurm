#!/bin/bash
# msrnoise Check 3: the static k of the multigroup library to about 2 pcm,
# from 8 more independent MG runs of 4e8 active histories, about 40 min each
# on one node (msrx/check3_sizing.py kstat). The noise runs are made critical
# with this k: an error of 5 pcm moves the response by 0.8 % at 1 rad/s and
# 0.6 % at 100. A resubmission skips every finished run.
#
# Submit from noise_dev/:   sbatch tacc/check3_kstat.slurm
#
# Output: msrx/check3_kstat.md.
#SBATCH -J c3kst
#SBATCH -p NuclearEnergy
#SBATCH -A ASC23046
#SBATCH -N 1
#SBATCH -n 2
#SBATCH -t 08:00:00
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
python -u -W ignore msrx/check3_sizing.py kstat \
    --threads 64 --mpi-args ibrun "$@" || status=$?
echo "end:      $(date)   exit: $status"
exit $status
