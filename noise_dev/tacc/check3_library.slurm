#!/bin/bash
# msrnoise Check 3: multigroup kinetics library for msrnoise's TRIGA deck
# and its static comparison with CE (msrx/check3_library.py). One node, four
# steps in turn. A resubmission skips every OpenMC run that has its final
# statepoint, and the build if the library exists.
#
# Submit from noise_dev/:   sbatch tacc/check3_library.slurm
#
# Reads ce_mg_triga (step1d, step1e, repair_mgxs) and the msrnoise checkout,
# both next to the usual places; set TRIGA_DIR or MSRNOISE_DIR otherwise.
# Output: msrx/check3_library.md. Libraries and statepoints (a few GB) stay
# in msrx/work_check3/lib/, which git and the copy-back rsync leave out.
#SBATCH -J c3lib
#SBATCH -p NuclearEnergy
#SBATCH -A ASC23046
#SBATCH -N 1
#SBATCH -n 2
#SBATCH -t 12:00:00
#SBATCH -o slurm_%x_%j.out
#SBATCH -e slurm_%x_%j.err

set -eo pipefail
source ~/openmc-dev.bashrc
set -u
cd "$SLURM_SUBMIT_DIR"

# No depletion chain is needed.
unset OPENMC_CHAIN_FILE
# 2 MPI ranks x 64 threads on 128 cores, as ce_mg_triga's kinlib job
export OMP_NUM_THREADS=64 OMP_PROC_BIND=spread OMP_PLACES=cores
export PYTHONDONTWRITEBYTECODE=1

echo "host:     $(hostname)"
echo "commit:   $(git log -1 --format='%h %s')"
echo "data:     $OPENMC_CROSS_SECTIONS"
echo "start:    $(date)"
status=0
python -u -W ignore msrx/check3_library.py run prompt build static \
    --threads 64 --mpi-args ibrun "$@" || status=$?
echo "end:      $(date)   exit: $status"
exit $status
