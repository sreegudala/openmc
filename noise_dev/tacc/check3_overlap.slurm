#!/bin/bash
# msrnoise Check 3: does the reflector/shroud overlap of the shipped TRIGA
# deck make the noise solver depend on eta (msrx/check3_sizing.py overlap)?
# Ten probes of 100 s and one static run, about 40 min on one node. Needs
# msrx/work_check3/lib/ with src_prompt.h5 (tacc/check3_sizing.slurm).
#
# Submit from noise_dev/:   sbatch tacc/check3_overlap.slurm
#
# Output: msrx/check3_overlap.md.
#SBATCH -J c3ovl
#SBATCH -p NuclearEnergy
#SBATCH -A ASC23046
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 02:00:00
#SBATCH -o slurm_%x_%j.out
#SBATCH -e slurm_%x_%j.err

set -eo pipefail
source ~/openmc-dev.bashrc
set -u
cd "$SLURM_SUBMIT_DIR"

unset OPENMC_CHAIN_FILE
unset OMP_PROC_BIND OMP_PLACES
export PYTHONDONTWRITEBYTECODE=1

echo "host:     $(hostname)"
echo "commit:   $(git log -1 --format='%h %s')"
echo "start:    $(date)"
status=0
python -u -W ignore msrx/check3_sizing.py overlap --threads 128 \
    --seconds 100 --n-particles 50000 --skip 30 \
    --probes "1:1 1:30000 100:3 100:10 1000:30" "$@" || status=$?
echo "end:      $(date)   exit: $status"
exit $status
