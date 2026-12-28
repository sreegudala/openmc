#!/bin/bash
# msrnoise Check 3: the split deck and case inputs on the production library
# (msrx/check3_deck.py: check, source, norm), then blind sizing runs
# (msrx/check3_sizing.py size): relative errors, times and ratios between
# settings, no response. Expected 2 to 3 h on one node.
#
# Submit from noise_dev/:   sbatch tacc/check3_sizing.slurm
#
# Output: msrx/check3_deck.md, check3_norm.md, check3_size.md.
#SBATCH -J c3size
#SBATCH -p NuclearEnergy
#SBATCH -A ASC23046
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 06:00:00
#SBATCH -o slurm_%x_%j.out
#SBATCH -e slurm_%x_%j.err

set -eo pipefail
source ~/openmc-dev.bashrc
set -u
cd "$SLURM_SUBMIT_DIR"

unset OPENMC_CHAIN_FILE
# Several processes share the node: threads not pinned (tacc/noise_job.slurm)
unset OMP_PROC_BIND OMP_PLACES
export NOISE_JOBS=16 NOISE_THREADS=8 PYTHONDONTWRITEBYTECODE=1

echo "host:     $(hostname)"
echo "commit:   $(git log -1 --format='%h %s')"
echo "start:    $(date)"
python -u -W ignore msrx/check3_deck.py check source \
    --particles 200000 --threads 128
python -u -W ignore msrx/check3_deck.py norm --reps 16
echo "sizing:   $(date)"
C=10,10,10
F=20,20,20
status=0
python -u -W ignore msrx/check3_sizing.py size --seconds 200 --probes "
    src:100:3:no src:100:10:no nu:100:3:no nu_lower:100:3:no
    src:1000:30:no src:1000:10:no src:1000:30:$C nu:1000:30:no
    src:3162:30:no src:3162:100:no src:3162:30:$C src:3162:30:$F
    src:10000:100:no src:10000:100:$C src:10000:100:$F nu:10000:100:$C
    src:1:1:no src:10:1:no" "$@" || status=$?
echo "end:      $(date)   exit: $status"
exit $status
