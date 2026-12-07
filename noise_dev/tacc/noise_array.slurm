#!/bin/bash
# Run a list of noise_dev driver commands as a Slurm job array, one task per
# line of a task file, with at most N nodes busy at once (%N throttle).
#
# Submit from noise_dev/ with the task file after the script:
#   sbatch --array=1-35%2 -J s9b_g2 tacc/noise_array.slurm stage9/g2_tasks.txt
#
# Each line of the task file is a driver and its arguments, as given to
# noise_job.slurm (lines starting with # and blank lines are not allowed:
# the array index is the line number).
#
# Replicas run as independent OpenMC processes, NOISE_JOBS (default 20) at a
# time with NOISE_THREADS (default cores/NOISE_JOBS) OpenMP threads each, no
# MPI. Override with e.g.  sbatch --export=ALL,NOISE_THREADS=4 ...
#SBATCH -p NuclearEnergy
#SBATCH -A ASC23046
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 96:00:00
#SBATCH -o slurm_%x_%A_%a.out
#SBATCH -e slurm_%x_%A_%a.err

set -eo pipefail
source ~/openmc-dev.bashrc
set -u

cd "$SLURM_SUBMIT_DIR"

# Several OpenMC processes share the node: do not pin their threads (each
# process would bind to the same cores starting at core 0).
unset OMP_PROC_BIND OMP_PLACES

# MG runs do not need a depletion chain; parsing it from /corral-secure in
# every replica is slow and has failed transiently.
unset OPENMC_CHAIN_FILE

# CPUs on the node. Plain `nproc` honours OMP_NUM_THREADS, which
# TACC sets to 1. Default: all 20 replicas at once, cores shared evenly.
NCPU=$(nproc --all)
export NOISE_JOBS=${NOISE_JOBS:-20}
export NOISE_THREADS=${NOISE_THREADS:-$(( NCPU / NOISE_JOBS > 0 ? NCPU / NOISE_JOBS : 1 ))}

echo "host:     $(hostname)"
echo "cpus:     $NCPU   jobs: $NOISE_JOBS   threads/job: $NOISE_THREADS"
TASKS="$1"
LINE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$TASKS")
if [ -z "$LINE" ]; then
    echo "no line ${SLURM_ARRAY_TASK_ID} in $TASKS" >&2
    exit 1
fi
echo "commit:   $(git -C "$SLURM_SUBMIT_DIR" log -1 --format='%h %s')"
echo "task:     ${SLURM_ARRAY_TASK_ID} of $TASKS"
echo "command:  python -u $LINE"
echo "start:    $(date)"

status=0
# word splitting of LINE is intended (driver and its arguments)
python -u $LINE || status=$?
echo "end:      $(date)   exit: $status"
exit $status
