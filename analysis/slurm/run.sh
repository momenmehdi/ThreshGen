#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --requeue
#SBATCH --open-mode=append
# Runs one R script in the project's own environment. Usage: run.sh script.R [arguments]
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-.}"
source cluster.sh
THREADS=${ZI_THREADS:-1}
export OMP_NUM_THREADS=$THREADS OPENBLAS_NUM_THREADS=$THREADS
unset R_LIBS R_LIBS_USER R_PROFILE_USER 2>/dev/null || true
export R_LIBS_USER=/nonexistent          # ignore packages of other R versions in the home folder
echo "host $(hostname), job ${SLURM_JOB_ID:-none}, task ${SLURM_ARRAY_TASK_ID:-none}, profile ${ZI_PROFILE:-main}"
# the environment is used directly: "micromamba run" takes a lock that would make
# hundreds of array tasks wait for each other
export PATH="$ENV_ROOT/envs/threshgen/bin:$PATH" JAVA_HOME="$ENV_ROOT/envs/threshgen/lib/jvm"
exec Rscript --no-init-file "$@"
