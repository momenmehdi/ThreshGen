#!/bin/bash
# Submits one stage. Run it from this folder on the login node:  bash submit.sh STAGE
#   setup      install R 4.4, Beagle and the packages (runs here, about 10 minutes)
#   test       small run of every step on your data, 2 simulated replicates
#   prepare    phase the founders, build G, simulate the 20 populations
#   trial      simulation at heritability 0.30 (120 tasks), for the convergence check (Check B)
#   simulation the whole simulation (720 tasks); finished scenarios are skipped
#   chicken    the chicken data (16 tasks)
#   missing    resubmit simulation tasks that did not finish
#   collect    tables and figures from whatever has finished
# Sensitivity runs:  ZI_LINK=probit bash submit.sh trial
#                    ZI_FOLDS=family bash submit.sh trial
set -euo pipefail
cd "$(dirname "$0")"
source cluster.sh
mkdir -p logs
MM="$ENV_ROOT/bin/micromamba"
export ZI_PROFILE=${ZI_PROFILE:-main} ZI_LINK=${ZI_LINK:-} ZI_FOLDS=${ZI_FOLDS:-} ZI_PRIOR=${ZI_PRIOR:-}

job() {   # job NAME TIME MEMORY CPUS [sbatch options --] script arguments
  local name=$1 time=$2 mem=$3 cpus=$4; shift 4
  # ${opt[@]+...}: bash before 4.4 stops on an empty array under "set -u"
  local opt=(); while [ "$1" != "--" ]; do opt+=("$1"); shift; done; shift
  [ -n "$ACCOUNT" ] && opt+=(--account="$ACCOUNT")
  [ -n "$MAIL" ] && opt+=(--mail-user="$MAIL" --mail-type=END,FAIL)
  sbatch --parsable --partition="$PARTITION" --job-name="$name" --time="$time" --mem="$mem" \
    --cpus-per-task="$cpus" --output="logs/$name-%A_%a.log" \
    --export=ALL,ZI_THREADS="$cpus" ${opt[@]+"${opt[@]}"} slurm/run.sh "$@" | cut -d';' -f1
}
populations() { job "$1" 1:00:00 8G 4 --array="$2" "${@:3}" -- scripts/02_population.R; }
simulate()    { job "$1" "$SIM_TIME" 4G 1 --array="$2%$MAX_RUNNING" "${@:3}" -- scripts/03_simulation.R; }
chicken()     { job "$1" "$CHICKEN_TIME" 4G 1 --array="$2" "${@:3}" -- scripts/04_chicken.R; }
collect()     { local c; c=$(job "$1" 1:00:00 16G 1 "${@:2}" -- scripts/05_collect.R) || return 1
                job "$1-fig" 0:30:00 8G 1 --dependency=afterok:"$c" -- scripts/06_figures.R >/dev/null; echo "$c"; }

case "${1:-}" in
  setup)
    mkdir -p "$ENV_ROOT/bin"
    [ -x "$MM" ] || { curl -fL https://github.com/mamba-org/micromamba-releases/releases/latest/download/micromamba-linux-64 -o "$MM"; chmod +x "$MM"; }
    "$MM" create -y -r "$ENV_ROOT" -f environment.yml
    run() { R_LIBS= R_LIBS_USER=/nonexistent "$MM" run -r "$ENV_ROOT" -n threshgen "$@"; }
    run Rscript --no-init-file -e 'if (!requireNamespace("AlphaSimR", quietly = TRUE)) install.packages("AlphaSimR", repos = "https://cloud.r-project.org")'
    run R CMD INSTALL ..
    run Rscript --no-init-file -e 'library(ThreshGen); library(AlphaSimR); library(ggplot2); cat("SETUP DONE, AlphaSimR", format(packageVersion("AlphaSimR")), "\n")'
    ;;
  test)
    export ZI_PROFILE=test
    a=$(job t-prepare 0:30:00 16G 4 -- scripts/01_prepare.R)
    b=$(populations t-pop 1-2 --dependency=afterok:"$a")
    c=$(simulate t-sim 1-24 --dependency=afterok:"$b")
    d=$(chicken t-chicken 1-2 --dependency=afterok:"$a")
    e=$(collect t-collect --dependency=afterany:"$c":"$d")
    echo "test submitted; when job $e has finished, read logs/t-collect-*.log and results_test/"
    ;;
  prepare)
    a=$(job prepare 6:00:00 24G 8 -- scripts/01_prepare.R)
    b=$(populations pop 1-20 --dependency=afterok:"$a"); echo "submitted $a and $b"
    ;;
  trial)      a=$(simulate trial 361-480); b=$(collect trial-collect --dependency=afterany:"$a"); echo "submitted $a and $b" ;;
  simulation) a=$(simulate sim 1-720); b=$(collect sim-collect --dependency=afterany:"$a"); echo "submitted $a and $b" ;;
  chicken)    a=$(chicken chicken 1-16); b=$(collect chicken-collect --dependency=afterany:"$a"); echo "submitted $a and $b" ;;
  missing)
    f="results/${ZI_LINK:-$(sed -n 's/^  link = "\([a-z]*\)".*/\1/p' config.R)}_${ZI_FOLDS:-random}/missing_tasks.txt"
    [ -s "$f" ] || { echo "nothing missing (run collect first)"; exit 0; }
    a=$(simulate sim-again "$(cat "$f")"); b=$(collect sim-collect --dependency=afterany:"$a"); echo "submitted $a and $b" ;;
  collect)    collect collect ;;
  *) sed -n '2,15p' "$0" ;;
esac
