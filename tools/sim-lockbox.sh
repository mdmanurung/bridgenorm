#!/usr/bin/env bash
# Purpose: Run the W2 lockbox of benchmark v3 as a Slurm array and combine it. Lockbox = simulation seeds 501-530,
#          SOM seed 473, 5 scenarios (150 tasks), every arm of tools/sim-compare.R (the old arms, CytoNorm_default,
#          the oracle, bridgenorm_A1/A2/A3). The lockbox is read once (decision PB5): do not submit it twice.
# Run:     From the package root, with the package installed in LOCKBOX_LIB (not a login-node job):
#            LOCKBOX_LIB=<private lib> tools/sim-lockbox.sh submit
#          submit sends the array (1 core, 16 GB per task) and a combine job that runs after every task succeeds.
#          Then: Rscript tools/sim-lockbox-report.R tools/sim-v3/lockbox
# Inputs:  tools/sim-compare.R, tools/sim-v3/samusik24.csv
# Outputs: LOCKBOX_RUN/task_NN.rds (default tools/sim-v3/lockbox_run/, one per task, git-ignored scratch)
#          tools/sim-v3/lockbox/scores.csv, settings.csv, summary.csv, paired_counts.csv (written by combine)
#          LOCKBOX_RUN/slurm-<job>-<task>.out, one log per task
set -euo pipefail

LOCKBOX_RUN=${LOCKBOX_RUN:-tools/sim-v3/lockbox_run} # task results; must not exist at submit (read once)
LOCKBOX_OUT=tools/sim-v3/lockbox                      # combined scores; must not exist at submit
LOCKBOX_LIB=${LOCKBOX_LIB:?set LOCKBOX_LIB to the private library holding the bridgenorm build to test}
N_TASKS=150                                           # 5 scenarios x 30 simulation seeds x 1 SOM seed
TASK_TIME=${TASK_TIME:-04:00:00}
export R_LIBS="$LOCKBOX_LIB${R_LIBS:+:$R_LIBS}"
export BN_LOCKBOX=read-once
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

case "${1:-}" in
  submit)
    [ ! -e "$LOCKBOX_RUN" ] && [ ! -e "$LOCKBOX_OUT" ] || { echo "lockbox already run or started: $LOCKBOX_RUN or $LOCKBOX_OUT exists" >&2; exit 1; }
    mkdir -p "$LOCKBOX_RUN"
    array=$(sbatch --parsable --array=1-$N_TASKS -n1 -c1 --mem=16G -t "$TASK_TIME" -J lockbox \
      -o "$LOCKBOX_RUN/slurm-%A-%a.out" --export=ALL "$0" task)
    sbatch --dependency=afterok:"$array" -n1 -c1 --mem=16G -t 00:30:00 -J lockbox_combine \
      -o "$LOCKBOX_RUN/combine-%j.out" --export=ALL "$0" combine
    echo "array $array"
    ;;
  task)
    Rscript tools/sim-compare.R run "$SLURM_ARRAY_TASK_ID" "$LOCKBOX_RUN" lockbox
    ;;
  combine)
    Rscript tools/sim-compare.R combine "$LOCKBOX_RUN" "$LOCKBOX_OUT" lockbox
    Rscript tools/sim-compare.R summarise "$LOCKBOX_OUT"
    ;;
  *)
    echo "usage: LOCKBOX_LIB=<lib> $0 submit" >&2
    exit 2
    ;;
esac
