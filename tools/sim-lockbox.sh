#!/usr/bin/env bash
# Purpose: Run the W2 lockbox of benchmark v3 as a Slurm array and combine it. Lockbox = simulation seeds 501-530,
#          SOM seed 473, 5 scenarios (150 tasks), every arm of tools/sim-compare.R (the old arms, CytoNorm_default,
#          the oracle, bridgenorm_A1/A2/A3). The lockbox is read once (decision PB5): `submit` works once.
# Run:     From the package root (not on a login node). Install the build under test, then record its commit:
#            R CMD INSTALL -l <lib> . && git rev-parse HEAD > <lib>/BUILD_COMMIT
#            LOCKBOX_LIB=<lib> tools/sim-lockbox.sh submit
#          submit sends the array (1 core, 16 GB per task) and a combine job that runs after every task has ended.
#          If tasks failed, combine fails and writes every missing task id to tools/sim-v3/lockbox_run/missing.txt.
#          Complete the SAME read (same seeds, same build) with: LOCKBOX_LIB=<lib> tools/sim-lockbox.sh resubmit
#          Then: Rscript tools/sim-lockbox-report.R tools/sim-v3/lockbox
# Inputs:  tools/sim-compare.R, tools/sim-v3/samusik24.csv, <lib>/BUILD_COMMIT
# Outputs: tools/sim-v3/lockbox.started/info.txt  read-once sentinel (date, commit, job ids); git-ignored; never delete
#          tools/sim-v3/lockbox_run/task_NN.rds   one per task, plus slurm logs and missing.txt; git-ignored
#          tools/sim-v3/lockbox/scores.csv, settings.csv, summary.csv, paired_counts.csv   (written by combine)
set -euo pipefail

LOCKBOX_SENTINEL=tools/sim-v3/lockbox.started # fixed: not an env setting, so the gate cannot be re-opened by one
LOCKBOX_RUN=tools/sim-v3/lockbox_run          # task results
LOCKBOX_OUT=tools/sim-v3/lockbox              # combined scores; must not exist when combine starts
LOCKBOX_LIB=${LOCKBOX_LIB:?set LOCKBOX_LIB to the private library holding the bridgenorm build to test}
N_TASKS=150                                   # 5 scenarios x 30 simulation seeds x 1 SOM seed
TASK_TIME=${TASK_TIME:-04:00:00}
export R_LIBS="$LOCKBOX_LIB${R_LIBS:+:$R_LIBS}"
export LOCKBOX_LIB
export BN_LOCKBOX=read-once
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

check_lib() {
  [ -d "$LOCKBOX_LIB/bridgenorm" ] || { echo "no bridgenorm in LOCKBOX_LIB=$LOCKBOX_LIB" >&2; exit 1; }
  [ -s "$LOCKBOX_LIB/BUILD_COMMIT" ] || { echo "missing $LOCKBOX_LIB/BUILD_COMMIT (git rev-parse HEAD > it at install)" >&2; exit 1; }
}

submit_jobs() { # $1 = array spec
  array=$(sbatch --parsable --array="$1" -n1 -c1 --mem=16G -t "$TASK_TIME" -J lockbox \
    -o "$LOCKBOX_RUN/slurm-%A-%a.out" --export=ALL "$0" task)
  combine=$(sbatch --parsable --dependency=afterany:"$array" -n1 -c1 --mem=16G -t 00:30:00 -J lockbox_combine \
    -o "$LOCKBOX_RUN/combine-%j.out" --export=ALL "$0" combine)
  echo "$(date -Is) array $array tasks $1 combine $combine" >> "$LOCKBOX_SENTINEL/info.txt"
  echo "array $array combine $combine"
}

case "${1:-}" in
  submit)
    check_lib
    [ ! -e "$LOCKBOX_OUT" ] || { echo "$LOCKBOX_OUT exists: lockbox already read" >&2; exit 1; }
    mkdir "$LOCKBOX_SENTINEL" || { echo "$LOCKBOX_SENTINEL exists: lockbox already submitted (use resubmit for failed tasks)" >&2; exit 1; }
    echo "$(date -Is) commit $(cat "$LOCKBOX_LIB/BUILD_COMMIT") lib $(cd "$LOCKBOX_LIB" && pwd -P)" > "$LOCKBOX_SENTINEL/info.txt"
    mkdir "$LOCKBOX_RUN"
    submit_jobs "1-$N_TASKS"
    ;;
  resubmit)
    check_lib
    [ -d "$LOCKBOX_SENTINEL" ] || { echo "no submit yet" >&2; exit 1; }
    [ ! -e "$LOCKBOX_OUT" ] || { echo "$LOCKBOX_OUT exists: nothing to complete" >&2; exit 1; }
    [ -s "$LOCKBOX_RUN/missing.txt" ] || { echo "no $LOCKBOX_RUN/missing.txt: run combine first" >&2; exit 1; }
    grep -q "commit $(cat "$LOCKBOX_LIB/BUILD_COMMIT") " "$LOCKBOX_SENTINEL/info.txt" || { echo "build commit differs from the submit" >&2; exit 1; }
    submit_jobs "$(paste -sd, "$LOCKBOX_RUN/missing.txt")"
    ;;
  task)
    Rscript -e 'lib <- normalizePath(Sys.getenv("LOCKBOX_LIB")); got <- normalizePath(dirname(find.package("bridgenorm"))); if (!identical(got, lib)) stop("bridgenorm loads from ", got, ", not LOCKBOX_LIB ", lib, call. = FALSE)'
    Rscript tools/sim-compare.R run "$SLURM_ARRAY_TASK_ID" "$LOCKBOX_RUN" lockbox
    ;;
  combine)
    Rscript -e 'lib <- normalizePath(Sys.getenv("LOCKBOX_LIB")); got <- normalizePath(dirname(find.package("bridgenorm"))); if (!identical(got, lib)) stop("bridgenorm loads from ", got, ", not LOCKBOX_LIB ", lib, call. = FALSE)'
    Rscript tools/sim-compare.R combine "$LOCKBOX_RUN" "$LOCKBOX_OUT" lockbox
    Rscript tools/sim-compare.R summarise "$LOCKBOX_OUT"
    rm -f "$LOCKBOX_RUN/missing.txt"
    ;;
  *)
    echo "usage: LOCKBOX_LIB=<lib> $0 submit | resubmit" >&2
    exit 2
    ;;
esac
