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
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

check_lib() {
  [ -d "$LOCKBOX_LIB/bridgenorm" ] || { echo "no bridgenorm in LOCKBOX_LIB=$LOCKBOX_LIB" >&2; exit 1; }
  [ -s "$LOCKBOX_LIB/BUILD_COMMIT" ] || { echo "missing $LOCKBOX_LIB/BUILD_COMMIT (git rev-parse HEAD > it at install)" >&2; exit 1; }
}

manual="LOCKBOX_LIB=$LOCKBOX_LIB sbatch -n1 -c1 --mem=16G -t 00:30:00 -J lockbox_combine --export=ALL $0 combine"

require_sentinel() { # task and combine run only inside a submitted lockbox; BN_LOCKBOX is set only after this
  [ -d "$LOCKBOX_SENTINEL" ] || { echo "no $LOCKBOX_SENTINEL: not a submitted lockbox" >&2; exit 1; }
  export BN_LOCKBOX=read-once
}

submit_jobs() { # $1 = array spec
  array=$(sbatch --parsable --array="$1" -n1 -c1 --mem=16G -t "$TASK_TIME" -J lockbox \
    -o "$LOCKBOX_RUN/slurm-%A-%a.out" --export=ALL "$0" task) || {
    echo "sbatch of the array failed after $LOCKBOX_SENTINEL was created; nothing was read. Fix the cause, then delete $LOCKBOX_SENTINEL and $LOCKBOX_RUN (no task ran) and submit again." >&2
    exit 1
  }
  echo "$(date -Is) array $array tasks $1" >> "$LOCKBOX_SENTINEL/info.txt"
  combine=$(sbatch --parsable --dependency=afterany:"$array" -n1 -c1 --mem=16G -t 00:30:00 -J lockbox_combine \
    -o "$LOCKBOX_RUN/combine-%j.out" --export=ALL "$0" combine) || {
    echo "array $array is running but the combine job was not submitted. After the array ends, run: $manual" >&2
    exit 1
  }
  echo "$(date -Is) combine $combine" >> "$LOCKBOX_SENTINEL/info.txt"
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
    # keep integer ids 1-N_TASKS whose result file is absent; the list may be stale or hand-edited
    todo=""
    while read -r id; do
      case "$id" in ''|*[!0-9]*) continue ;; esac
      id=$((10#$id))
      [ "$id" -ge 1 ] && [ "$id" -le "$N_TASKS" ] || continue
      [ -e "$LOCKBOX_RUN/$(printf 'task_%02d.rds' "$id")" ] && continue
      todo="${todo:+$todo,}$id"
    done < "$LOCKBOX_RUN/missing.txt"
    [ -n "$todo" ] || { echo "no listed task is missing: every listed result exists" >&2; exit 1; }
    submit_jobs "$todo"
    ;;
  task)
    require_sentinel
    [ ! -e "$LOCKBOX_RUN/$(printf 'task_%02d.rds' "$SLURM_ARRAY_TASK_ID")" ] || { echo "task $SLURM_ARRAY_TASK_ID already has a result; not rerun"; exit 0; }
    Rscript -e 'lib <- normalizePath(Sys.getenv("LOCKBOX_LIB")); got <- normalizePath(dirname(find.package("bridgenorm"))); if (!identical(got, lib)) stop("bridgenorm loads from ", got, ", not LOCKBOX_LIB ", lib, call. = FALSE)'
    Rscript tools/sim-compare.R run "$SLURM_ARRAY_TASK_ID" "$LOCKBOX_RUN" lockbox
    ;;
  combine)
    require_sentinel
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
