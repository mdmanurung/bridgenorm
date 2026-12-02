#!/usr/bin/env bash
# Purpose: Run the W2 lockbox of benchmark v3 as a Slurm array and combine it. Lockbox = simulation seeds 501-530,
#          SOM seed 473, 5 scenarios (150 tasks), every arm of tools/sim-compare.R (the old arms, CytoNorm_default,
#          the oracle, bridgenorm_A1/A2/A3). The lockbox is read once (decision PB5): `submit` works once.
# Arrays: the cluster caps array size (MaxArraySize), so the 150 ids go out in several arrays; task id =
#          SLURM_ARRAY_TASK_ID + LOCKBOX_OFFSET, and ids keep their names task_NN.rds and their seeds.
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

CMD=${1:-} # submit, resubmit, task, combine

check_lib() {
  [ -d "$LOCKBOX_LIB/bridgenorm" ] || { echo "no bridgenorm in LOCKBOX_LIB=$LOCKBOX_LIB" >&2; exit 1; }
  [ -s "$LOCKBOX_LIB/BUILD_COMMIT" ] || { echo "missing $LOCKBOX_LIB/BUILD_COMMIT (git rev-parse HEAD > it at install)" >&2; exit 1; }
}

manual="LOCKBOX_LIB=$LOCKBOX_LIB sbatch -n1 -c1 --mem=16G -t 00:30:00 -J lockbox_combine --export=ALL $0 combine"

require_sentinel() { # task and combine run only inside a submitted lockbox; BN_LOCKBOX is set only after this
  [ -d "$LOCKBOX_SENTINEL" ] || { echo "no $LOCKBOX_SENTINEL: not a submitted lockbox" >&2; exit 1; }
  export BN_LOCKBOX=read-once
}

# Largest array index count per array: Slurm allows indices 0..MaxArraySize-1 and we use 1..limit.
# ARRAY_LIMIT overrides (tests); else the cluster's MaxArraySize minus 1; else 100.
array_limit() {
  if [ -n "${ARRAY_LIMIT:-}" ]; then lim=$ARRAY_LIMIT; else
    max=$(scontrol show config 2>/dev/null | awk '$1 == "MaxArraySize" {print $3}') || max=""
    case "$max" in ''|*[!0-9]*) lim=100 ;; *) lim=$((max - 1)) ;; esac
  fi
  case "$lim" in ''|*[!0-9]*) lim=100 ;; esac
  [ "$lim" -ge 2 ] || lim=100 # a limit under 2 is not usable (and would divide by zero)
  echo "$lim"
}

task_id() { echo $(($1 + $2)); } # $1 = SLURM_ARRAY_TASK_ID (index), $2 = LOCKBOX_OFFSET

# Reads task ids (one per line) on stdin; prints one "offset index_list" line per array. Ids are grouped in
# windows of `limit`: window w holds ids w*limit+1 .. (w+1)*limit, offset w*limit, index = id - offset.
plan_arrays() {
  awk -v limit="$1" '
    { w = int(($1 - 1) / limit); idx[w] = idx[w] (idx[w] == "" ? "" : ",") ($1 - w * limit); seen[w] = 1 }
    END { for (w = 0; w < 100000; w++) if (w in seen) print w * limit, idx[w] }'
}

submit_jobs() { # stdin = task ids, one per line
  limit=$(array_limit)
  plan=$(plan_arrays "$limit")
  arrays=""
  while read -r offset spec; do
    array=$(sbatch --parsable --array="$spec" -n1 -c1 --mem=16G -t "$TASK_TIME" -J lockbox \
      -o "$LOCKBOX_RUN/slurm-%A-%a.out" --export=ALL,LOCKBOX_OFFSET="$offset" "$0" task) || {
      if [ -z "$arrays" ] && [ "$CMD" = submit ]; then
        echo "sbatch of the first array failed; nothing ran. Fix the cause, delete $LOCKBOX_SENTINEL and $LOCKBOX_RUN, and submit again." >&2
      else
        echo "sbatch of an array failed. Arrays already submitted: ${arrays:-none}. Do NOT delete $LOCKBOX_SENTINEL or $LOCKBOX_RUN. After the submitted arrays end, run: $manual, then resubmit." >&2
      fi
      exit 1
    }
    arrays="${arrays:+$arrays:}$array"
    echo "$(date -Is) array $array offset $offset indices $spec" >> "$LOCKBOX_SENTINEL/info.txt"
  done <<< "$plan"
  combine=$(sbatch --parsable --dependency=afterany:"$arrays" -n1 -c1 --mem=16G -t 00:30:00 -J lockbox_combine \
    -o "$LOCKBOX_RUN/combine-%j.out" --export=ALL "$0" combine) || {
    echo "arrays $arrays are running but the combine job was not submitted. After they end, run: $manual" >&2
    exit 1
  }
  echo "$(date -Is) combine $combine after $arrays" >> "$LOCKBOX_SENTINEL/info.txt"
  echo "arrays $arrays combine $combine"
}

case "${1:-}" in
  submit)
    check_lib
    [ ! -e "$LOCKBOX_OUT" ] || { echo "$LOCKBOX_OUT exists: lockbox already read" >&2; exit 1; }
    mkdir "$LOCKBOX_SENTINEL" || { echo "$LOCKBOX_SENTINEL exists: lockbox already submitted (use resubmit for failed tasks)" >&2; exit 1; }
    echo "$(date -Is) commit $(cat "$LOCKBOX_LIB/BUILD_COMMIT") lib $(cd "$LOCKBOX_LIB" && pwd -P)" > "$LOCKBOX_SENTINEL/info.txt"
    mkdir "$LOCKBOX_RUN"
    seq 1 "$N_TASKS" | submit_jobs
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
      todo="${todo:+$todo$'\n'}$id"
    done < "$LOCKBOX_RUN/missing.txt"
    todo=$(printf '%s\n' "$todo" | sort -nu | sed '/^$/d')
    [ -n "$todo" ] || { echo "no listed task is missing: every listed result exists" >&2; exit 1; }
    printf '%s\n' "$todo" | submit_jobs
    ;;
  task)
    require_sentinel
    id=$(task_id "$SLURM_ARRAY_TASK_ID" "${LOCKBOX_OFFSET:?LOCKBOX_OFFSET not set}")
    [ ! -e "$LOCKBOX_RUN/$(printf 'task_%02d.rds' "$id")" ] || { echo "task $id already has a result; not rerun"; exit 0; }
    Rscript -e 'lib <- normalizePath(Sys.getenv("LOCKBOX_LIB")); got <- normalizePath(dirname(find.package("bridgenorm"))); if (!identical(got, lib)) stop("bridgenorm loads from ", got, ", not LOCKBOX_LIB ", lib, call. = FALSE)'
    Rscript tools/sim-compare.R run "$id" "$LOCKBOX_RUN" lockbox
    ;;
  combine)
    require_sentinel
    Rscript -e 'lib <- normalizePath(Sys.getenv("LOCKBOX_LIB")); got <- normalizePath(dirname(find.package("bridgenorm"))); if (!identical(got, lib)) stop("bridgenorm loads from ", got, ", not LOCKBOX_LIB ", lib, call. = FALSE)'
    Rscript tools/sim-compare.R combine "$LOCKBOX_RUN" "$LOCKBOX_OUT" lockbox
    Rscript tools/sim-compare.R summarise "$LOCKBOX_OUT"
    rm -f "$LOCKBOX_RUN/missing.txt"
    ;;
  plan) # test hook: task ids on stdin -> "offset indices" per array
    plan_arrays "$(array_limit)"
    ;;
  map) # test hook: map <offset> <index> -> task id
    task_id "$3" "$2"
    ;;
  *)
    echo "usage: LOCKBOX_LIB=<lib> $0 submit | resubmit" >&2
    exit 2
    ;;
esac
