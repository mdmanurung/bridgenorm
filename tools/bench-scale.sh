#!/usr/bin/env bash
# Purpose: Run tools/bench-memory.R <runs> times for one tool and size under /usr/bin/time -v, and append
#          one row per run to a CSV (tool, cells_total, run, seconds, peak_gb, cores, status).
# Run:     tools/bench-scale.sh <tool> <n_cells> <runs> <outfile.csv> [timeout_seconds]
#          Call it from a Slurm job in the package root. Threads are pinned to 1, so cores = 1.
# Inputs:  tools/bench-memory.R
# Outputs: <outfile.csv> (rows appended), one log per run next to it (<outfile>.<tool>_<cells>_<run>.log)
# seconds: the correction only (fit + apply), measured inside R. peak_gb: "Maximum resident set size" of the
#          whole process, which includes the input table.
tool=$1; n=$2; runs=$3; out=$4; limit=${5:-14400}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
[ -f "$out" ] || echo "tool,cells_total,run,seconds,peak_gb,cores,status" > "$out"
for run in $(seq "$runs"); do
  log="$out.${tool}_${n}_${run}.log"
  timeout "$limit" /usr/bin/time -v -o "$log.time" Rscript tools/bench-memory.R "$tool" "$n" "$run" "${BENCH_DEV:-}" > "$log" 2>&1
  code=$?
  kb=$(awk -F': ' '/Maximum resident/ {print $2}' "$log.time")
  secs=$(sed -n 's/.*seconds=\([0-9.]*\).*/\1/p' "$log" | tail -1)
  cells=$(sed -n 's/.*cells=\([0-9]*\).*/\1/p' "$log" | tail -1)
  case $code in 0) status=ok ;; 124) status=timeout ;; 137) status=killed_oom ;; *) status="failed_exit_$code" ;; esac
  echo "$tool,${cells:-$n},$run,${secs:-NA},$(awk -v k="${kb:-0}" 'BEGIN{printf "%.1f", k/1024/1024}'),1,$status" >> "$out"
done
