#!/usr/bin/env bash
# Purpose: Run tools/ext-spectral-eval.R (4-fold control rotation on the prepared spectral table) as one Slurm job.
# Run:     From the package root, with the build under test in a private library:
#            R CMD INSTALL -l <lib> .
#            EXT_LIB=<lib> EXT_CELLS_FILE=<prepared .rds> sbatch tools/ext-spectral-eval.sh
#          The cofactor 6000 sensitivity run is the same command with the _cof6000 table (output goes to tools/ext-v3-cof6000):
#            EXT_LIB=<lib> EXT_CELLS_FILE=<prepared>_cof6000.rds sbatch tools/ext-spectral-eval.sh
#          Resources are set below (memory and time: see tools/README.md); override with sbatch options.
# Inputs:  EXT_LIB (private library with bridgenorm), EXT_CELLS_FILE, optional EXT_OUT_DIR (must not exist)
# Outputs: EXT_OUT_DIR (default tools/ext-v3, tools/ext-v3-cof6000 for the _cof6000 table) with scores.csv, paired_counts.csv, summary.csv, settings.csv,
#          sessionInfo.txt; the Slurm log is slurm-<jobid>.out in the submit folder
#SBATCH -J ext_spectral_eval
#SBATCH -n 1
#SBATCH -c 1
# 200 GB is an estimate, see tools/README.md
#SBATCH --mem=200G
#SBATCH -t 48:00:00
set -euo pipefail

EXT_LIB=${EXT_LIB:?set EXT_LIB to the private library holding the bridgenorm build to test}
export R_LIBS="$EXT_LIB${R_LIBS:+:$R_LIBS}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 # one BLAS thread, as tools/sim-lockbox.sh

Rscript -e 'lib <- normalizePath(Sys.getenv("EXT_LIB")); got <- normalizePath(dirname(find.package("bridgenorm"))); if (!identical(got, lib)) stop("bridgenorm loads from ", got, ", not EXT_LIB ", lib, call. = FALSE)'
Rscript tools/ext-spectral-eval.R
