# tools

`ext-spectral-prep.R` turns the public spectral flow data set below into one bridgenorm cell table. It does not run an evaluation. `ext-spectral-eval.R` evaluates batch correction on that table (section "Spectral evaluation" below).

## Data source and licence

Koenig Z, Andorf S, Tilburgs T, Eswar S. *CytoBatchFlagR: Spectral flow cytometry dataset*. Zenodo, 2025-05-12. [doi:10.5281/zenodo.15388817](https://doi.org/10.5281/zenodo.15388817). Licence: CC-BY-4.0.

The record has 72 unmixed FCS files (18 batches, 4 technical controls each) and two tables: `Table_1.pdf` (antibody panel) and `Table_2.csv` (file, batch, control, sample id). The data are not stored in this repository. Download them to a directory outside the repository and set the `EXT_RAW_DIR` environment variable to that directory (default `raw`). `EXT_OUT_FILE` sets the output table (default `prepared/ext_spectral_cells.rds`) and must end in `.rds`. The record's API lists the file sizes and md5 sums. Download with:

```
mkdir -p raw && cd raw
curl -sL https://zenodo.org/api/records/15388817 |
  python3 -c 'import json,sys;[print(f["links"]["self"]) for f in json.load(sys.stdin)["files"]]' |
  sed 's/+/%2B/g' | xargs -n 1 -P 4 curl -sLOJ
mv content Table_2.csv   # curl -J saves this file as "content"
```

## Mass cytometry smoke test

`mass-check.R` runs on the six control files in the CytoNorm package: Van Gassen S et al. 2020. *CytoNorm: a normalization algorithm for cytometry data*. Cytometry A. [doi:10.1002/cyto.a.23904](https://doi.org/10.1002/cyto.a.23904). The files are `inst/extdata/Gates_PTLG0{21,28,34}_Unstim_Control_{1,2}.fcs` in [github.com/saeyslab/CytoNorm](https://github.com/saeyslab/CytoNorm) (GPL >= 2), the first 1,000 cells of files from FlowRepository FR-FCM-Z247. They are not stored here. Download them with `curl -O https://raw.githubusercontent.com/saeyslab/CytoNorm/master/inst/extdata/<file>` into a directory outside the repository, then run `Rscript tools/mass-check.R <data_dir> <new_out_dir>`. This is a smoke test (3 plates). FR-FCM-Z247 itself (10 plates) is behind a reCAPTCHA; download it in a browser and pass that folder as `<data_dir>` for a real check.

## Spectral evaluation

`ext-spectral-eval.R` runs a 4-fold control rotation on the table from `ext-spectral-prep.R`. In each fold one control (tcu1, tcu2, tcs3 or tcs4) is the only bridge: every fit sees that control in every batch, and it is the reference donor. The other three controls are held out of every fit and scored. The anchor is the first batch in the sorted batch labels. The score is the held-out EMD in the 99-quantile form of `tools/sim-compare.R` (its `w1`, read from that file), averaged over the shared markers, for each held-out control and batch against the anchor batch's same control.

Arms: uncorrected, bridgenorm (grid 8x8, SOM seed 473), bridgenorm with `meta_clusters = 10`, bridgenorm grid 5x5, bridgenorm with `bn_control(min_cells = 15, table_min_cells = 50, shift_shrink_k = 100)`, CytoNorm defaults (15x15), CytoNorm 8x8, and cyCombine. cyCombine has no apply step, so it is scored in-sample (`in_sample = TRUE`). A failed arm is written as `NA` with its message and counts as "not lower". `paired_counts.csv` gives `k/n`, the replicates in which an arm is lower than bridgenorm, than CytoNorm default and than uncorrected, at two levels: `batch` (fold x held-out control x batch) and `fold_control` (EMD averaged over batches). A win means lower in every replicate. For `uncorrected` and cyCombine the same (control, batch) value recurs in every fold, so `n` repeats it; `n_unique` gives the number of distinct (control, batch) pairs and `note` flags those rows.

Full run (needs the prepared table from `ext-spectral-prep.R`; the job asks for 200 GB and 48 h, which is an estimate, see below):

```
R CMD INSTALL -l <lib> .
EXT_LIB=<lib> EXT_CELLS_FILE=<dir>/ext_spectral_cells.rds sbatch tools/ext-spectral-eval.sh
# cofactor 6000 sensitivity table
EXT_LIB=<lib> EXT_CELLS_FILE=<dir>/ext_spectral_cells_cof6000.rds sbatch tools/ext-spectral-eval.sh
```

Output goes to `tools/ext-v3/` (`tools/ext-v3-cof6000/` for the cofactor 6000 table; `EXT_OUT_DIR` overrides it and must not exist): `scores.csv`, `paired_counts.csv`, `summary.csv`, `settings.csv`, `sessionInfo.txt`. Smoke test on whole batches: `EXT_BATCHES=B01,B02,B03 EXT_CELLS_PER_FILE=20000 EXT_OUT_DIR=<new dir> Rscript tools/ext-spectral-eval.R`; `EXT_ARMS` takes a comma-separated subset of arm names.

`ext-figure.R` draws `vignettes/compare-data/external.png` (Figure 7.11 of the comparison chapter) from the copies of `scores.csv` and `settings.csv` in `vignettes/compare-data/` (`external_*.csv` and `external_cof6000_*.csv`).

`lockbox-figure.R` draws `vignettes/compare-data/lockbox.png` (Figure 7.12 of the comparison chapter) from `vignettes/compare-data/lockbox_scores.csv`. The lockbox results are in `sim-v3/lockbox/` (`scores.csv`, `summary.csv`, `settings.csv`, `paired_counts.csv`, `w2_paired_counts.csv`, `w2_accept.csv`), with copies as `lockbox_*.csv` in `vignettes/compare-data/`.

Resources. A smoke test (3 batches, 20,000 cells per file, 240,000 cells, 1 core) took 11 min and a peak of 4.3 GB. The full table has 13.8M cells (57 times more). Scaling the steps that grow with the cell count gives about 3 h per fold for the seven fit-and-apply arms (bridgenorm arms 8-15 s each and CytoNorm 45-65 s each in the smoke test), so about 12-14 h for four folds; CytoNorm's SOM fit uses at most 1e6 cells, so this may be an over-estimate. Peak memory for those arms is a few times the 3 GB table plus the bridge subset, below 100 GB. cyCombine runs on all 13.8M cells at once and was only tested at 240,000 cells (20 s); its time and memory at full size are unmeasured and may exceed the 200 GB and 48 h requested. `scores.csv` and the paired, summary and settings tables are written before cyCombine starts and rewritten after it, so an out-of-memory kill there keeps the other arms. Set `EXT_ARMS` to rerun cyCombine alone with more memory.

`real-scaling-tables.R` builds `real_scaling_paired.csv`, `real_scaling_m1.csv`, `real_allwells_paired.csv` and `real_scaling.png` (Figure 7.13, section 7.12 of the comparison chapter) in `vignettes/compare-data/` from the saved runs on two real data sets. The four run directories and the output directory are arguments: `Rscript tools/real-scaling-tables.R <scaling_1> <scaling_2> <allwells_1> <allwells_2> <out_dir>`.

## Study-alignment simulation (`sim-transfer.R`)

`sim-transfer.R` benchmarks `bn_apply()` with Empirical Bayes study alignment (`covariates = "condition"`) against pure bridge correction (`min_batches = 99`), CytoNorm, and cyCombine across true study sensitivities (`lambda_true`) and residual batch shifts (`tools/sim-transfer-v2/scores.csv`, `tools/sim-transfer-v2/settings.csv`, `tools/sim-transfer-v2/transfer.png`).

## Late-batch extension benchmark (`sim-extend.R`)

`sim-extend.R` benchmarks `bn_extend()` on a 6-batch simulation (`b1..b4` early with anchor `b1`, `b5..b6` late), 2 bridge donors and 6 study samples (`condition` `A`/`B`, +0.5 effect on `M`) per batch, with per-batch/state shift and stretch and `lambda_true` in `c(1, 0.5)`. It compares 6 arms on late-batch study RMSE to truth, condition-effect error, and bitwise invariance of early batches: `uncorrected`, `frozen_shift`, `extend_bridge` (`align = "none"`), `extend_naive_late`, `extend_frozen_lambda` (`lambda = early_res$lambda`), and `full_refit`. Run with `Rscript tools/sim-extend.R` (`--quick` for 2 seeds `601:602`, `--out=<dir>` or `BN_EXTEND_OUT`, `BN_EXTEND_SEEDS` to override `601:620`).

## 2.0.1 benchmark ports

`sim-compare.R`, `sim-longitudinal.R`, and `ext-spectral-eval.R` are ported to bridgenorm 2.0.1: frozen-bridge and held-out control arms pass `align = "none"` to `bn_apply()`, `sim-compare.R` and `sim-longitudinal.R` benchmark `bridgenorm_aligned` alongside `bridgenorm` and use `.bn_fit_paired()` / `.bn_apply()` for the `paired` arm, and removed 1.x `bn_control()` options (`meta_clusters`, `table_min_cells`, `shift_shrink_k`) are retired.
