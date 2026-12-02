# tools

`ext-spectral-prep.R` turns the public spectral flow data set below into one bridgenorm cell table. It does not run an evaluation.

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
