# tools

`ext-spectral-prep.R` turns the public spectral flow data set below into one bridgenorm cell table. It does not run an evaluation.

## Data source and licence

Koenig Z, Andorf S, Tilburgs T, Eswar S. *CytoBatchFlagR: Spectral flow cytometry dataset*. Zenodo, 2025-05-12. [doi:10.5281/zenodo.15388817](https://doi.org/10.5281/zenodo.15388817). Licence: CC-BY-4.0.

The record has 72 unmixed FCS files (18 batches, 4 technical controls each) and two tables: `Table_1.pdf` (antibody panel) and `Table_2.csv` (file, batch, control, sample id). The data are not stored in this repository. Download them to a directory outside the repository and set `RAW_DIR` in the script. The record's API lists the file sizes and md5 sums. Download with:

```
mkdir -p raw && cd raw
curl -sL https://zenodo.org/api/records/15388817 |
  python3 -c 'import json,sys;[print(f["links"]["self"]) for f in json.load(sys.stdin)["files"]]' |
  sed 's/+/%2B/g' | xargs -n 1 -P 4 curl -sLOJ
mv content Table_2.csv   # curl -J saves this file as "content"
```
