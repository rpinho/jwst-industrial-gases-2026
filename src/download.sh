#!/bin/bash
# Fetch the 352 archive spectra listed in data/spectra/urls.txt into data/spectra/tbl/.
# The archive served them from a per-query workspace path (below), which can expire; the Zenodo record of this
# survey holds the same files (check them against the sha256 column of data/spectra/PROVENANCE.csv).
set -euo pipefail
cd "$(dirname "$0")/.."
BASE=${ARCHIVE_BASE:-https://exoplanetarchive.ipac.caltech.edu/workspace/TMP_CgcuWx_1066090/atmospheres/tab1/data}
mkdir -p data/spectra/tbl
while read -r p; do
  f="data/spectra/tbl/${p//\//_}"
  [ -s "$f" ] || curl -sSf -o "$f" "$BASE/$p"
done < data/spectra/urls.txt
echo "$(ls data/spectra/tbl | wc -l) files"
