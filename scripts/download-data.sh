#!/usr/bin/env bash
# Download the public dataset for the reproduction track.
#
# Source: ArrayExpress / BioStudies accession E-MTAB-11268 (Nicin et al. 2022).
# NOTE: this deposit is NOT raw data — it is the single, already-integrated,
# Harmony-corrected, clustered & cell-typed Seurat v4 object (HCA healthy + 5
# aortic-stenosis septum samples). See CLAUDE.md "Reproduction scope".
#
# Files land in reproduction/data/ (gitignored). Re-runs are idempotent and the
# 542 MB object is checksum-verified.
#
# Usage:  ./scripts/download-data.sh
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DEST="$REPO_ROOT/reproduction/data"
BASE="https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/268/E-MTAB-11268/Files"
RDS="seurat_object_hca_as_harmonized_AS_SP_nuc_refined_cells.rds"
RDS_SHA256="681c9c72410a3e4e828334819af3d007a9f1d8e7a279dd434a9ce80d3a89e4a4"

mkdir -p "$DEST"

# small metadata description files (sample/data relationship + investigation)
for f in E-MTAB-11268.idf.txt E-MTAB-11268.sdrf.txt; do
  [[ -s "$DEST/$f" ]] || curl -fSL -A "Mozilla/5.0" -o "$DEST/$f" "$BASE/$f"
done

# the 542 MB analysis object
if [[ -s "$DEST/$RDS" ]] && shasum -a 256 "$DEST/$RDS" | grep -q "$RDS_SHA256"; then
  echo "$RDS already present and checksum OK — skipping."
else
  echo "Downloading $RDS (~542 MB)..."
  curl -fSL -A "Mozilla/5.0" -o "$DEST/$RDS" "$BASE/$RDS"
  echo "Verifying checksum..."
  echo "$RDS_SHA256  $DEST/$RDS" | shasum -a 256 -c -
fi

echo "Data ready in $DEST"
ls -lh "$DEST"
