#!/usr/bin/env bash
# Reproducible R toolchain setup (macOS).
#
# We use the OFFICIAL CRAN R (Homebrew *cask* `r`), NOT asdf or the Homebrew
# *formula* `r`. Why: both asdf-R and the formula build R from source, which reports
# pkgType="source" and ships no R.framework — so CRAN macOS binaries (sp, Matrix,
# igraph, Seurat, ...) install but fail to load (they link the official R.framework
# libR.dylib). The official cask provides R.framework, so binaries just work.
#
# The cask install writes to /Library/Frameworks and needs admin rights, so it can't
# run unattended — run it yourself once:  brew install --cask r
# (If the Homebrew *formula* r is linked and shadows the cask R, run: brew unlink r)
#
# Usage:  ./scripts/setup-r.sh        (verifies the toolchain; installs nothing privileged)
set -euo pipefail

if ! command -v R >/dev/null; then
  echo "ERROR: no R on PATH. Install the official CRAN R first (needs your password):"
  echo "    brew install --cask r"
  echo "Then re-run this script."
  exit 1
fi

echo "R found:"; R --version | head -2
RHOME="$(Rscript -e 'cat(R.home())')"
PKGTYPE="$(Rscript -e 'cat(.Platform$pkgType)')"
echo "R.home : $RHOME"
echo "pkgType: $PKGTYPE"

case "$RHOME" in
  /Library/Frameworks/R.framework/*) : ;;  # official build — good
  *) echo "WARNING: this R is not the official R.framework build ($RHOME)."
     echo "         CRAN macOS binaries may fail to load. Prefer 'brew install --cask r'"
     echo "         and 'brew unlink r' if the Homebrew formula is shadowing it." ;;
esac

echo "Verifying https-capable libcurl inside R..."
Rscript -e 'stopifnot(capabilities("libcurl")); cat("libcurl", libcurlVersion(), "OK\n")'
echo
echo "Next: install R packages with  Rscript scripts/setup-r-packages.R"
