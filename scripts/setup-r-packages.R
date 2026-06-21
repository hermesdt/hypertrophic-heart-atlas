#!/usr/bin/env Rscript
# Install the R packages for the reproduction track into a project-local renv library.
#
# We pin Seurat to the 4.x line (NOT the paper's exact 4.0.2): the integration step
# isn't reproducible from public data anyway, and the deposited object already holds
# the clusters/embeddings/normalized values, so any Seurat 4.x reproduces the
# figure-level numbers identically while installing cleanly from CRAN binaries on
# R 4.3.3. See CLAUDE.md "Reproduction scope".
#
# Usage:  Rscript scripts/setup-r-packages.R     (run from the repo root)

# Prefer CRAN binaries (fast) — Posit Public Package Manager serves macOS/Linux binaries.
options(
  repos = c(CRAN = "https://packagemanager.posit.co/cran/latest"),
  Ncpus = max(1L, parallel::detectCores() - 1L)
)

if (!requireNamespace("renv", quietly = TRUE)) install.packages("renv")

# Initialize a project-local library on first run (bare = don't auto-snapshot yet).
if (!file.exists("renv.lock")) renv::init(bare = TRUE, restart = FALSE)

cran_pkgs <- c(
  "Seurat",        # pulls SeuratObject; 4.x loads the deposited v4 object
  "harmony",       # batch integration (not rerunnable here, but used by upstream)
  "tidyverse",     # dplyr/ggplot2/etc. used throughout the figure code
  "reshape2",      # melt() in composition plots
  "viridis",       # figure palettes
  "cowplot",       # DotPlot_costum theme in helper_functions.R
  "RColorBrewer",  # brewer.pal.info
  "Hmisc",         # t.test.cluster base for the cluster-aware pseudoreplication test
  "tictoc"         # timing in the upstream scripts
)

# Pin Seurat to the last 4.x release for fidelity to the paper era.
renv::install("Seurat@4.4.0")
renv::install(setdiff(cran_pkgs, "Seurat"))

# Optional / heavier (cell-cell communication + integration metrics). Uncomment as needed:
# renv::install("immunogenomics/lisi")     # GitHub-only
# renv::install("theislab/kBET")           # GitHub-only
# renv::install("jinworks/CellChat")       # GitHub-only; paper used v1.1.43

renv::snapshot(prompt = FALSE)
cat("\nDone. renv.lock written. Sanity check:\n")
suppressMessages(library(Seurat))
cat("Seurat", as.character(packageVersion("Seurat")), "loaded OK\n")
