#!/usr/bin/env Rscript
# Install the R packages for the reproduction track into a project-local renv library.
#
# Requires the official CRAN R (R.framework) so binaries load — see scripts/setup-r.sh.
# We install with BASE `utils::install.packages` rather than renv's installer, because
# renv's parallel system-`curl` downloader fails on this setup ("failed to download").
# renv is still used for the project library + lockfile (versions are captured by snapshot).
#
# Version note: current Seurat (5.x), not the paper's 4.0.2 — the deposited object is
# already integrated/clustered/normalized, so figure-level numbers reproduce identically;
# only the panels that *recompute* (CM subclustering, marker DE) may differ trivially.
# See CLAUDE.md "Reproduction scope".
#
# Usage:  Rscript scripts/setup-r-packages.R     (from the repo root)

options(
  repos                = c(CRAN = "https://cloud.r-project.org"),
  download.file.method = "libcurl",
  Ncpus                = max(1L, parallel::detectCores() - 1L)
)

# Sanity: refuse to run on a source-built R (binaries won't load there).
if (.Platform$pkgType == "source") {
  stop("This R is a source build (pkgType=source); CRAN macOS binaries won't load.\n",
       "Install the official CRAN R:  brew install --cask r   (see scripts/setup-r.sh)")
}

if (!requireNamespace("renv", quietly = TRUE)) utils::install.packages("renv")
if (!file.exists("renv.lock")) renv::init(bare = TRUE, restart = FALSE)

pkgs <- c(
  "Seurat",        # current 5.x; loads the deposited v4 object via UpdateSeuratObject
  "tidyverse",     # dplyr/ggplot2/etc. used throughout the figure code
  "reshape2",      # melt() in composition plots
  "viridis",       # figure palettes
  "cowplot",       # DotPlot_costum theme in helper_functions.R
  "RColorBrewer",  # brewer.pal.info
  "Hmisc",         # t.test.cluster base for the cluster-aware pseudoreplication test
  "tictoc"         # timing in the upstream scripts
)

# Base installer (binaries; renv's downloader is broken here) into the renv project lib.
need <- setdiff(pkgs, rownames(installed.packages()))
if (length(need)) utils::install.packages(need, lib = .libPaths()[1])  # type defaults to binary on official R

renv::snapshot(prompt = FALSE)

cat("\nDone. renv.lock written. Sanity check:\n")
suppressMessages(library(Seurat))
cat("Seurat", as.character(packageVersion("Seurat")), "loaded OK\n")
