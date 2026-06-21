# Hypertrophic Heart Atlas — reanalysis

A learning project re-analyzing **Nicin et al., "A human cell atlas of the pressure-induced
hypertrophic heart"** (*Nature Cardiovascular Research* 2022, DOI
[10.1038/s44161-022-00019-7](https://doi.org/10.1038/s44161-022-00019-7)).

Two tracks:
- **`reproduction/`** — faithfully re-run the original R analysis (figures) from the
  published Seurat object.
- **`reinterpretation/`** — a fresh, mostly-Python interpretation (rethinking the weaker
  statistics: normality testing, per-patient t-tests on n≈5, pseudoreplication).

New here? Start with **[`docs/concepts-to-understand.md`](docs/concepts-to-understand.md)** —
a from-scratch bioinformatics primer tied to this exact paper and code. Project layout,
decisions, and the detailed build backstory live in **[`CLAUDE.md`](CLAUDE.md)**.

> **Scope caveat:** the public deposit is *not* raw data — it's a single, already
> integrated/clustered/annotated Seurat object. The raw → integrated steps aren't
> reproducible from public files; the figure-level analysis is. See CLAUDE.md → "Reproduction scope".

## Reproduce the environment

Tooling expected: Homebrew (macOS), [`uv`](https://github.com/astral-sh/uv). Run from the
repo root:

```sh
# 1. R — official CRAN R (R.framework, so CRAN binaries load). Needs your password.
#    Use the *cask*, not the Homebrew formula or asdf (those are source builds that
#    can't load binaries — see CLAUDE.md "Environment").
brew install --cask r
./scripts/setup-r.sh                 # verify the toolchain

# 2. R packages — Seurat 5.x + deps into a project-local renv library
Rscript scripts/setup-r-packages.R

# 3. Data — downloads E-MTAB-11268 into reproduction/data/ (542 MB, checksum-verified, gitignored)
./scripts/download-data.sh

# 4. Python (reinterpretation track)
uv sync
```

The large `.rds` and all of `reproduction/data/` are gitignored — re-fetch with step 3,
never commit them.

## Provenance
- Original code: <https://github.com/djhn75/DiseaseHeartCellAtlas> (GPL-3.0), vendored at
  `reproduction/upstream/` (commit `38510c5`).
- Data: ArrayExpress/BioStudies **E-MTAB-11268**; healthy reference from Litvinuková et al.
  (heartcellatlas.org).
