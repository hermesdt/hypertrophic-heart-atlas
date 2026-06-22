# Plan / TODO — how to continue

Handoff notes for resuming this project. Deep context lives in `CLAUDE.md`
(structure, decisions, the "Reproduction scope" caveat, R-toolchain history).
Learning material in `docs/concepts-to-understand.md`.

## Where things stand (2026-06-21)
- ✅ Environment reproducible via `scripts/` + `README.md`. R = official CRAN R 4.6.0
  (cask), Seurat 5.5.0 pinned in `renv.lock`. Python = uv (3.10), deps not added yet.
- ✅ Data: `reproduction/data/seurat_object_*.rds` (542 MB, gitignored, checksum-verified).
- ✅ Reproduction track works: `reproduction/R/01_figures.R` regenerates Fig 1/3/4.
  Headline result reproduced (CM EPHB1 1.33→0.009, per-patient p<1e-4). Stats in
  `reproduction/results/figure_stats.txt`.
- Commits: `0b332a5` scaffold, `17adf51` reproduction + R pivot.

## Resume checklist (fresh shell / machine)
```sh
# verify env (no-ops if already set up)
R --version                       # expect 4.6.0, /usr/local/bin/R (official)
./scripts/setup-r.sh              # toolchain check
# if packages missing:  Rscript scripts/setup-r-packages.R
# if data missing:      ./scripts/download-data.sh
# smoke test the repro:
Rscript reproduction/R/01_figures.R && open reproduction/figures
```
If `R` resolves to a Homebrew/asdf build instead of the cask: `brew unlink r`
(see CLAUDE.md "Environment").

---

## Tasks

### Track 2 — Python reinterpretation (the main point) — NOT STARTED
The thesis: the paper's per-cell tests are pseudoreplicated (Fig 1c per-cell p≈0 over
45k cells). Redo the key comparisons honestly at the patient level.

- [ ] Add Python deps to `pyproject.toml`: `scanpy`, `anndata`, `scikit-misc`,
      `leidenalg`, `statsmodels`, `pydeseq2` (pseudobulk DE), `matplotlib`, `seaborn`.
      Then `uv sync`.
- [ ] Convert the Seurat object → AnnData. Easiest path: in R, `SeuratDisk::SaveH5Seurat`
      → `Convert(... , dest="h5ad")`, OR `sceasy::convertFormat`. Write to
      `reinterpretation/data/atlas.h5ad` (gitignored). Sanity-check cell/gene counts
      match (88,536 × 33,555) and that `dataset`, `cell_type`, `sample` carried over.
- [ ] `reinterpretation/notebooks/01_load_explore.ipynb`: load h5ad, basic QC/UMAP,
      confirm CM == the expected clusters.
- [ ] **Pseudobulk re-analysis** (`reinterpretation/src/` + a notebook): aggregate counts
      per (patient × cell_type), run DE with pydeseq2 or a per-patient mixed model. Compare
      EPHB1 / VEGFA / VEGFB / disease-score effect sizes + CIs to the paper's per-cell
      p-values. Make the pseudoreplication point quantitatively (n=5 vs 14, not 45k).
- [ ] Replace the "test-normality-then-branch" ritual with a default (rank-based or
      bootstrap/permutation on patient-level means). Show it gives the same conclusions
      with honest uncertainty.
- [ ] Short writeup `reinterpretation/FINDINGS.md`: what holds up, what was overstated.

### Track 1 — Reproduction: finish the gaps — PARTIAL
- [ ] **Fig 2 (cell–cell crosstalk)**: not reproducible from deposited files. Regenerate
      ourselves by running **CellChat** (R) or **CellPhoneDB** (Python) on the object,
      split by `dataset` (healthy vs AS). New script `reproduction/R/02_crosstalk.R`.
      Focus on the EPHB1/EFNB2 (CM↔EC) interaction the paper highlights.
- [ ] Optional: Fig 1d/1e (CM subclustering + markers) — these *recompute*, so expect
      minor Seurat-4-vs-5 differences; add to `01_figures.R` if wanted, label as such.
- [ ] Optional: side-by-side of our regenerated panels vs the paper's published figures
      (in `paper/` PDF) to document fidelity.

### Housekeeping — LOW PRIORITY
- [ ] Create the GitHub repo and push (`gh repo create`). Confirm `.gitignore` keeps the
      542 MB rds + figures out (already verified: dry-run shows only code/docs).
- [ ] Decide whether to publish figures (currently PNGs are gitignored as outputs).
- [ ] IDE: optionally `brew install --cask positron` for R+Python in one place
      (see chat notes), or just use VS Code's R extension.

## Open questions
- Pseudobulk DE tool: pydeseq2 (counts-based, principled) vs simple per-patient t/Wilcoxon
  on means — probably show both.
- The "healthy" reference is a *different study* (Litvinuková/HCA), not matched batches —
  worth calling out as a confound in the reinterpretation.
