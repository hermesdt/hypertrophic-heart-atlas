# Hypertrophic Heart Atlas — reanalysis project

A learning project that re-analyzes a published single-nucleus RNA-seq study, in two
tracks: a **faithful reproduction** of the original R pipeline, and a **fresh
reinterpretation** done mostly in Python.

## The paper

- **Title:** *A human cell atlas of the pressure-induced hypertrophic heart*
- **Authors / venue:** Nicin et al., *Nature Cardiovascular Research* **1**, 174–185 (2022)
- **DOI:** 10.1038/s44161-022-00019-7
- **Open-access copy:** https://pmc.ncbi.nlm.nih.gov/articles/PMC11357985/
- **What it is:** single-nucleus RNA-seq atlas of human hearts under pressure overload
  (aortic valve stenosis), focused on altered intercellular crosstalk (e.g. EPHB1 /
  ephrin-B2 signaling in cardiomyocytes).
- **Data** (verified against the paper's Data Availability statement):
  - This study's snRNA-seq: ArrayExpress **E-MTAB-11268** (5 severe aortic-stenosis /
    hypertrophic septum samples).
  - Healthy reference (14 septal hearts): borrowed from **Litvinuková et al.** — i.e. the
    "healthy" comparison is *not* generated here. Source: https://www.heartcellatlas.org/#DataSources
  - Integrated object = 88,536 nuclei, 19 clusters after Harmony integration.
- **Original code:** https://github.com/djhn75/DiseaseHeartCellAtlas (R, GPL-3.0). Files:
  `Generate_Data_and_Figures.R`, `helper_functions.R`, `create_reports.R`,
  `harmonizing.Rmd`, `harmonizing2.Rmd`, `README.md`. This is the starting point for the
  reproduction track.
- **Local readable copy:** `paper/markdown/nicin2022_hypertrophic_heart_atlas.md` (docling
  conversion of the PDF, base64 images stripped — see "Paper tooling" below).

### Original analysis stack (R unless noted)
| Tool | Version | Role |
|------|---------|------|
| Cell Ranger | 3 | read alignment / count matrices |
| Seurat | 4.0.2 | QC, clustering, DE |
| Harmony | 1.0 | batch integration |
| DoubletFinder | 2.0.3 | doublet removal |
| CellChat | 1.1.43 | cell–cell communication |
| CellPhoneDB | — | receptor–ligand (Python) |
| Metascape | web | GO enrichment |
| rstatix | 0.6.0 | statistics |
| Circos | — | crosstalk plots |

### ⚠️ Reproduction scope (discovered by reading the code + deposit)
"Reproduce as it is" is only **partly** possible from public data — important to know:
- **The deposit E-MTAB-11268 is NOT raw data.** It contains exactly one analysis object:
  `seurat_object_hca_as_harmonized_AS_SP_nuc_refined_cells.rds` (542 MB) — the *already
  integrated, Harmony-batch-corrected, clustered, cell-typed* Seurat v4 object (HCA healthy
  + 5 AS septum samples, nuclei) — plus two metadata text files (idf/sdrf). Downloaded to
  `reproduction/data/` (sha256 `681c9c72410a3e4e828334819af3d007a9f1d8e7a279dd434a9ce80d3a89e4a4`).
- **The pipeline's first half is NOT reproducible from public data.** In
  `Generate_Data_and_Figures.R` (and `harmonizing*.Rmd`) the raw inputs — the 5 AS patients'
  Cell Ranger `filtered_feature_bc_matrix` folders and the HCA `global_raw.h5ad` — are read
  from hardcoded internal lab paths (`/media/Helios_scStorage/...`). The raw AS matrices are
  not in the deposit; only the HCA atlas h5ad is independently downloadable (Sanger). So
  import → `FindIntegrationAnchors` → Harmony → clustering → annotation can't be rerun as-is.
- **What IS reproducible:** the downstream figure code (Fig 1, 3, 4) loads the 542 MB object
  and recomputes plots/stats — those are faithfully reproducible. Fig 2 (CellPhoneDB
  crosstalk) was produced via external bash on intermediate `.txt`/`.csv` files that are also
  not deposited, so it's only partially reproducible (we can re-run CellPhoneDB/CellChat on
  the object ourselves).
- **Consequence for the R env:** exact **Seurat 4.0.2 is unnecessary** — the integration
  step isn't rerunnable anyway, and the saved object already holds the clusters/embeddings/
  normalized data. We install the **current Seurat (5.x)**, which loads the deposited v4
  object via `UpdateSeuratObject()`; figure-level numbers reproduce identically. Only the two
  panels that *recompute* (CM subclustering, marker DE) may differ trivially vs. Seurat 4.
  Figure code uses version-robust accessors (`GetAssayData(..., layer="data")`, not
  `@assays$RNA@data`).
- **Methods vs. actual code mismatch:** the paper's Methods list DoubletFinder, rstatix and
  Metascape, but the public R code does **not** use them. The real figure stats are plain
  `t.test()` on per-patient means (n≈5) + `FindAllMarkers(test.use="bimod")`, with a
  cluster-aware t-test helper (`my.t.test.cluster`, adapted from `Hmisc`) for pseudoreplication.

### Statistics the paper used (the part we want to rethink)
Kolmogorov–Smirnov & Shapiro–Wilk **normality tests**, then Student's t / Wilcoxon,
one-way ANOVA + Tukey, Kruskal–Wallis + Dunn, Grubbs outlier test. The plan for the
reinterpretation track is to drop the normality-test-then-branch ritual in favor of more
defensible choices (e.g. rank-based / permutation / bootstrap approaches by default).

## Project structure

```
.
├── CLAUDE.md              # this file — keep updated as structure/decisions change
├── README.md              # human-facing quickstart (env reproduction steps)
├── .python-version        # 3.10 (uv)   [no .tool-versions: R is official cask, not asdf]
├── pyproject.toml         # Python deps (uv-managed)
├── renv.lock              # R package pin (Seurat 5.x + deps); tracked
├── scripts/               # one-command reproducibility
│   ├── setup-r.sh         #   verify official CRAN R (cask) toolchain
│   ├── setup-r-packages.R #   renv lib + Seurat 5.x via base binary install
│   └── download-data.sh   #   fetch + checksum E-MTAB-11268 into reproduction/data/
├── docs/                  # learning material (concepts-to-understand.md)
├── paper/                 # PDF (gitignored) + markdown/ readable conversion
├── reproduction/          # TRACK 1 — faithful repro of the original R pipeline
│   ├── upstream/          # original code cloned from djhn75/DiseaseHeartCellAtlas
│   │                      #   (commit 38510c5; .git removed; GPL-3.0)
│   ├── data/              # E-MTAB-11268 .rds (542 MB) + idf/sdrf (gitignored)
│   ├── R/                 # our runnable adaptation of the figure pipeline
│   ├── results/           # tables, DE outputs
│   └── figures/
└── reinterpretation/      # TRACK 2 — new interpretation, mostly Python
    ├── data/              # gitignored
    ├── notebooks/         # exploratory analysis
    ├── src/               # reusable Python modules
    └── figures/
```

## Environment

- **R: official CRAN R (Homebrew *cask* `r`, currently 4.6.0)** — installed with
  `brew install --cask r` (needs admin/password; can't run unattended). This is the
  R.framework build, so CRAN macOS binaries load. Run `./scripts/setup-r.sh` to verify.
  - **Why not asdf / Homebrew-formula R:** both build R *from source* → `pkgType="source"`,
    no R.framework, so CRAN binaries (sp, Matrix, igraph, Seurat…) install but fail to load
    (they link the official framework's `libR.dylib`). And source-*compiling* that stack
    failed here because the active **conda (miniforge) base env** pollutes the toolchain
    (igraph→conda libxml2, curl load errors). The official cask sidesteps all of it.
  - We removed the asdf `r` plugin and `brew unlink r`'d the Homebrew formula so the cask R
    is the default `R`. (Reverse the formula with `brew link r` if ever needed.)
  - **Dead-end history** (for future-me, don't repeat): tried asdf source-build R 4.1.3
    (fails: libcurl-8 rejected) → 4.3.3 (builds with `--without-x` + Homebrew
    CPPFLAGS/LDFLAGS + Homebrew curl) → but then CRAN binaries won't load (no framework)
    and source-compiles fail (conda). Net: don't use asdf/formula R for Seurat on macOS.
- **Python 3.10** via `uv`. Reinterpretation track will use scanpy/anndata-style tooling
  (to be added to `pyproject.toml` when that track starts).
- Note: a **conda/miniforge base env is active** in the login shell — harmless for binary
  R installs, but it's what broke every source-build attempt.

### Paper tooling (skills available)
Reusable skills for working with papers live at
`~/source/yazio/ml/datascience/papers-research/.claude/skills` and are available here:
- **read-pdf** — convert a PDF (URL or local) to markdown with `docling`
  (`docling --output <dir>/ <file>.pdf`). `docling` is installed (v2.76).
- **clean-markdown-images** — strip embedded `data:image` base64 from markdown
  (docling output is huge — e.g. this paper was 7 MB → 93 KB after cleaning).
- **url-to-markdown** — `curl` + `extract.py` for JS/SSL-heavy web articles.
- **notion-mcp** — read/write Notion (search → fetch → update).

### Common commands
```sh
# One-command reproduction (see README.md):
brew install --cask r           # one-time, needs your password (official R.framework)
./scripts/setup-r.sh            # verify the R toolchain
Rscript scripts/setup-r-packages.R   # renv lib + Seurat 5.x (binaries)
./scripts/download-data.sh      # E-MTAB-11268 → reproduction/data/ (checksum-verified)
uv sync                         # Python env (track 2)
```
Git hygiene: `reproduction/data/*` and `*.rds`/`*.h5ad` are gitignored; the 542 MB object
is never tracked — re-fetch via `download-data.sh`. `renv.lock` IS tracked (the pin).

## Status / decisions log
- 2026-06-21: **Reproduction track works.** Official CRAN R 4.6.0 + Seurat 5.5.0 (renv).
  `reproduction/R/01_figures.R` loads the deposited object and regenerates Fig 1/3/4.
  Headline result reproduced: CM EPHB1 healthy 1.33 → AS 0.009 (per-patient p<1e-4);
  VEGFA up, VEGFB down, disease score up. Stats in `reproduction/results/figure_stats.txt`.
  Commits: 0b332a5 (scaffold), 17adf51 (repro + R pivot).
- 2026-06-21: Project scaffolded. Two-track structure created
  (`reproduction/` = R, `reinterpretation/` = Python).
- 2026-06-21: Paper PDF downloaded to `paper/nicin2022_hypertrophic_heart_atlas.pdf`
  (from Europe PMC; gitignored).
- 2026-06-21: R pin moved 4.1.3 → **4.3.3** (4.1.3 won't build vs libcurl 8 on this Mac;
  user chose local asdf over Docker). Documented full macOS build recipe above.
- 2026-06-21: R 4.3.3 built & verified working (asdf plugin is lowercase `r`;
  `.tool-versions` = `r 4.3.3`). libcurl 8.20.0 + https confirmed inside R.
- 2026-06-21: Cloned original code → `reproduction/upstream/` (commit 38510c5, .git
  removed). Read it: confirmed the deposit is a processed object, not raw data — see
  "Reproduction scope" above. Downloaded E-MTAB-11268 .rds (542 MB) + idf/sdrf to
  `reproduction/data/`. Wrote bioinformatics learning guide → `docs/concepts-to-understand.md`.
- 2026-06-21: Added `scripts/` (setup-r.sh, setup-r-packages.R, download-data.sh) + README
  for one-command env reproduction. Confirmed the 542 MB `.rds` is gitignored (dry-run shows
  only `.gitkeep` placeholders would be committed).
- 2026-06-21: **R toolchain pivot.** Discovered asdf/Homebrew-formula R (both source builds)
  can't load CRAN macOS binaries (no R.framework), and source-compiling Seurat fails due to
  the active conda env. Switched to **official CRAN R (cask, 4.6.0)**: removed asdf `r`
  plugin, `brew unlink r`, deleted `.tool-versions`. Scripts/README/this file updated.
- 2026-06-21: Paper converted to markdown via docling + cleaned →
  `paper/markdown/nicin2022_hypertrophic_heart_atlas.md`. Verified Data/Code availability:
  data = ArrayExpress E-MTAB-11268 (+ Litvinuková healthy ref); code =
  github.com/djhn75/DiseaseHeartCellAtlas (R, GPL-3.0).
