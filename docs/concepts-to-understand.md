# Concepts to Understand: A Learning Guide for the Hypertrophic Heart Atlas

This guide is written for a **strong software engineer who is a beginner in bioinformatics**.
You are re-analyzing Nicin et al. (2022), *"A human cell atlas of the pressure-induced
hypertrophic heart"* (Nature Cardiovascular Research). The goal here is **not** to re-derive
the biology, but to give you the *assumed background* — the concepts the authors take for
granted — so you can read the paper and the original R code and know what each step is doing
and why.

Everything below is tied to the actual sources on disk:

- Paper: `paper/markdown/nicin2022_hypertrophic_heart_atlas.md`
- Main figure pipeline: `reproduction/upstream/Generate_Data_and_Figures.R`
- Helper functions: `reproduction/upstream/helper_functions.R`
- Integration notebooks: `reproduction/upstream/harmonizing.Rmd`, `harmonizing2.Rmd`
- Per-cell-type report generator: `reproduction/upstream/create_reports.R`

A mental model to hold onto, since you come from software:

> snRNA-seq gives you a giant **sparse matrix** of integer counts (genes × cells). Almost
> everything in the pipeline is (1) cleaning that matrix, (2) reducing its dimensionality,
> (3) clustering the cells, (4) labeling clusters with biology, and (5) running statistical
> comparisons between two conditions (healthy vs. diseased). It is an ETL + unsupervised-ML +
> stats pipeline whose "rows" happen to be genes and whose "records" happen to be cells.

---

## Table of contents

- [A. Biology background](#a-biology-background)
- [B. snRNA-seq fundamentals](#b-single-cell--single-nucleus-rna-seq-fundamentals)
- [C. The standard analysis pipeline](#c-the-standard-scrna-seq-analysis-pipeline)
- [D. Cell-cell communication analysis](#d-cell-cell-communication-analysis)
- [E. The statistics used (and why parts are weak)](#e-the-statistics-used--and-a-critical-look)
- [F. Glossary, learning order, and resources](#f-glossary-learning-order-and-resources)

---

## A. Biology background

### A.1 What is the study about, in one paragraph

The heart muscle can thicken in response to chronic pressure overload — when the heart has to
pump against too much resistance. A common cause is **aortic (valve) stenosis (AS)**: the aortic
valve narrows, so the left ventricle must generate higher pressure to push blood out. Over time
the muscle cells enlarge ("hypertrophy"). This is initially adaptive but eventually
maladaptive and can lead to heart failure. The authors profiled the gene expression of
individual cell nuclei from hypertrophied human hearts (5 AS patients) and compared them to
healthy hearts (14 donors from a public atlas). Their headline finding: in disease,
heart-muscle cells **lose** a receptor called **EPHB1**, which is normally activated by a
ligand **EFNB2 (ephrin-B2)** made by neighboring blood-vessel (endothelial) cells. Losing this
cell-to-cell signal removes a brake on hypertrophy.

### A.2 The cell types in the heart (and why a "cell atlas" matters)

A tissue is not one cell type — it's a community. The whole point of single-cell methods is to
take the tissue apart computationally into its component cell types and study each one. The
paper annotates these major types (see `harmonizing.Rmd` line ~199, where Seurat clusters are
mapped to names, and the `cluster_to_cell` / `cluster_order` lists in `create_reports.R`):

| Cell type | Abbrev. | What it does | Role in this paper |
|---|---|---|---|
| Cardiomyocytes | CM | The contractile muscle cells; do the actual pumping | The protagonists — they hypertrophy and lose EPHB1 |
| Endothelial cells | EC | Line the inside of blood vessels | Source of the ligand EFNB2; "angiocrine" signaling partner |
| Fibroblasts | FB | Make extracellular matrix (structural scaffold, collagen) | Drive fibrosis (scarring/stiffening) in disease |
| Pericytes | PC | Wrap around small vessels/capillaries; support them | A "mural" (vessel-wall) cell type |
| Smooth muscle cells | SMC | Muscle in walls of larger vessels | Another mural type |
| Immune cells | LC / MC / Lymphoid / Myeloid | Leukocytes, monocytes/macrophages, lymphocytes | Resident & infiltrating immune cells |
| Neuronal(-like) cells | NLC / Neuro | Nerve-associated cells | Minor population; flagged as "neuronal-like" because they lacked canonical neuron markers |

Note a subtlety this paper hits directly: because nuclei are messy and the integration of two
datasets is imperfect, some clusters expressed muscle markers **plus** endothelial/fibroblast/
pericyte markers. Rather than call them doublets, the authors labeled them "CM-EC", "CM-PC",
"CM-FB" (paper Results, "Data integration and cell annotation"). One cluster (cluster 8)
failed QC and was dropped. This is a good early lesson: **cell-type labels are interpretations,
not ground truth.**

### A.3 Aortic stenosis → pressure overload → cardiac hypertrophy

The causal chain the paper studies:

1. **Aortic stenosis** — the aortic valve narrows.
2. **Pressure overload** — the left ventricle pumps against higher resistance.
3. **Cardiac hypertrophy** — cardiomyocytes enlarge and the wall thickens. The diagnostic
   threshold used for the histology cohort is left-ventricular wall thickness > 15 mm
   (paper Methods, "Patient material for histological validation").
4. Eventually: impaired function and **heart failure**.

To validate findings beyond the human snRNA-seq data, the authors use **TAC (transverse aortic
constriction)** in mice — surgically tying a band around the aorta to artificially create
pressure overload (paper Methods, "Transverse aortic constriction model"). TAC is the standard
mouse model of pressure-overload hypertrophy. They also induce hypertrophy in cultured rat
cardiomyocytes with **phenylephrine (PE)**, a chemical stressor.

### A.4 The key biological finding: Eph/ephrin crosstalk

The central concept is **intercellular crosstalk**: cells talk to each other by one cell
secreting/displaying a **ligand** that binds a **receptor** on another cell.

- **Eph receptors** (EPHA1–A10, EPHB1–B6) are receptor tyrosine kinases on the cell surface.
- **Ephrins** (EFNA*, EFNB*) are their ligands.
- This is **contact-dependent** signaling — both cells must be physically adjacent, which is
  exactly why a *tissue-level* cell atlas (knowing which cell types sit next to which) matters.

The story:
- **EPHB1** is highly and specifically expressed in cardiomyocytes (Fig. 3a–e).
- In hypertrophy, EPHB1 is dramatically downregulated — "almost absent" (Fig. 3b,c,f).
- **EFNB2 (ephrin-B2)** is made mainly by endothelial cells (Fig. 4a,b).
- So in a healthy heart, endothelial EFNB2 activates cardiomyocyte EPHB1; in disease that
  signal is broken.
- Functional validation: adding recombinant EFNB2 protects cardiomyocytes from hypertrophy;
  silencing EFNB2 in endothelial cells *induces* hypertrophy in co-cultured cardiomyocytes;
  overexpressing EPHB1 prevents it (Fig. 4c–i).

Alongside this, the paper highlights a **VEGFA/VEGFB switch**: pro-angiogenic VEGFA goes up
while maturation-supporting VEGFB goes down in diseased cardiomyocytes (Fig. 1h,i).

### A.5 Marker genes — the Rosetta Stone of cell typing

A **marker gene** is a gene expressed (much) more highly in one cell type than others, so its
expression "marks" that type. Cell-type annotation = looking at which markers light up in each
cluster. The code uses a recurring marker panel — see the `FeaturePlot(...)` call in
`harmonizing.Rmd` line ~195:

```r
FeaturePlot(seurat_object, features = c("DCN","RGS5","MYH11","VWF","GPAM",
                                        "NRXN3","NPPA","FHL2","CD163","LYZ","PTPRC","RBPJ"))
```

Here is what each marker means and why it identifies a cell type:

| Gene | Stands for / product | Marks | Intuition |
|---|---|---|---|
| `MYH6` | Myosin heavy chain 6 (α, "fast") | Cardiomyocytes (healthy) | Contractile motor protein; α-isoform dominant in healthy adult human |
| `MYH7` | Myosin heavy chain 7 (β, "slow") | Cardiomyocytes (stressed) | The "fetal" isoform; re-expressed under stress. MYH6↓/MYH7↑ is a classic hypertrophy signature (Fig. 1b) |
| `TNNT2` | Cardiac troponin T | Cardiomyocytes | Core sarcomere (contractile unit) component |
| `NPPA` / `NPPB` | Natriuretic peptides A/B (ANP/BNP) | Stressed cardiomyocytes | Hormones released by stretched/stressed muscle; clinical heart-failure biomarkers |
| `VWF` | von Willebrand factor | Endothelial cells | Clotting protein made by vessel-lining cells |
| `PECAM1` (CD31), `CDH5` (VE-cadherin) | Endothelial adhesion molecules | Endothelial cells | Canonical EC surface markers |
| `DCN` | Decorin | Fibroblasts | Extracellular-matrix proteoglycan |
| `PDGFRA`, `LAMB1` | PDGF receptor α, laminin β1 | Fibroblasts | Growth-factor receptor / matrix protein typical of FBs |
| `RGS5` | Regulator of G-protein signaling 5 | Pericytes | Classic pericyte marker |
| `MYH11` | Smooth-muscle myosin | Smooth muscle cells | Contractile protein specific to SMCs |
| `PTPRC` (CD45) | Protein tyrosine phosphatase receptor C | All immune cells (leukocytes) | The pan-leukocyte marker |
| `CD163`, `LYZ` | Scavenger receptor / lysozyme | Myeloid cells (macrophages/monocytes) | Phagocyte markers |
| `NRXN3` (neurexins) | Synaptic adhesion molecule | Neuronal-like cells | Nerve-associated marker |
| `GPAM` | Glycerol-3-phosphate acyltransferase | Adipocytes | Fat-metabolism enzyme |
| `RBPJ`, `FHL2` | Notch transcription factor / LIM protein | Used as supporting markers | Help disambiguate clusters |

The hypertrophy/stress panel hard-coded for the "disease score" (Fig. 1c,
`Generate_Data_and_Figures.R` line ~110):

```r
hyp_genes <- c("NPPA","NPPB","MYH7","MYH7B","XIRP2","PFKP","CMYA5","ACTA1","TNNI3","ANKRD1")
```

These are all genes that go **up** when a cardiomyocyte is stressed. The code literally sums
their per-cell normalized expression (`rowSums(hyp_df[3:12])`) into a single `Disease_Score`
and compares the score between conditions — a hand-rolled "module score."

---

## B. Single-cell / single-nucleus RNA-seq fundamentals

### B.1 What snRNA-seq measures

RNA-seq measures **gene expression**: how many mRNA molecules of each gene are present. The
"central dogma" shortcut: DNA (the same in every cell) → RNA (varies by cell type and state) →
protein. By counting RNA, you read out *what each cell is currently doing*.

- **scRNA-seq** (single-**cell**): measures RNA from whole individual cells.
- **snRNA-seq** (single-**nucleus**): measures RNA from individual **nuclei** only.

### B.2 Nuclei vs. cells — and why this paper uses nuclei

Why nuclei instead of whole cells? **Cardiomyocytes are huge** (long, striated muscle fibers)
and fragile; they do not survive the dissociation needed to capture whole single cells, and
they clog the microfluidics. Isolating nuclei sidesteps this — you can even use frozen tissue.
The trade-offs you should know:

- Nuclei contain mostly **nascent/unspliced and nuclear RNA**, so you capture fewer transcripts
  per nucleus and a somewhat different RNA pool than whole-cell methods.
- A practical consequence in this paper: the **mitochondrial gene fraction is low** in nuclei
  (mito RNA lives in the cytoplasm, not the nucleus). That's why the per-cell mito filter is
  set generously (`percent.mito < 10`, see C.1) and why the code has to *rescale* HCA mito
  values: `harmonizing.Rmd` line ~287 multiplies `percent_mito` by 100 for the HCA dataset
  because the two datasets stored it on different scales (fraction vs. percent). Cross-dataset
  unit mismatches like this are a recurring real-world hazard.

### B.3 The count matrix (genes × cells)

The fundamental data structure is a **matrix**:

- **rows = genes** (features), ~20,000–30,000.
- **columns = cells/nuclei** (here, ~88,536 after integration).
- **entry (g, c) = number of transcripts of gene g detected in cell c** — a non-negative
  integer count.

In Seurat this lives at `object@assays$RNA@counts` (raw) and `@data` (normalized). You'll see
the code index it directly, e.g. `CM_Object@assays$RNA@data["NPPA",]`
(`Generate_Data_and_Figures.R` line ~114) — that's "the normalized expression of NPPA across
all cells," a single row of the matrix.

### B.4 How the raw data is produced: 10x Genomics, barcodes, UMIs

The paper used the **10x Genomics Chromium** platform (Methods, "library preparation"). The
mechanics you need to understand the file formats:

- A microfluidic device co-encapsulates **one nucleus + one gel bead** in an oil droplet.
- Each bead carries millions of primers sharing a **cell barcode** (identifies the droplet)
  plus, per primer, a unique **UMI (Unique Molecular Identifier)** — a random short sequence.
- All RNA in that droplet gets tagged with that droplet's barcode; each individual mRNA
  molecule gets a distinct UMI.
- After sequencing, you bucket reads by **barcode** → that's one cell's column. Within a cell,
  you collapse reads sharing the same UMI+gene → that removes PCR-amplification duplicates and
  gives you a true molecule **count**. (This is why entries are "UMI counts" / "nUMI" — every
  figure axis in the paper says "nUMI".)

**Cell Ranger** is 10x's official software that turns raw sequencer reads into the count matrix
(aligns reads to the genome, demultiplexes barcodes, counts UMIs). Its output folder
`filtered_feature_bc_matrix/` (three files: `barcodes.tsv`, `features.tsv`, `matrix.mtx`) is
exactly what the code loads: `Read10X(pathway)` in the `Importer()` function
(`Generate_Data_and_Figures.R` line ~15, `helper_functions.R` line ~9). The `Sample.Paths`
vector (line ~54) points straight at these Cell Ranger outputs.

### B.5 Sparse matrices

Most genes are **not** detected in most cells (a typical entry is 0). A 30,000 × 88,536 dense
matrix would be huge and mostly zeros. So everything is stored as a **sparse matrix** (only
non-zero entries + their coordinates) — that's the `Matrix` package the code loads at the top
of every file, and the `.mtx` (Matrix Market) format Cell Ranger emits. As an engineer:
think CSR/CSC compressed storage. This matters later (D, E): some tools (kBET) require a
**dense** matrix and blow up on memory, which is why `harmonizing.Rmd` line ~388 subsamples to
30% before calling kBET.

### B.6 h5ad vs. Seurat objects

You'll bump into two ecosystems holding the same kind of data:

- **Seurat** (R): the object is an S4 structure bundling the count matrix, normalized data,
  metadata (per-cell annotations), dimensionality reductions, and graphs. You'll see slots like
  `@meta.data`, `@assays$RNA@data`, `@reductions[["umap"]]@cell.embeddings`.
- **Scanpy / AnnData** (Python): stores the same things in an **`.h5ad`** file (HDF5-backed
  `AnnData`: `X` for the matrix, `obs` for per-cell metadata, `var` for per-gene metadata).

This project bridges both: the public Heart Cell Atlas is distributed as `global.h5ad`. The
code converts it with `SeuratDisk::Convert("global.h5ad","h5Seurat")` then
`LoadH5Seurat(...)` (`Generate_Data_and_Figures.R` lines 41–42). Knowing both formats is
genuinely useful because tutorials split across the two languages.

---

## C. The standard scRNA-seq analysis pipeline

This is the heart of what you'll re-run. Below is each step, what it does conceptually, and
exactly where it appears in the code. The canonical Seurat order is:
**load → QC filter → normalize → find variable genes → scale → PCA → (integrate) → neighbors
→ cluster → UMAP → markers → annotate.** The compact version lives in `harmonizing2.Rmd`
lines 19–48 and `Generate_Data_and_Figures.R` lines 79–88.

### C.1 Quality control (QC) filtering

**Why:** Droplets are imperfect. Some "cells" are empty droplets (ambient RNA only), some are
dying cells, some are **doublets** (two nuclei in one droplet). You filter these out before
they corrupt clustering.

Two main per-cell metrics:

- **`nFeature_RNA`** = number of distinct genes detected in a cell. Too **low** → empty/poor
  droplet. Too **high** → likely a doublet (two cells' genes combined).
- **`percent.mito`** = fraction of counts from mitochondrial genes. In whole cells, high mito
  fraction flags dying cells (cytoplasmic RNA leaks out, mito RNA over-represented). In nuclei
  it's low by nature (see B.2).

In the code:

```r
# Importer(): drop cells with very few genes, and require gene in >=5 cells
seuratObject <- subset(x = seuratObject, subset = nFeature_RNA > 200)   # helper_functions.R ~18
CreateSeuratObject(counts = Matrix, project = id, min.cells = 5)        # ~14

# After integration, the main QC gate:
combined_filtered <- subset(combined,
  subset = percent.mito < 10 & nFeature_RNA < 2500 & nFeature_RNA > 200) # Generate_Data_and_Figures.R ~72
```

So: keep cells with 200–2500 genes and <10% mito. The lower bound removes junk; the upper
bound is a crude doublet filter. They also run **DoubletFinder / scDblFinder** (Methods;
Extended Data Fig. 2b) as a dedicated doublet detector, and they drop an entire low-quality
*cluster* (cluster 8 / "lowQC") using an outlier test (see C.7).

### C.2 Normalization (`NormalizeData`)

**Why:** Cells differ in total counts (sequencing depth, capture efficiency). A gene with 5
counts in a shallow cell may be "more expressed" than 10 counts in a deep cell. You must put
cells on a comparable scale before comparing.

Seurat's default `LogNormalize`, used everywhere here (`NormalizeData(Object)`,
`Generate_Data_and_Figures.R` line 79), does, per cell:

```
normalized = log1p( count / total_counts_in_cell * 10000 )
```

i.e. **divide by library size** (depth normalization), scale to a fixed total (10,000),
then **log-transform** (`log1p` = ln(1+x), to tame the heavy right tail and stabilize
variance). This is why every figure axis reads **"log2-transformed and normalized UMI counts."**

A detail that trips people up: to get back to *linear* mean expression for bar plots, the code
**undoes** the log with `expm1` (= exp(x) − 1) before averaging, e.g.
`mean(expm1(...@assays$RNA@data["EPHB1",]))` (`Generate_Data_and_Figures.R` line ~466).
Averaging in log-space vs. linear-space gives different numbers; they average in linear space.

### C.3 Highly variable genes (`FindVariableFeatures`, `vst`)

**Why:** Of ~25,000 genes, most are uninformative housekeeping genes expressed flat across all
cells. The biologically interesting structure lives in the genes that **vary** between cells.
Selecting the top variable genes (here **2000**) denoises and massively speeds up downstream
PCA/clustering.

```r
FindVariableFeatures(object, selection.method = "vst", nfeatures = 2000)  # helper_functions.R ~23
```

`vst` = variance-stabilizing transform: it models the mean–variance relationship (highly
expressed genes are naturally more variable) and ranks genes by *standardized* variance, so it
doesn't just pick the highest-expressed genes.

### C.4 Scaling (`ScaleData`)

**Why:** PCA is sensitive to feature scale. `ScaleData` **z-scores each gene** (subtract mean,
divide by SD) across cells so every gene contributes comparably and a few high-magnitude genes
don't dominate the principal components. (Optionally it also regresses out unwanted variation;
here it's run with defaults.) Seen at `Generate_Data_and_Figures.R` line 81 and inside the
`Importer`.

### C.5 PCA / dimensionality reduction (`RunPCA`)

**Why:** Even 2000 genes is too many noisy dimensions to cluster directly. **PCA** projects
cells into a smaller set of orthogonal axes (principal components) capturing the dominant
covariation among genes. Downstream steps (neighbors, UMAP, Harmony) all operate on the **top
N PCs**, not raw genes. Think of PCA as lossy compression that keeps the signal.

```r
Object <- RunPCA(Object)   # Generate_Data_and_Figures.R ~82
```

### C.6 Choosing the number of PCs (`ElbowPlot`)

**Why:** You must pick how many PCs to keep. Too few → lose signal; too many → re-introduce
noise. The **elbow plot** ranks PCs by variance explained; you keep PCs up to the "elbow"
where the curve flattens.

```r
ElbowPlot(seurat_object, ndims = 50)   # harmonizing.Rmd ~68
```

In practice the authors keep **15 PCs** for the main embedding (`dims = 1:15`) and **12** for
the cardiomyocyte sub-clustering (`Generate_Data_and_Figures.R` line ~139). This is a
**judgment call**, not an exact science — a fair thing to flag when reproducing.

### C.7 Batch / dataset integration (Harmony; also Seurat anchors)

**Why integration is needed:** The study merges two independently generated datasets — the
5 AS patients and the 14 healthy donors from the public Heart Cell Atlas. Different labs,
protocols, machines, and times introduce **batch effects**: systematic technical differences
that can dwarf the biological signal. If you cluster naively, cells split by *dataset* instead
of by *cell type*. Integration removes the technical axis while preserving biology, so the same
cell type from both datasets lands in the same cluster.

Two integration approaches appear:

1. **Seurat anchors** (`FindIntegrationAnchors` / `IntegrateData`,
   `Generate_Data_and_Figures.R` lines 67–68) — used to merge the **5 AS samples among
   themselves**. It finds mutual-nearest-neighbor "anchor" cell pairs across batches and uses
   them to correct expression.

2. **Harmony** (`RunHarmony(Object, "dataset")`, line 85) — used for the **big healthy-vs-AS
   integration**. Harmony works in **PCA space** (not on the expression matrix): it iteratively
   (a) soft-clusters cells, (b) computes per-cluster, per-batch correction vectors, and (c)
   shifts cells to remove the batch component — repeating until convergence
   (`plot_convergence = T`). It's fast and the corrected embedding (`reduction = "harmony"`) is
   what all downstream steps consume.

Key code consequence: after Harmony, UMAP/neighbors/clusters are built on
`reduction = "harmony"`, **not** `"pca"` (`Generate_Data_and_Figures.R` lines 86–88). The
covariate being corrected is `"dataset"` (the two-level hca / aort_sten factor).

### C.8 Neighbor graph + clustering (`FindNeighbors`, `FindClusters`, Louvain, resolution)

**Why:** To find cell types you cluster cells by transcriptomic similarity. The modern approach
is **graph-based**:

- `FindNeighbors` builds a **k-nearest-neighbor graph** in the (Harmony-corrected) PC space,
  then refines it into a **shared-nearest-neighbor (SNN)** graph (edges weighted by shared
  neighbors).
- `FindClusters` runs **community detection** (default **Louvain**) on that graph — it finds
  groups of cells more densely connected to each other than to the rest. (Louvain is the same
  modularity-optimization algorithm used on social networks.)

```r
RunUMAP(Object, reduction = "harmony", dims = 1:15) %>%
  FindNeighbors(reduction = "harmony", dims = 1:15) %>%
  FindClusters(resolution = 0.35)        # Generate_Data_and_Figures.R 86-88
```

The **`resolution`** parameter is the key knob: **higher → more, smaller clusters; lower →
fewer, broader clusters.** There is no "correct" value; you tune it until clusters map sensibly
onto known cell types. The code is not even internally consistent — you'll see `0.35` (main
object), `0.5` (in `harmonizing2.Rmd`), `0.25` (paper Methods text), and `0.3` for the CM
sub-clustering (line 141). This is normal but worth noting when reproducing: **cluster count is
resolution-dependent and somewhat arbitrary.** The result is stored in `seurat_clusters` /
`RNA_snn_res.0.35`.

### C.9 UMAP for visualization (`RunUMAP`)

**Why:** You can't eyeball 15-dimensional data. **UMAP** projects cells to 2D for plotting,
trying to keep neighbors near and structure intact. Crucial caveat: **UMAP is for visualization
only.** Distances and especially gaps between clusters in a UMAP are *not* quantitatively
meaningful; clustering is done on the graph in PC space, not on the 2D coordinates. `DimPlot`
(Fig. 1a, line 101) and `FeaturePlot` (e.g. EPHB1 in Fig. 3d, line 424) draw on the UMAP.

### C.10 Marker detection / differential expression (`FindAllMarkers`)

**Why:** Two distinct uses, both via `FindAllMarkers`:

1. **Cluster markers** — "what genes define this cluster vs. all others?" Used to figure out
   what cell type each cluster is. Example: `cm_clusters_markers <- FindAllMarkers(CM_Object)`
   for the CM subclusters (line 148).
2. **Condition DE** — "what genes differ between healthy and AS within a cell type?" The code
   sets `Idents(CM_Object) <- "dataset"` and then runs `FindAllMarkers` to compare hca vs.
   aort_sten (lines 106–107, 176–177, 454–455).

The statistical test is set explicitly:

```r
FindAllMarkers(CM_Object, test.use = "bimod", only.pos = TRUE, features = c("VEGFA","VEGFB"))
```

`test.use = "bimod"` is the **likelihood-ratio test for single-cell expression** (McDavid et
al.) that models the bimodal "is it expressed at all? + how much when expressed?" nature of
single-cell counts. (Seurat's *default* is the **Wilcoxon rank-sum** test; the paper chose
bimod for the violin-plot p-values.) Reported p-values are **Bonferroni-adjusted across all
genes** (paper figure legends). Note the heavy caveat in E.3 about what these per-cell p-values
actually mean.

### C.11 Cell-type annotation (clusters → cell types)

**Why:** Clusters are just integer IDs (0, 1, 2, …). Annotation is the manual/semi-manual step
of assigning each cluster a biological label using the markers from C.10 and C.5/A.5. This is
done explicitly by hand in the code as a relabeling of factor levels — e.g. `harmonizing.Rmd`
line ~199 and `create_reports.R` lines 5–13:

```r
cluster_order <- list(Cardiomyocytes = c(0,1,3,6,7,8,14),
                      Endothelial_cells = c(5),
                      Fibroblasts = c(4,11,12,16),
                      Myeloid = c(9),
                      Lymphoid = c(13,18),
                      Adipocytes = c(17),
                      SMC = c(10),
                      PC = c(2),
                      Neuronal = c(15))
```

So clusters 0,1,3,6,(7,8,14) → "Cardiomyocytes", cluster 5 → "Endothelial", etc. **This mapping
is a human decision** and is exactly the kind of thing to scrutinize when reproducing: note the
main figure code (line 104) uses only `c(0,1,3,6)` as the four "clean" CM clusters, while this
list folds in 7,8,14 — a discrepancy that comes from which clusters passed QC.

### C.12 Integration-quality metrics (LISI, kBET)

**Why:** After integration you must *check* that batches actually mixed (without over-mixing
and erasing real biology). Two metrics are used (`harmonizing.Rmd` lines 297–431):

- **LISI (Local Inverse Simpson's Index)** — for each cell, look at its local neighborhood and
  compute the effective number of datasets present. With two datasets, **1 = unmixed**
  (neighbors all one batch), **2 = perfectly mixed**. Paper reports per-cell and per-cluster
  LISI (Extended Data Fig. 1b–d). The code uses the `lisi` package's `compute_lisi` on the UMAP
  embedding (line 307), and even hand-derives the theoretical max via an inverse-Simpson helper
  (line 363).
- **kBET (k-nearest-neighbor Batch Effect Test)** — tests whether the batch composition of
  local neighborhoods matches the global composition (a rejection rate; lower = better mixed).
  Run per cluster (line 412). Note the engineering pain: kBET needs a **dense** matrix and
  exceeds the 2^31 entry limit, so they subsample to 30–70% (lines 388–403).

LISI is also reused for QC: the **outlier test** that drops the low-quality cluster is based on
the ratio of gene count to LISI score, flagging clusters outside Q1−1.5·IQR / Q3+1.5·IQR
(paper Methods; Extended Data Fig. 1f).

---

## D. Cell-cell communication analysis

### D.1 The concept: ligand–receptor inference

Recall A.4: cells communicate via **ligand (sender) → receptor (receiver)** pairs. If you know
(from the count matrix) that cell type A expresses a ligand and cell type B expresses its
matching receptor, you can **infer a potential communication channel** A→B. Crucially this is
*in silico prediction* from expression alone — it does **not** prove the cells actually signaled
(they may not even be adjacent, and mRNA ≠ active protein). This is why the paper backs it up
with wet-lab co-culture experiments.

### D.2 The tools: CellPhoneDB and CellChat

Both are databases of curated ligand–receptor pairs plus a statistical method to score them.

- **CellPhoneDB** (paper's primary tool, Fig. 2) — handles multi-subunit complexes. It computes,
  for each ligand–receptor pair and each pair of cell types, a mean expression score, then uses
  a **permutation test** (shuffle cell-type labels, here `--iterations=100`) to ask whether the
  observed score is higher than expected by chance → a **significant interaction**. Run from the
  shell, not R; the R code's job is just to export the inputs:

  ```r
  # Generate_Data_and_Figures.R ~239-260: export counts + cell-type labels per condition
  write.table(... seurat_obj.noLow.AS@assays$RNA@data ..., "AS/AS.counts.noLowQC.txt")
  write.table(meta.AS, "AS/AS.meta.noLow.txt")          # Cell -> celltype map
  # then in bash:
  # cellphonedb method statistical_analysis AS.meta.txt AS.counts.txt --iterations=100 ...
  ```
  Note it exports **AS and HCA separately** and runs CellPhoneDB on each condition, then
  compares — that's how "interactions in healthy vs. disease" is built.

- **CellChat** (validation, Extended Data Fig. 7) — similar idea but groups pairs into signaling
  *pathways* and quantifies both interaction **number** and **strength**. Used here to confirm
  CellPhoneDB's conclusion that cardiomyocyte communication is reduced in disease.

### D.3 "Interaction count" vs. "interaction score"

Two different quantities you'll see in Figure 2 and in the code:

- **Interaction count** — *how many* significant ligand–receptor pairs link two cell types.
  Fig. 2b–d sums these; the code reads them from `interaction_count.txt` and sums per cell type
  (`Generate_Data_and_Figures.R` lines 263–304). The headline result ("fewer interactions in
  disease, especially involving cardiomyocytes") is a count comparison.
- **Interaction score / strength** — the *magnitude* of a specific pair's predicted
  communication (CellPhoneDB's mean-expression-based score). Fig. 2e–f plots per-pair
  `Interaction Score` (e.g. the `CM.EC` and `CM.FB` columns, lines 307–344). This is where
  individual stories like EFNB2→EPHB1 surface.

A limitation the authors themselves raise (paper "Limitations"): diseased cardiomyocytes
expressed **fewer genes overall**, which can mechanically lower the interaction count. They
re-ran after removing genes uniquely expressed in healthy hearts and got the same direction —
but this is a genuine confounder to keep in mind: *fewer detected genes can masquerade as less
communication.*

---

## E. The statistics used — and a critical look

The user's instinct that "parts are weak" is well-founded. The paper actually uses **two very
different statistical regimes**, and the tension between them is the most important thing to
understand here.

### E.1 "Test normality, then pick a test"

The paper's Methods ("Statistical analysis") describe a decision tree for the **wet-lab**
experiments:

1. Test each group for normality (**Shapiro-Wilk** and/or **Kolmogorov-Smirnov** tests).
2. If "Gaussian": use **Student's t-test** (2 groups) or **one-way ANOVA + Tukey/Dunnett**
   (>2 groups).
3. If "not Gaussian": use **Wilcoxon rank-sum** (2 groups) or **Kruskal-Wallis + Dunn** (>2).

**Concept:** parametric tests (t-test, ANOVA) assume the data are approximately normally
distributed; non-parametric tests (Wilcoxon, Kruskal-Wallis) don't, at the cost of some power.

**Honest limitation:** "test normality then choose" is extremely common in biology but
statistically dubious. With tiny samples (n = 3–6, typical of the wet-lab panels — see Fig. 4),
normality tests have almost **no power**: they nearly always *fail to reject* normality simply
because there isn't enough data, so you "pass" the test and use a t-test regardless. The
pre-test also invalidates the nominal error rates of the second test. Best practice is to pick
the test from *design knowledge* a priori, not from a data-driven screen. Watch for this whenever
you see "Normal distribution was assessed using the Kolmogorov-Smirnov test" in a figure legend
(it's in nearly every one).

### E.2 The per-patient mean + t-test (the *good* part)

For the headline snRNA-seq comparisons, the figure code does something **statistically much
sounder**: it collapses all of a patient's cells into **one number per patient** (the mean
expression), then runs a t-test across **patients** (n = 14 healthy vs. n = 5 AS). Example for
EPHB1 (Fig. 3h, `Generate_Data_and_Figures.R` lines 461–482):

```r
for (i in sample_ids) {
  ind_means <- c(ind_means, mean(expm1(subset(CM_Object, subset = sample == i)@assays$RNA@data["EPHB1",])))
  ...
}
data_ind <- data.frame(ID = sample_ids, EPHB1_mean = ind_means, Condition = cond)
t.test(data_ind$EPHB1_mean ~ data_ind$Condition)   # boxplot + dotplot of per-patient means
```

The same pattern is used for VEGFA/VEGFB (Fig. 1i, lines 180–223) and the disease score
(Fig. 1c, line 131).

**Why this is the right idea:** the experimental unit is the **patient**, not the cell. Cells
within a patient are not independent samples of "the disease" — they share that patient's
genetics, comorbidities, surgery, batch, etc. Averaging to one value per patient respects this.

**But note the weakness even here:** **n = 5 vs. 14** is small; a two-sample t-test on 5 points
has very low power and is sensitive to outliers, and normality genuinely can't be assessed at
this size. So the per-patient test is *methodologically correct but underpowered* — the right
unit of analysis, with thin data.

### E.3 Pseudoreplication: why per-cell tests inflate significance

Now contrast E.2 with the violin-plot p-values (Fig. 1b,c,g,h; Fig. 3f,g) produced by
`FindAllMarkers(..., test.use = "bimod")`. Those tests treat **every individual cell/nucleus as
an independent observation** — tens of thousands of them. That is **pseudoreplication**.

**The concept:** if you have 5 patients but 17,000 cardiomyocytes, treating each cell as an
independent data point pretends you have n ≈ 17,000 when your true independent sample size is
n = 5. The standard error shrinks by √n, so **p-values become astronomically small almost
regardless of the real effect** — which is exactly why every per-cell panel in this paper reports
`P < 0.0001`. Those p-values are *not* evidence of a robust patient-level difference; they're
largely an artifact of counting non-independent cells.

The authors clearly knew this, because `helper_functions.R` contains a **cluster-aware t-test**
(`my.t.test.cluster`, lines 60–158, with the wrapper `do_cluster_t_test`, lines 36–56) adapted
from `Hmisc::t.test.cluster`. The paper Methods explicitly say: *"For a more robust P-value
calculation, we applied the cluster t-test … condition (healthy vs AS) as the group parameter
and sample IDs as the cluster parameter."*

**What the cluster t-test does:** it accounts for the fact that observations are clustered
within patients. It estimates the **intracluster correlation (rho)** and a **design effect**
that inflates the variance to reflect the *effective* (smaller) sample size:

```r
rho <- (msc - mse)/(msc + (na - 1) * mse)      # intracluster correlation (helper_functions.R ~114)
de  <- v / v.unadj                             # design effect: how much variance is inflated (~120)
```

So it sits between the two extremes: more honest than the per-cell test, using all the data but
deflating the false confidence. The local edit (lines 58–95) just adds a guard that errors out
if any cluster has only one observation — a practical robustness fix. **When reproducing, the
cluster t-test (or the per-patient means in E.2) is what you should trust; the `P < 0.0001`
per-cell violin p-values should be read with heavy skepticism.**

### E.4 Multiple testing

When you test thousands of genes at once, you'll get many "significant" results by chance alone
(at α = 0.05, ~5% of *null* genes look significant). You must correct for this. The paper uses
**Bonferroni correction** for the `FindAllMarkers` per-cell tests (figure legends:
"adjusted P values based on Bonferroni correction using all genes in the dataset").

**Concept & trade-off:** Bonferroni (multiply p by the number of tests / divide α by it) is the
most conservative correction — it controls the family-wise error rate but at the cost of power;
many single-cell pipelines instead use the less conservative **Benjamini-Hochberg FDR**. Note
also the **double-counting irony**: Bonferroni was applied *on top of* the already-inflated
pseudoreplicated p-values (E.3), so the correction is fighting an over-confidence problem it
can't fix. Multiple-testing correction does not rescue you from the wrong unit of analysis.

### E.5 Other stats you'll see

- **Grubbs' test** for outlier detection (Methods) — flags a single extreme point.
- **Linear regression / `lm()`** with R² (Methods; Extended Data Fig. 8b) — used to correlate
  EPHB1 protein level with wall thickness.
- **s.e.m. error bars** everywhere — standard error of the mean (= SD/√n), which *shrinks with
  n* and so looks tighter than SD; for n = 3–5 this can visually overstate precision. Prefer
  reasoning about SD or confidence intervals.

---

## F. Glossary, learning order, and resources

### F.1 Glossary

| Term | Meaning |
|---|---|
| **AS** | Aortic (valve) stenosis — narrowed valve causing pressure overload |
| **CM / EC / FB / PC / SMC / LC / MC / NLC** | Cardiomyocyte / Endothelial / Fibroblast / Pericyte / Smooth-muscle / Leukocyte / Monocyte / Neuronal-like cell |
| **snRNA-seq / scRNA-seq** | Single-nucleus / single-cell RNA sequencing |
| **UMI** | Unique Molecular Identifier — random tag to count distinct mRNA molecules and remove PCR duplicates |
| **Barcode** | Per-droplet DNA tag identifying which cell a read came from |
| **nUMI / nFeature_RNA** | Total UMI counts per cell / number of distinct genes detected per cell |
| **Cell Ranger** | 10x Genomics software: raw reads → count matrix |
| **Count matrix** | genes × cells integer matrix of UMI counts |
| **Sparse matrix** | Storage of a mostly-zero matrix keeping only non-zeros |
| **h5ad / AnnData / Seurat object** | Python (HDF5) / Python class / R container for the matrix + metadata |
| **Normalization (LogNormalize)** | Depth-correct + log-transform per cell |
| **HVG / variable features** | Highly variable genes selected for downstream analysis |
| **Scaling (z-score)** | Center/scale each gene before PCA |
| **PCA** | Linear dimensionality reduction; downstream steps use top PCs |
| **Elbow plot** | Diagnostic to choose how many PCs to keep |
| **Batch effect** | Technical (non-biological) variation between datasets/runs |
| **Integration / Harmony / anchors** | Removing batch effects so cells cluster by type, not dataset |
| **kNN / SNN graph** | k- / shared-nearest-neighbor graph of cells |
| **Louvain / resolution** | Community-detection clustering / its granularity knob |
| **UMAP** | 2D layout for *visualization only* |
| **Marker gene** | Gene specifically high in one cell type |
| **DE / FindAllMarkers** | Differential expression between groups |
| **bimod / Wilcoxon** | Single-cell DE statistical tests |
| **LISI / kBET** | Integration-quality metrics (batch mixing) |
| **Ligand / receptor** | Sender signal molecule / receiver surface protein |
| **CellPhoneDB / CellChat** | Ligand–receptor (cell–cell communication) inference tools |
| **Pseudoreplication** | Treating non-independent units (cells) as independent → inflated significance |
| **Intracluster correlation (rho) / design effect** | How correlated within-patient cells are / variance inflation it causes |
| **Bonferroni / FDR (BH)** | Conservative / less-conservative multiple-testing corrections |
| **TAC** | Transverse aortic constriction — mouse pressure-overload model |
| **PE** | Phenylephrine — chemical inducer of cardiomyocyte hypertrophy in vitro |
| **EPHB1 / EFNB2** | The receptor (cardiomyocyte) / ligand (endothelial) at the heart of the finding |

### F.2 Suggested learning order (first → last)

1. **Central dogma + what RNA-seq measures** (B.1) and the heart cell types + markers (A.2,
   A.5). Without this the gene names are noise.
2. **The count matrix, UMIs, barcodes, sparse matrices, Cell Ranger, Seurat/AnnData** (B.3–B.6).
   Get comfortable indexing the matrix in R.
3. **The core pipeline hands-on** (C.1–C.6, C.8–C.11): run QC → normalize → HVG → scale → PCA →
   neighbors → cluster → UMAP → markers on a *small public dataset* (the Seurat PBMC tutorial)
   before touching this paper's data.
4. **Integration** (C.7, C.12): Harmony, then LISI/kBET. This is the step that makes the
   healthy-vs-AS comparison even possible.
5. **Differential expression nuances** (C.10) and then **the statistics** (E) — especially
   pseudoreplication (E.3) and per-patient aggregation (E.2). This is where you'll form your own
   critical view.
6. **Cell-cell communication** (D): CellPhoneDB/CellChat last, since it builds on annotated,
   integrated data.
7. **Reproduce the figures** in `Generate_Data_and_Figures.R` panel by panel, checking each
   against the concepts above.

### F.3 Canonical resources

1. **OSCA — "Orchestrating Single-Cell Analysis with Bioconductor"** —
   <https://bioconductor.org/books/release/OSCA/>. The definitive free textbook of the whole
   pipeline (QC → normalization → DR → clustering → DE → annotation). Read this for *why*, not
   just *how*.
2. **Seurat tutorials** — <https://satijalab.org/seurat/articles/pbmc3k_tutorial> (the exact
   tutorial the paper Methods cite) and the **Harmony/integration** vignettes. This maps 1:1
   onto the R code you're reproducing.
3. **Scanpy tutorials** — <https://scanpy.readthedocs.io/en/stable/tutorials/> — the Python
   equivalent; useful because the public Heart Cell Atlas ships as `.h5ad`, and many newer tools
   are Python-first.
4. **Harmony paper & docs** — Korsunsky et al., *Nat. Methods* 2019; package:
   <https://portals.broadinstitute.org/harmony/>. Understand what `RunHarmony` actually does to
   the PCA embedding.
5. **CellPhoneDB** — <https://github.com/ventolab/CellphoneDB> (and Efremova et al.,
   *Nat. Protoc.* 2020) and **CellChat** — <https://github.com/jinworks/CellChat>. For the
   cell–cell communication analysis in Figure 2 / Extended Data Fig. 7.
6. **Stats / pseudoreplication in single-cell** — Squair et al., *"Confronting false discoveries
   in single-cell differential expression"* (*Nat. Commun.* 2021) makes exactly the E.3 argument
   and motivates **pseudobulk** (the per-patient aggregation in E.2). Essential for forming a
   critical view of this paper's per-cell p-values.

### F.4 One-line takeaways to carry into the reproduction

- The data is just a sparse genes × cells count matrix; everything else is cleaning, reducing,
  clustering, labeling, and comparing it.
- Cluster identities, the number of PCs, and the resolution are **human judgment calls** — note
  every place the code's choices differ from the Methods text (resolution 0.25 vs 0.35 vs 0.5;
  CM clusters `c(0,1,3,6)` vs `c(0,1,3,6,7,8,14)`).
- Trust the **per-patient** comparisons (E.2) and the **cluster t-test** (E.3); be skeptical of
  the **`P < 0.0001` per-cell violin** p-values, which are pseudoreplicated.
- The biological conclusion (EFNB2→EPHB1 crosstalk) rests less on the snRNA-seq statistics than
  on the **wet-lab functional experiments** (Fig. 4) — the sequencing generated the hypothesis;
  the cell-culture work tested it.
