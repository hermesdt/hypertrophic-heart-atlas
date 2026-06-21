#!/usr/bin/env Rscript
# Inspect the deposited Seurat object so we know its actual structure before
# writing figure code (cluster IDs / cell_type labels / reductions / assay layout).
# Run from repo root:  Rscript reproduction/R/00_inspect_object.R
suppressMessages({ library(Seurat); library(SeuratObject) })

rds <- "reproduction/data/seurat_object_hca_as_harmonized_AS_SP_nuc_refined_cells.rds"
cat("Loading", rds, "...\n")
obj <- readRDS(rds)
obj <- UpdateSeuratObject(obj)   # v4 -> current SeuratObject if needed

cat("\n== class / dims ==\n");   print(class(obj)); print(dim(obj))
cat("\n== assays ==\n");         print(Assays(obj)); print(DefaultAssay(obj))
cat("\n== reductions ==\n");     print(Reductions(obj))
cat("\n== meta.data columns ==\n"); print(colnames(obj[[]]))
cat("\n== head(meta.data) ==\n"); print(utils::head(obj[[]], 3))

show_levels <- function(col) {
  if (col %in% colnames(obj[[]])) {
    cat("\n== table(", col, ") ==\n", sep = "")
    print(table(obj[[col]][, 1], useNA = "ifany"))
  }
}
for (c in c("dataset", "cell_type", "seurat_clusters", "RNA_snn_res.0.35",
            "orig.ident", "sample", "region")) show_levels(c)

# cross-tab cell_type x dataset (the core healthy-vs-AS comparison)
if (all(c("cell_type", "dataset") %in% colnames(obj[[]])))
  { cat("\n== cell_type x dataset ==\n"); print(table(obj$cell_type, obj$dataset)) }

# confirm key genes used by the figures are present
genes <- c("MYH6","MYH7","NPPA","NPPB","VEGFA","VEGFB","EPHB1","EFNB2")
cat("\n== key genes present in RNA ==\n")
print(genes %in% rownames(obj[["RNA"]]))
cat("\nDone.\n")
