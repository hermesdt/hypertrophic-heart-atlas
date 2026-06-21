#!/usr/bin/env Rscript
# Reproduce the figure-level analysis of Nicin et al. 2022 from the DEPOSITED object.
#
# This is an adaptation of the upstream reproduction/upstream/Generate_Data_and_Figures.R.
# We start from the public E-MTAB-11268 object (already integrated/clustered/annotated) and
# regenerate the panels that are computable from it. The raw->integrated steps and Figure 2
# (CellPhoneDB crosstalk, external files) are NOT reproducible from public data — see
# CLAUDE.md "Reproduction scope". Each panel is wrapped in a guard so one failure doesn't
# sink the run; per-panel status is logged.
#
# Mapping verified from the object: cell_type=="CM" == seurat_clusters %in% c(0,1,3,6).
#
# Usage:  Rscript reproduction/R/01_figures.R    (from the repo root)

suppressMessages({ library(Seurat); library(ggplot2); library(viridis) })

FIG <- "reproduction/figures"; RES <- "reproduction/results"
dir.create(FIG, showWarnings = FALSE, recursive = TRUE)
dir.create(RES, showWarnings = FALSE, recursive = TRUE)
statslog <- file.path(RES, "figure_stats.txt")
cat("Figure statistics — reproduction of Nicin et al. 2022\n",
    "generated", format(Sys.time()), "\n\n", file = statslog)
say <- function(...) cat(..., "\n", file = statslog, append = TRUE)

panel <- function(id, expr) {
  cat(sprintf("  [%s] ... ", id))
  ok <- tryCatch({ force(expr); "ok" },
                 error = function(e) paste("ERROR:", conditionMessage(e)))
  cat(ok, "\n")
}
save_plot <- function(p, file, w = 7, h = 6) ggsave(file.path(FIG, file), p, width = w, height = h, dpi = 150)

# ---- load -------------------------------------------------------------------
cat("Loading deposited object (542 MB)...\n")
obj <- UpdateSeuratObject(readRDS(
  "reproduction/data/seurat_object_hca_as_harmonized_AS_SP_nuc_refined_cells.rds"))
obj$dataset <- factor(obj$dataset, levels = c("hca", "aort_sten"))
DefaultAssay(obj) <- "RNA"
# version-robust accessor for the log-normalized data matrix
gdata <- function(o) GetAssayData(o, assay = "RNA", layer = "data")
expr1 <- function(o, g) { m <- gdata(o); if (g %in% rownames(m)) expm1(m[g, ]) else rep(NA_real_, ncol(o)) }

CM <- subset(obj, subset = cell_type == "CM")   # == clusters 0,1,3,6
cat(sprintf("Object: %d genes x %d cells | CM cells: %d\n", nrow(obj), ncol(obj), ncol(CM)))

# ============================ FIGURE 1 =======================================
panel("1a UMAP clusters", {
  Idents(obj) <- "seurat_clusters"
  save_plot(DimPlot(obj, reduction = "umap", label = TRUE) + ggtitle("Fig 1a: clusters"),
            "fig1a_umap_clusters.png")
})
panel("1a' UMAP cell_type", {
  save_plot(DimPlot(obj, reduction = "umap", group.by = "cell_type", label = TRUE) +
              ggtitle("Fig 1a: cell types"), "fig1a_umap_celltype.png")
})
panel("1b MYH6/MYH7 vln", {
  save_plot(VlnPlot(CM, features = c("MYH6", "MYH7"), group.by = "dataset"),
            "fig1b_vln_myh6_myh7.png", w = 8)
})
panel("1c CM disease score", {
  hyp <- c("NPPA","NPPB","MYH7","MYH7B","XIRP2","PFKP","CMYA5","ACTA1","TNNI3","ANKRD1")
  m <- gdata(CM)[intersect(hyp, rownames(CM)), , drop = FALSE]
  score <- colSums(m)
  CM$Disease_Score <- score
  save_plot(VlnPlot(CM, features = "Disease_Score", group.by = "dataset") + ggtitle("Fig 1c"),
            "fig1c_disease_score.png")
  tt <- t.test(score[CM$dataset == "hca"], score[CM$dataset == "aort_sten"])
  say("== Fig 1c: CM 'disease score' (sum of 10 hypertrophy genes), per-CELL t-test ==")
  say(sprintf("  hca mean=%.3f  aort_sten mean=%.3f  p=%.3e", tt$estimate[1], tt$estimate[2], tt$p.value))
  say("  NOTE: per-cell t-test treats 45k cells as independent (pseudoreplication) ->")
  say("        p-values are not trustworthy; reinterpretation track addresses this.\n")
})
panel("1g/1h marker vlns", {
  save_plot(VlnPlot(CM, features = c("ERBB4","TBX20","GATA4","ADRA1A","NLGN1","FGF12"),
                    group.by = "dataset", ncol = 3), "fig1g_vln_markers.png", w = 11, h = 7)
  save_plot(VlnPlot(CM, features = c("VEGFA","VEGFB"), group.by = "dataset"),
            "fig1h_vln_vegf.png", w = 8)
})

# Per-PATIENT means + t-test (the statistically sound comparison) — Fig 1i, reused for EPHB1
per_patient_test <- function(obj_sub, gene, fig_label, file) {
  ids <- levels(factor(obj_sub$sample))
  e   <- expr1(obj_sub, gene)
  df  <- do.call(rbind, lapply(ids, function(s) {
    sel <- obj_sub$sample == s
    data.frame(ID = s, mean = mean(e[sel]),
               Condition = as.character(obj_sub$dataset[sel][1]))
  }))
  df$Condition <- factor(df$Condition, levels = c("hca", "aort_sten"))
  p <- ggplot(df, aes(Condition, mean, fill = Condition)) +
    geom_boxplot(outlier.shape = NA) + geom_dotplot(binaxis = "y", stackdir = "center") +
    scale_fill_manual(values = c("lightblue", "coral2")) + theme_classic() +
    labs(x = "", y = sprintf("Mean %s / patient", gene), title = fig_label)
  save_plot(p, file, w = 5, h = 6)
  tt <- t.test(mean ~ Condition, data = df)
  say(sprintf("== %s: %s mean expression per patient, t-test (n_hca=%d, n_AS=%d) ==",
              fig_label, gene, sum(df$Condition=="hca"), sum(df$Condition=="aort_sten")))
  say(sprintf("  hca mean=%.4f  aort_sten mean=%.4f  p=%.4f  (sound: patient-level, not per-cell)\n",
              tt$estimate[1], tt$estimate[2], tt$p.value))
}
panel("1i VEGFA per-patient", per_patient_test(CM, "VEGFA", "Fig 1i (VEGFA)", "fig1i_vegfa_per_patient.png"))
panel("1i VEGFB per-patient", per_patient_test(CM, "VEGFB", "Fig 1i (VEGFB)", "fig1i_vegfb_per_patient.png"))

# ============================ FIGURE 3 (Eph receptors) =======================
EPHs <- c("EPHA1","EPHA2","EPHA3","EPHA4","EPHA5","EPHA6","EPHA7","EPHA8","EPHA10",
          "EPHB1","EPHB2","EPHB3","EPHB4","EPHB6")
EPHs <- intersect(EPHs, rownames(CM))
panel("3a EPH mean barplot (CM)", {
  means <- sapply(EPHs, function(g) mean(expr1(CM, g)))
  df <- data.frame(Gene = names(means), Mean = means)
  save_plot(ggplot(df, aes(reorder(Gene, Mean), Mean)) +
              geom_col(fill = viridis_pal()(length(means))) + coord_flip() +
              theme_classic() + labs(x = NULL, title = "Fig 3a: EPH receptors in CM"),
            "fig3a_eph_means.png")
})
panel("3b EPH heatmap", {
  CMs <- ScaleData(CM, features = EPHs, verbose = FALSE)
  save_plot(DoHeatmap(CMs, features = EPHs, group.by = "dataset") +
              ggtitle("Fig 3b: EPH receptors, healthy vs AS"), "fig3b_eph_heatmap.png", w = 9)
})
panel("3c EPH diff (AS-healthy)", {
  mh <- sapply(EPHs, function(g) mean(expr1(subset(CM, subset = dataset=="hca"), g)))
  ma <- sapply(EPHs, function(g) mean(expr1(subset(CM, subset = dataset=="aort_sten"), g)))
  df <- data.frame(Gene = EPHs, Diff = ma - mh)
  save_plot(ggplot(df, aes(reorder(Gene, -Diff), Diff)) +
              geom_col(fill = "darkred") + coord_flip() + theme_classic() +
              labs(x = NULL, y = "AS - healthy mean", title = "Fig 3c"), "fig3c_eph_diff.png")
})
panel("3d EPHB1 featureplot", {
  save_plot(FeaturePlot(obj, features = "EPHB1", order = TRUE) + ggtitle("Fig 3d"),
            "fig3d_ephb1_featureplot.png")
})
panel("3e EPHB1 by cell type", {
  grp <- list(CM=c(0,1,3,6), EC=c(5), FB=c(4,11,12,16), SMC=c(10), PC=c(2),
              MC=c(9), LC=c(13,18), NLC=c(15))
  means <- sapply(names(grp), function(k)
    mean(expr1(subset(obj, subset = seurat_clusters %in% grp[[k]]), "EPHB1")))
  df <- data.frame(Celltype = names(means), Mean = means)
  save_plot(ggplot(df, aes(reorder(Celltype, Mean), Mean)) +
              geom_col(fill = viridis_pal()(length(means))) + theme_classic() +
              labs(x = NULL, title = "Fig 3e: EPHB1 by cell type"), "fig3e_ephb1_celltype.png")
})
panel("3f EPHB1 vln (dataset)", {
  save_plot(VlnPlot(CM, features = "EPHB1", group.by = "dataset") + ggtitle("Fig 3f"),
            "fig3f_ephb1_vln_dataset.png")
})
panel("3g EPHB1 vln (sample)", {
  save_plot(VlnPlot(CM, features = "EPHB1", group.by = "sample") + ggtitle("Fig 3g") +
              theme(axis.text.x = element_text(angle = 90)), "fig3g_ephb1_vln_sample.png", w = 9)
})
panel("3h EPHB1 per-patient", per_patient_test(CM, "EPHB1", "Fig 3h (EPHB1)", "fig3h_ephb1_per_patient.png"))

# ============================ FIGURE 4 (ephrin-B2) ===========================
panel("4a EFNB2 featureplot", {
  save_plot(FeaturePlot(obj, features = "EFNB2", order = TRUE) + ggtitle("Fig 4a"),
            "fig4a_efnb2_featureplot.png")
})
panel("4b EFNB2 by cell type", {
  grp <- list(CM=c(0,1,3,6), EC=c(5), FB=c(4,11,12,16), SMC=c(10), PC=c(2),
              MC=c(9), LC=c(13,18), NLC=c(15))
  means <- sapply(names(grp), function(k)
    mean(expr1(subset(obj, subset = seurat_clusters %in% grp[[k]]), "EFNB2")))
  df <- data.frame(Celltype = names(means), Mean = means)
  save_plot(ggplot(df, aes(reorder(Celltype, Mean), Mean)) +
              geom_col(fill = viridis_pal()(length(means))) + theme_classic() +
              labs(x = NULL, title = "Fig 4b: EFNB2 by cell type"), "fig4b_efnb2_celltype.png")
})

cat("\nFigure 2 (CellPhoneDB crosstalk) SKIPPED: depends on external intermediate files\n",
    "not in the public deposit. Regenerate by running CellPhoneDB/CellChat on the object.\n")
cat("\nDone. PNGs ->", FIG, "| stats ->", statslog, "\n")
