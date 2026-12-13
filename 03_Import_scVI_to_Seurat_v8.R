# [2026-11-15] v8: legge l'oggetto di Step0 v8 (PBMC_cleaned_v8.rds) e l'h5ad di Step2 v8; salva PBMC_after_scVI_v8.rds.
#              La cartella del progetto si puo' cambiare con la variabile d'ambiente PBMC_BASE. Nessun'altra modifica.
# ==============================================================================
# STEP 3 — Reimporta scVI in Seurat e verifica integrazione
# Esegui in R dopo Step2_scVI_integration_v8.py
# ==============================================================================

Sys.setenv(RETICULATE_PYTHON =
  "/opt/homebrew/Caskroom/miniforge/base/envs/env_scvi/bin/python")

library(Seurat)
library(reticulate)
library(dplyr)
library(ggplot2)
library(RANN)

GLOBAL_SEED <- 2024
out_base_abs <- paste0(path.expand(Sys.getenv("PBMC_BASE", ".")), "/")
out_base     <- out_base_abs   # prima non era definito in questo script: stessa cartella di progetto

# ---- 3.1 Carica oggetto Seurat originale (pre-integrazione) ----
message("Caricamento oggetto Seurat...")
pbmc <- readRDS(paste0(out_base, "03_Data_objects/1_merge_QC/PBMC_cleaned_v8.rds"))
# v8: la coorte e' una sola (GSE244515); la covariata tecnica e' "Batch" (definita in Step0 v8)
if (!"Batch" %in% colnames(pbmc@meta.data)) stop("Colonna Batch assente: l'oggetto non viene da Step0 v8")
DefaultAssay(pbmc) <- "RNA"
pbmc <- JoinLayers(pbmc)

# ---- 3.2 Leggi h5ad con Python tramite reticulate ----
message("Lettura h5ad da Python...")
sc    <- import("scanpy")
adata <- sc$read_h5ad(paste0(out_base_abs, "03_Data_objects/3_scVI/PBMC_after_scVI_v8.h5ad"))

# ---- 3.3 Estrai rappresentazione latente, UMAP e cluster ----
scvi_emb  <- as.matrix(adata$obsm[["X_scVI"]])
umap_emb  <- as.matrix(adata$obsm[["X_umap"]])
cell_names <- rownames(adata$obs)

rownames(scvi_emb) <- cell_names
rownames(umap_emb) <- cell_names
colnames(umap_emb) <- c("UMAP_1", "UMAP_2")

# ---- 3.4 Allinea cellule tra AnnData e Seurat ----
# Le cellule potrebbero avere nomi leggermente diversi tra i due oggetti
# (SeuratDisk a volte modifica i separatori). Allinea per intersezione.
common_cells <- intersect(Cells(pbmc), cell_names)
message(sprintf(
  "Cellule comuni Seurat ↔ AnnData: %d / %d Seurat, %d AnnData",
  length(common_cells), ncol(pbmc), length(cell_names)
))

if (length(common_cells) < ncol(pbmc) * 0.95) {
  warning("Meno del 95% delle cellule si allinea — controlla i nomi delle cellule")
  message("Primi 3 nomi Seurat: ", paste(head(Cells(pbmc), 3), collapse=", "))
  message("Primi 3 nomi AnnData: ", paste(head(cell_names, 3), collapse=", "))
}

# Subset ai comuni
pbmc          <- pbmc[, common_cells]
scvi_emb      <- scvi_emb[common_cells, ]
umap_emb      <- umap_emb[common_cells, ]
leiden_labels <- as.character(adata$obs[["leiden"]])[match(common_cells, cell_names)]

# ---- 3.5 Aggiungi riduzioni dimensionali a Seurat ----
pbmc[["scvi"]] <- CreateDimReducObject(
  embeddings = scvi_emb,
  key        = "scVI_",
  assay      = "RNA"
)

pbmc[["umap"]] <- CreateDimReducObject(
  embeddings = umap_emb,
  key        = "UMAP_",
  assay      = "RNA"
)

# Aggiungi cluster Leiden come identità principale
pbmc$leiden_scvi <- leiden_labels
pbmc$seurat_clusters <- factor(leiden_labels,
  levels = as.character(sort(as.integer(unique(leiden_labels)))))
Idents(pbmc) <- "leiden_scvi"

message(sprintf("Cluster Leiden: %d", length(unique(leiden_labels))))

# ---- 3.6 Calcolo iLISI per verifica ----
message("Calcolo iLISI...")

compute_lisi_r <- function(embeddings, labels, k = 90) {
  nn <- RANN::nn2(embeddings, k = k + 1)$nn.idx[, -1]
  sapply(seq_len(nrow(embeddings)), function(i) {
    f <- table(labels[nn[i, ]]) / k
    1 / sum(f^2)
  })
}

set.seed(GLOBAL_SEED)
idx_s     <- sample(ncol(pbmc), min(30000, ncol(pbmc)))
lisi_vals <- compute_lisi_r(scvi_emb[idx_s, ], pbmc$Batch[idx_s], k = 90)

message(sprintf(
  "iLISI (spazio scVI): media = %.3f | mediana = %.3f",
  mean(lisi_vals), median(lisi_vals)
))
message("Soglia accettabile: > 1.5")

# Aggiunge iLISI per cella (NA per le non campionate)
lisi_per_cell <- rep(NA_real_, ncol(pbmc))
lisi_per_cell[idx_s] <- lisi_vals
pbmc$iLISI <- lisi_per_cell

# ---- 3.7 Figure di verifica ----
MyTheme <- theme(
  panel.background = element_rect(fill = "white"),
  panel.border     = element_rect(colour = "black", fill = NA, linewidth = 0.5),
  panel.grid       = element_blank(),
  text             = element_text(family = "Helvetica")
)

# UMAP per coorte — DEVE essere mescolato
p1 <- DimPlot(pbmc,
  group.by = "Batch",
  cols     = c("Batch1" = "#D95F02", "Batch2" = "#7570B3"),
  pt.size  = 0.05, shuffle = TRUE, raster = FALSE) +
  ggtitle("scVI: distribuzione per lotto tecnico") +
  MyTheme

# UMAP per condizione
p2 <- DimPlot(pbmc,
  group.by = "Condition",
  cols     = c("Healthy" = "#C7E9B4", "Periodontitis" = "#8C5383"),
  pt.size  = 0.05, shuffle = TRUE, raster = FALSE) +
  ggtitle("scVI: Condizione") +
  MyTheme

# UMAP per sesso
p3 <- DimPlot(pbmc,
  group.by = "Sex",
  cols     = c("F" = "#F88B9D", "M" = "#8ECEFD"),
  pt.size  = 0.05, shuffle = TRUE, raster = FALSE) +
  ggtitle("scVI: Sesso") +
  MyTheme

# UMAP iLISI score (qualità integrazione)
p4 <- FeaturePlot(pbmc,
  features = "iLISI",
  pt.size  = 0.05, order = TRUE) +
  scale_color_viridis_c(limits = c(1, 2), oob = scales::squish,
                        name = "iLISI") +
  ggtitle("scVI: iLISI (qualità integrazione)") +
  MyTheme

library(patchwork)
p_check <- (p1 | p2) / (p3 | p4)
print(p_check)

# Salva figure di verifica
results_dir <- paste0(out_base, "04_Results_v8/")
dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)
ggsave(paste0(results_dir, "QC_scVI_integration_check_v8.pdf"),
       p_check, width = 16, height = 14)

# ---- 3.8 Salva oggetto Seurat con scVI ----
saveRDS(pbmc, paste0(out_base, "03_Data_objects/3_scVI/PBMC_after_scVI_v8.rds"))

message("=================================================")
message("STEP 3 COMPLETATO")
message(sprintf("iLISI finale: %.3f", mean(lisi_vals, na.rm = TRUE)))
if (mean(lisi_vals, na.rm = TRUE) > 1.5) {
  message("INTEGRAZIONE OK — procedi con Step4_Downstream_Pipeline.R")
} else {
  message("INTEGRAZIONE INSUFFICIENTE — esegui Step3b_Harmony_aggressive.R")
}
message("=================================================")

# ==============================================================================
# 3.9 [16 nov 2026] CONTROLLO LEGGERO DELL'INTEGRAZIONE (file piccoli, leggibili anche da Drive)
#     Si puo' eseguire da solo, con l'oggetto 'pbmc' gia' in memoria (selezionare da qui alla fine).
#     Scrive in 04_Results_v8/QC_scVI_v8/:
#       UMAP_by_Sample/Batch/Sex/Condition/Cluster_v8.png   (60.000 cellule a caso, PNG leggeri)
#       UMAP_markers_v8.png                                 (marcatori canonici)
#       Cluster_composition_v8.csv   per cluster: cellule, donatori, quota del donatore piu' presente,
#                                    quota per lotto/sesso/condizione, geni e % MT mediani
#       Cluster_by_sample_counts_v8.csv
#       Cluster_marker_expression_v8.csv  logCPM medio dei marcatori per cluster (pseudobulk del cluster)
# ==============================================================================
local({
  qc_dir <- paste0(out_base, "04_Results_v8/QC_scVI_v8/")
  dir.create(qc_dir, showWarnings = FALSE, recursive = TRUE)
  md <- pbmc@meta.data
  um <- Embeddings(pbmc, "umap")
  cl <- if ("leiden_scvi" %in% colnames(md)) as.character(md$leiden_scvi) else as.character(Idents(pbmc))
  cl <- factor(cl, levels = as.character(sort(as.integer(unique(cl)))))
  set.seed(2024); sub <- sample(nrow(md), min(60000, nrow(md)))
  df <- data.frame(UMAP_1 = um[sub, 1], UMAP_2 = um[sub, 2], md[sub, intersect(c("SampleID", "Batch", "Sex", "Condition", "Disease"), colnames(md))],
                   cluster = cl[sub], check.names = FALSE)
  base_th <- theme_void() + theme(plot.title = element_text(face = "bold", hjust = .5), legend.position = "right")
  draw <- function(col, pal = NULL, title = col, legend = TRUE) {
    p <- ggplot(df[sample(nrow(df)), ], aes(UMAP_1, UMAP_2, colour = .data[[col]])) + geom_point(size = .15, alpha = .5) +
      guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1), ncol = if (col == "SampleID") 2 else 1)) +
      labs(title = title, colour = NULL) + base_th
    if (!is.null(pal)) p <- p + scale_colour_manual(values = pal)
    if (!legend) p <- p + theme(legend.position = "none")
    p }
  ggsave(paste0(qc_dir, "UMAP_by_Sample_v8.png"), draw("SampleID", title = sprintf("scVI UMAP by sample (%d donors)", length(unique(md$SampleID)))), width = 10, height = 7, dpi = 110)
  ggsave(paste0(qc_dir, "UMAP_by_Batch_v8.png"), draw("Batch", c(Batch1 = "#D95F02", Batch2 = "#7570B3"), "by alignment batch"), width = 8, height = 6.5, dpi = 110)
  ggsave(paste0(qc_dir, "UMAP_by_Sex_v8.png"), draw("Sex", c(F = "#F88B9D", M = "#8ECEFD"), "by sex"), width = 8, height = 6.5, dpi = 110)
  ggsave(paste0(qc_dir, "UMAP_by_Condition_v8.png"), draw("Condition", c(Healthy = "#C7E9B4", Periodontitis = "#8C5383"), "by condition"), width = 8, height = 6.5, dpi = 110)
  lab <- aggregate(cbind(UMAP_1, UMAP_2) ~ cluster, df, median)
  ggsave(paste0(qc_dir, "UMAP_by_Cluster_v8.png"), draw("cluster", title = "Leiden clusters (scVI)", legend = FALSE) +
           geom_label(data = lab, aes(UMAP_1, UMAP_2, label = cluster), inherit.aes = FALSE, size = 3.5), width = 8, height = 7, dpi = 110)

  # espressione dei marcatori: conteggi grezzi -> logCPM per cellula (solo per le figure) e pseudobulk per cluster
  markers <- c("CD3E","CD4","CD8A","CCR7","SELL","IL7R","GZMK","GZMB","NKG7","GNLY","KLRF1","FCGR3A","CD14","LYZ","S100A8","MS4A1","CD79A",
               "JCHAIN","FCER1A","CD1C","CLEC10A","LILRA4","PPBP","PF4","HBB","MKI67","TRDC","SLC4A10","FOXP3","XIST","RPS4Y1")
  cnt <- LayerData(pbmc, assay = "RNA", layer = "counts")
  markers <- intersect(markers, rownames(cnt))
  lib <- Matrix::colSums(cnt)
  fm <- c("CD3E","CD8A","CCR7","GZMB","NKG7","FCGR3A","CD14","MS4A1","JCHAIN","FCER1A","LILRA4","PPBP","HBB","MKI67","TRDC","SLC4A10")
  fm <- intersect(fm, markers)
  e <- log1p(t(as.matrix(cnt[fm, sub, drop = FALSE])) / lib[sub] * 1e4)
  long <- do.call(rbind, lapply(fm, function(g) data.frame(UMAP_1 = df$UMAP_1, UMAP_2 = df$UMAP_2, gene = g, expr = e[, g])))
  long$gene <- factor(long$gene, fm); long <- long[order(long$expr), ]
  pm <- ggplot(long, aes(UMAP_1, UMAP_2, colour = expr)) + geom_point(size = .05) + facet_wrap(~ gene, ncol = 4) +
    scale_colour_gradient(low = "grey88", high = "#8C510A", name = "log norm") + theme_void() + theme(strip.text = element_text(face = "bold"))
  ggsave(paste0(qc_dir, "UMAP_markers_v8.png"), pm, width = 12, height = 12, dpi = 100)

  G <- Matrix::fac2sparse(cl)                                    # cluster x cellule
  pb <- as.matrix(G %*% Matrix::t(cnt[markers, , drop = FALSE]))  # cluster x geni (somma conteggi)
  pb_lib <- as.numeric(G %*% lib)
  write.csv(data.frame(cluster = rownames(pb), round(log2(pb / pb_lib * 1e6 + 1), 2), check.names = FALSE),
            paste0(qc_dir, "Cluster_marker_expression_v8.csv"), row.names = FALSE)

  tab <- table(cl, md$SampleID)
  write.csv(as.data.frame.matrix(tab), paste0(qc_dir, "Cluster_by_sample_counts_v8.csv"))
  frac <- prop.table(tab, 1)
  pick <- function(v, lev) as.numeric(prop.table(table(cl, factor(v, levels = lev)), 1)[, lev[1]])
  nfeat <- if ("nFeature_RNA" %in% colnames(md)) tapply(md$nFeature_RNA, cl, median) else NA
  pmt <- if ("percent.mt" %in% colnames(md)) tapply(md$percent.mt, cl, median) else NA
  comp <- data.frame(cluster = levels(cl), n_cells = as.integer(table(cl)),
                     n_donors_ge1pct = as.integer(rowSums(frac >= .01)),
                     top_donor = colnames(frac)[apply(frac, 1, which.max)], top_donor_share = round(apply(frac, 1, max), 3),
                     share_Batch1 = round(pick(md$Batch, c("Batch1", "Batch2")), 3),
                     share_F = round(pick(md$Sex, c("F", "M")), 3),
                     share_Healthy = round(pick(md$Condition, c("Healthy", "Periodontitis")), 3),
                     median_genes = as.numeric(nfeat), median_pct_mt = round(as.numeric(pmt), 2))
  ref <- c(share_Batch1 = mean(md$Batch == "Batch1"), share_F = mean(md$Sex == "F"), share_Healthy = mean(md$Condition == "Healthy"))
  comp <- rbind(comp, data.frame(cluster = "TUTTE", n_cells = nrow(md), n_donors_ge1pct = length(unique(md$SampleID)), top_donor = NA,
                                 top_donor_share = round(max(prop.table(table(md$SampleID))), 3), share_Batch1 = round(ref[1], 3),
                                 share_F = round(ref[2], 3), share_Healthy = round(ref[3], 3),
                                 median_genes = if ("nFeature_RNA" %in% colnames(md)) median(md$nFeature_RNA) else NA,
                                 median_pct_mt = if ("percent.mt" %in% colnames(md)) round(median(md$percent.mt), 2) else NA))
  write.csv(comp, paste0(qc_dir, "Cluster_composition_v8.csv"), row.names = FALSE)
  message("Controllo leggero dell'integrazione salvato in: ", qc_dir)
  print(comp, row.names = FALSE)
})
