# ==============================================================================
# v8 (15 nov 2026) - modifiche rispetto alla v7. NON ancora eseguito sui dati reali.
#   [V8-1] Input: PBMC_after_scVI_v8.rds (Step0-Step3 v8): 25 donatori unici di GSE244515, geni con
#          simboli gia' unificati. Output in 04_Results_v8 (i risultati in 04_Results derivano
#          dall'oggetto precedente, non valido).
#   [V8-2] La covariata tecnica non e' piu' la coorte (ne esiste una sola: gli 8 campioni di GSE174609
#          erano copie) ma il lotto di allineamento "Batch" (Batch1/Batch2), definito in Step0 v8.
#          In tutto lo script la variabile Batch e' stata sostituita con Batch. I nomi dei file di
#          output sono rimasti quelli della v7 (es. ..._CohortAdj_v7.csv) per non rompere Step8b/8c:
#          dove il nome dice "Batch" si intende ora il lotto.
#   [V8-3] Sez. 2b: i nomi di gene duplicati vengono SOMMATI. La v7 teneva solo la riga con il totale
#          piu' alto e cosi' scartava i conteggi di una coorte. Con l'input v8 la sezione non ha
#          nulla da fare e viene saltata.
#   [V8-4] Sez. 7C (modello con l'eta', solo "Coorte A"): non piu' eseguibile. L'eta' e' nota per 6 dei
#          25 donatori, nessuno dei quali e' una donna con parodontite: l'interazione non e' stimabile.
#          Il file di output viene scritto vuoto per compatibilita' con Step8b.
#   [V8-5] Eta': i valori noti sono riassegnati agli ID di GSE244515 (stessi donatori).
# ==============================================================================
# ==============================================================================
# STEP 4 — Downstream Analysis Pipeline v6.0
# PBMC scRNA-seq: Sexual Dimorphism in Periodontitis
# Target journal: Cell Reports Medicine
#
# CORREZIONI v6.0 rispetto a v5.0:
#   [FIX-1] MAST Sez.9: aggiunto latent.vars = "Batch" in tutti i FindMarkers
#           → rimuove il confounding Coorte x Sesso (Healthy_M = 86% PRJNA1023400)
#   [FIX-2] MAST Sez.13: aggiunto latent.vars = "Batch" nel within-sex DE
#   [FIX-3] Composizione Sez.5: stacked bar ora batch-balanced
#           (media coorte → media gruppo, non pooling grezzo)
#   [FIX-4] LME Sez.11: aggiunto Batch come effetto fisso
#           Score ~ Sex * Condition + Batch + (1 | SampleID)
#   [FIX-5] Pseudobulk PCA Sez.6: facet per Batch già presente — OK
#   [FIX-6] Stacked bar Sez.5 ora usa prop media per campione, non cellule raw
#
# NOTA METODOLOGICA SUL BATCH:
#   Il dataset presenta confounding strutturale Coorte x Sesso:
#     - Healthy_M: 86% PRJNA1023400 | Healthy_F: 77% PRJNA730788
#   scVI corregge nel latente 30D (iLISI=1.776) ma non elimina il confounding
#   nelle comparazioni dirette. La soluzione è includere Batch come covariata
#   in OGNI modello statistico che confronta i sessi.
#
# STRUTTURA:
#   Sez.0  — Setup
#   Sez.1  — Tema/Palette
#   Sez.2  — Caricamento + metadati
#   Sez.2b — Gene name unification
#   Sez.3  — Annotazione SingleR
#   Sez.4  — QC batch
#   Sez.5  — Composizione cellulare (Propeller + batch-balanced bar)
#   Sez.6  — Pseudobulk PCA
#   Sez.7  — edgeR pseudobulk (3 modelli)
#   Sez.8  — GSEA
#   Sez.9  — MAST cell-type specific [FIX-1]
#   Sez.10 — GSEA per tipo cellulare
#   Sez.11 — Immunosenescenza [FIX-4]
#   Sez.12 — CellChat
#   Sez.13 — Within-sex DE [FIX-2]
#   Sez.14 — Salvataggio finale
# ==============================================================================


# ==============================================================================
# CORREZIONI v7.0 (Revisore 2, Cell Reports Medicine) rispetto a v6.0:
#   [R2-A] Sez.9 : stato cromosomico assegnato GENOME-WIDE via org.Hs.eg.db
#                  (SYMBOL->CHR), sostituendo la shortlist hard-coded che
#                  sottostimava i geni X-linked -> frazione autosomica corretta
#                  ed esportata in Autosomal_Fraction_SexDEG_v7.csv
#   [R2-B] Sez.9/13: aggiunta colonna FDR (Benjamini-Hochberg per analisi) sul
#                  p-value grezzo; le soglie di significativita' e gli assi dei
#                  volcano usano ora FDR (coerente col testo del manoscritto).
#                  p_val_adj (Bonferroni, default Seurat) e' mantenuto per
#                  trasparenza.
#   [R2-C] Sez.5 : aggiunta abbondanza differenziale COHORT-ADJUSTED come
#                  analisi di sensibilita' (getTransformedProps + propeller.ttest
#                  con design ~ Sex + Batch).
#   [R2-D] Sez.7 : sommario consolidato dei geni di interazione (FDR<0.05) per i
#                  tre modelli pseudobulk -> Pseudobulk_Interaction_Summary_v7.csv
#                  (il test formale ERA gia' calcolato: ora e' riportabile).
#   [R2-E] Sez.12: stabilita' delle vie CellChat sesso-esclusive su piu' seed
#                  (RUN_CELLCHAT_STABILITY) -> CellChat_Exclusivity_Stability_v7.csv
# ==============================================================================


# ==============================================================================
# SEZ. 0: LIBRERIE E SETUP GLOBALE
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(tidyverse)
  library(scCustomize)
  library(SingleR)
  library(celldex)
  library(edgeR)
  library(speckle)
  library(limma)
  library(clusterProfiler)
  library(msigdbr)
  library(EnhancedVolcano)
  library(ComplexHeatmap)
  library(CellChat)
  library(patchwork)
  library(org.Hs.eg.db)
  library(ggrepel)
  library(rstatix)
  library(ggpubr)
  library(tidytext)
  library(circlize)
  library(lme4)
  library(lmerTest)
  library(readxl)
  library(AnnotationDbi)
})

# Namespace espliciti — previene conflitti con BiocGenerics, SingleR, MASS
select  <- dplyr::select
filter  <- dplyr::filter
rename  <- dplyr::rename
mutate  <- dplyr::mutate
count   <- dplyr::count
arrange <- dplyr::arrange

# Risolve conflitto namespace SeuratObject vs alabaster.base
if ("alabaster.base" %in% loadedNamespaces()) {
  try(unloadNamespace("alabaster.base"), silent = TRUE)
}

GLOBAL_SEED <- 2024
set.seed(GLOBAL_SEED)

options(future.globals.maxSize = 100 * 1024^3)

RDS_PATH  <- "./03_Data_objects/3_scVI/PBMC_after_scVI_v8.rds"
META_PATH <- "./01_Metadata/sample_sheet.xlsx"
OUT_DIR   <- "./04_Results_v8"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

save_fig <- function(plot_obj, filename, w = 12, h = 9, dpi = 300) {
  ggsave(file.path(OUT_DIR, paste0(filename, ".pdf")),
         plot = plot_obj, width = w, height = h, units = "in")
  ggsave(file.path(OUT_DIR, paste0(filename, ".tiff")),
         plot = plot_obj, width = w, height = h, units = "in",
         dpi = dpi, compression = "lzw")
  invisible(plot_obj)
}


# ==============================================================================
# SEZ. 1: TEMA GRAFICO E PALETTE
# ==============================================================================

MyTheme <- theme(
  panel.background  = element_rect(fill = "white", colour = NA),
  panel.border      = element_rect(colour = "black", fill = NA, linewidth = 0.5),
  text              = element_text(family = "Helvetica"),
  axis.text         = element_text(colour = "black", size = 10),
  axis.title        = element_text(colour = "black", face = "bold"),
  panel.grid        = element_blank(),
  legend.key        = element_blank(),
  legend.background = element_blank(),
  strip.background  = element_rect(fill = NA, colour = NA),
  strip.text        = element_text(face = "bold", size = 11)
)

ComboCols <- c(
  "Healthy_M"       = "#A6CEE3",
  "Healthy_F"       = "#FB9A99",
  "Periodontitis_M" = "#1F78B4",
  "Periodontitis_F" = "#E31A1C"
)
SexCols  <- c("F" = "#F88B9D", "M" = "#8ECEFD")
CondCols <- c("Healthy" = "#0B4F4F", "Periodontitis" = "#8B1C2E")
CohortCols <- c("Batch1" = "#D95F02", "Batch2" = "#7570B3")   # [V8-2] lotti di allineamento


# ==============================================================================
# SEZ. 2: CARICAMENTO E ARRICCHIMENTO METADATI
# ==============================================================================

message("--- Sezione 2: Caricamento dati e metadati ---")

merged_seurat <- readRDS(RDS_PATH)

meta_raw <- read_excel(META_PATH) |>
  as.data.frame() |>
  mutate(Condition = gsub("healthy", "Healthy", Condition))

# [V8-2] il lotto tecnico arriva dall'oggetto (Step0 v8), non dai metadati Excel
if (!"Batch" %in% colnames(merged_seurat@meta.data)) stop("Colonna Batch assente: l'oggetto non viene da Step0-Step3 v8")

# [V8-9] eta' di tutti i donatori da 01_Metadata/Metadata_campioni_v8.csv (file clinico di Lee, gen. 2024).
#        La tabella scritta a mano che c'era qui aveva GSM7818497 e GSM7818498 scambiati (40 e 45 invece di 45 e 40).
META_V8 <- file.path(dirname(path.expand(META_PATH)), "Metadata_campioni_v8.csv")
if (!file.exists(META_V8)) stop("File non trovato: ", META_V8, " (serve per l'eta' dei donatori)")
age_lookup <- read.csv(META_V8)[, c("Geo_accession", "Age")]

sample_lookup <- meta_raw |>
  select(Geo_accession, Disease) |>
  mutate(Disease = if_else(is.na(Disease) | Disease == "", "None", Disease)) |>
  left_join(age_lookup, by = "Geo_accession")

missing_gsm <- setdiff(unique(merged_seurat$SampleID), sample_lookup$Geo_accession)
if (length(missing_gsm) > 0) {
  stop("GSM non trovati nel metadata: ", paste(missing_gsm, collapse = ", "))
}

make_cell_vec <- function(lookup_col, na_val = NA_character_) {
  vec      <- setNames(lookup_col, sample_lookup$Geo_accession)
  cell_vec <- vec[merged_seurat$SampleID]
  names(cell_vec) <- Cells(merged_seurat)
  cell_vec
}

disease_per_cell <- make_cell_vec(sample_lookup$Disease)
age_per_cell     <- setNames(
  sample_lookup$Age[match(merged_seurat$SampleID, sample_lookup$Geo_accession)],
  Cells(merged_seurat)
)

merged_seurat <- AddMetaData(merged_seurat, metadata = disease_per_cell, col.name = "Disease")
merged_seurat <- AddMetaData(merged_seurat, metadata = age_per_cell,     col.name = "Age")

meta_check <- merged_seurat@meta.data |>
  select(SampleID, Batch, Condition, Sex, Disease, Age) |>
  distinct() |>
  arrange(Batch, Condition, Sex, SampleID)

message("  → Struttura campioni:")
print(as.data.frame(meta_check))
message("\n  → Distribuzione per gruppo:")
print(with(meta_check, table(Batch, Condition, Sex)))

# Variabili derivate
merged_seurat$StatusSex <- factor(
  paste(merged_seurat$Condition, merged_seurat$Sex, sep = "_"),
  levels = names(ComboCols)
)
merged_seurat$Subset_NoDM    <- merged_seurat$Disease == "None"

# ── REPORT SBILANCIAMENTO (stampato in console e salvato) ───────────────────
imbalance_tbl <- merged_seurat@meta.data |>
  count(StatusSex, Batch) |>
  group_by(StatusSex) |>
  mutate(pct = round(n / sum(n) * 100, 1))

message("\n  → SBILANCIAMENTO COORTI PER GRUPPO (critico per batch):")
print(as.data.frame(imbalance_tbl))
write_csv(imbalance_tbl,
          file.path(OUT_DIR, "QC_CohortImbalance_per_StatusSex.csv"))
# ────────────────────────────────────────────────────────────────────────────


# ==============================================================================
# SEZ. 2b: UNIFICAZIONE GENE NAMES (ENSEMBL → SIMBOLO)
# ==============================================================================

message("\n--- Sezione 2b: Unificazione Gene Names ---")

all_genes    <- rownames(merged_seurat)
ensembl_mask <- grepl("^ENSG", all_genes)

message(sprintf("  Geni totali: %d | ENSEMBL: %d (%.1f%%) | Simboli: %d",
                length(all_genes), sum(ensembl_mask),
                mean(ensembl_mask) * 100, sum(!ensembl_mask)))

if (!any(ensembl_mask) && !anyDuplicated(all_genes)) {
  # [V8-3] input v8: simboli gia' unificati in Step0, niente da fare
  message("  Nessun ID Ensembl e nessun duplicato: sezione saltata (nomi gia' unificati in Step0 v8).")
  if ("leiden_scvi" %in% colnames(merged_seurat@meta.data)) Idents(merged_seurat) <- merged_seurat$leiden_scvi
} else {
  gene_map_all <- AnnotationDbi::mapIds(
    org.Hs.eg.db,
    keys      = all_genes[ensembl_mask],
    column    = "SYMBOL",
    keytype   = "ENSEMBL",
    multiVals = "first"
  )
  new_names       <- all_genes
  new_names[ensembl_mask] <- gene_map_all[all_genes[ensembl_mask]]
  new_names_clean <- ifelse(is.na(new_names), all_genes, new_names)
  message(sprintf("  Nomi duplicati da sommare: %d", sum(duplicated(new_names_clean))))

  counts_sparse <- as(GetAssayData(merged_seurat, layer = "counts"), "CsparseMatrix")
  # [V8-3] le righe con lo stesso simbolo vengono SOMMATE (la v7 ne teneva una sola)
  f_gene       <- factor(new_names_clean, levels = unique(new_names_clean))
  counts_dedup <- Matrix::fac2sparse(f_gene) %*% counts_sparse
  rownames(counts_dedup) <- levels(f_gene); colnames(counts_dedup) <- colnames(counts_sparse)
  counts_dedup <- as(counts_dedup, "CsparseMatrix")
  stopifnot("Duplicati ancora presenti" = !anyDuplicated(rownames(counts_dedup)),
            "Conteggi totali cambiati"  = sum(counts_dedup) == sum(counts_sparse))
  message(sprintf("  Geni prima: %d | Dopo: %d", nrow(counts_sparse), nrow(counts_dedup)))

  pbmc_clean <- CreateSeuratObject(counts = counts_dedup, meta.data = merged_seurat@meta.data)
  pbmc_clean[["scvi"]] <- merged_seurat[["scvi"]]
  pbmc_clean[["umap"]] <- merged_seurat[["umap"]]
  Idents(pbmc_clean)   <- merged_seurat$leiden_scvi
  merged_seurat <- pbmc_clean
  rm(pbmc_clean, counts_sparse, counts_dedup); gc(verbose = FALSE)
}

saveRDS(merged_seurat, file.path(OUT_DIR, "PBMC_genenames_fixed.rds"))
message("  Salvato: PBMC_genenames_fixed.rds")


# ==============================================================================
# SEZ. 3: ANNOTAZIONE CELL TYPE (cluster-level SingleR)
# ==============================================================================

message("\n--- Sezione 3: Annotazione Cell Type ---")

if (!"celltype" %in% colnames(merged_seurat@meta.data)) {
  
  merged_seurat <- NormalizeData(merged_seurat, verbose = FALSE)
  
  if (!"seurat_clusters" %in% colnames(merged_seurat@meta.data)) {
    reduction_to_use <- if ("scvi" %in% names(merged_seurat@reductions)) "scvi" else "harmony"
    merged_seurat <- FindNeighbors(merged_seurat, reduction = reduction_to_use,
                                   dims = 1:30, verbose = FALSE)
    merged_seurat <- FindClusters(merged_seurat, resolution = 0.5,
                                  random.seed = GLOBAL_SEED, verbose = FALSE)
  }
  
  ref          <- MonacoImmuneData()
  sce          <- as.SingleCellExperiment(merged_seurat)
  pred_cluster <- SingleR(
    test     = sce,
    ref      = ref,
    labels   = ref$label.main,
    clusters = merged_seurat$seurat_clusters
  )
  
  cluster_labels <- setNames(pred_cluster$labels, rownames(pred_cluster))
  merged_seurat@meta.data$celltype <-
    cluster_labels[as.character(merged_seurat@meta.data$seurat_clusters)]
  
  n_before <- ncol(merged_seurat)
  merged_seurat <- subset(merged_seurat, subset = !is.na(celltype))
  message(sprintf("  → Rimosse %d cellule non annotate (%.2f%%)",
                  n_before - ncol(merged_seurat),
                  (n_before - ncol(merged_seurat)) / n_before * 100))
  message(paste("  → Tipi cellulari:",
                paste(sort(unique(merged_seurat$celltype)), collapse = ", ")))
}

cell_types <- sort(unique(merged_seurat$celltype))
saveRDS(merged_seurat, file.path(OUT_DIR, "PBMC_Annotated_v6.rds"))
message("  Salvato: PBMC_Annotated_v6.rds")


# ==============================================================================
# SEZ. 4: QC BATCH
# ==============================================================================

message("\n--- Sezione 4: QC Batch ---")

umap_df <- as.data.frame(Embeddings(merged_seurat, reduction = "umap")) |>
  tibble::rownames_to_column("cell_id") |>
  left_join(merged_seurat@meta.data |> tibble::rownames_to_column("cell_id"),
            by = "cell_id")

# Normalizza nomi colonne UMAP
if ("UMAP_1" %in% colnames(umap_df)) {
  colnames(umap_df)[colnames(umap_df) == "UMAP_1"] <- "umap_1"
  colnames(umap_df)[colnames(umap_df) == "UMAP_2"] <- "umap_2"
}

umap_labels <- umap_df |>
  group_by(celltype) |>
  summarize(umap_1 = median(umap_1), umap_2 = median(umap_2), .groups = "drop")

p_umap_sample <- ggplot(umap_df, aes(x = umap_1, y = umap_2, color = SampleID)) +
  geom_point(size = 0.1, alpha = 0.15) +
  guides(color = guide_legend(override.aes = list(size = 3, alpha = 1), ncol = 2)) +
  labs(title = "UMAP: per Campione Individuale",
       subtitle = "Assenza di cluster monocromatici = buona integrazione scVI",
       x = "UMAP 1", y = "UMAP 2") +
  MyTheme + theme(aspect.ratio = 1)
save_fig(p_umap_sample, "Fig_QC_01_UMAP_per_Sample", w = 10, h = 8)

p_umap_cohort <- ggplot(umap_df, aes(x = umap_1, y = umap_2, color = Batch)) +
  geom_point(size = 0.1, alpha = 0.2) +
  scale_color_manual(values = CohortCols) +
  guides(color = guide_legend(override.aes = list(size = 4, alpha = 1))) +
  labs(title = "UMAP: Distribuzione per Coorte",
       subtitle = paste0(
         "Separazione 2D residua attesa (UMAP non preserva distanze del latente)\n",
         "iLISI nello spazio scVI 30D = 1.776 — batch corretto nel latente"
       ),
       x = "UMAP 1", y = "UMAP 2") +
  MyTheme + theme(aspect.ratio = 1)
save_fig(p_umap_cohort, "Fig_QC_02_UMAP_per_Cohort", w = 8, h = 7)

p_umap_main <- ggplot(umap_df, aes(x = umap_1, y = umap_2, color = celltype)) +
  geom_point(size = 0.08, alpha = 0.12, show.legend = FALSE) +
  geom_text_repel(
    data = umap_labels, aes(label = celltype),
    size = 3, color = "black", bg.color = "white", bg.r = 0.12,
    max.overlaps = 25, force = 0.8, show.legend = FALSE
  ) +
  facet_grid(Condition ~ Sex) +
  labs(title = "PBMC Sexual Dimorphism — Cell Type Map",
       x = "UMAP 1", y = "UMAP 2") +
  MyTheme + theme(legend.position = "none", aspect.ratio = 1)
save_fig(p_umap_main, "Fig1_UMAP_CellType_ConditionSex", w = 12, h = 10)

p_umap_disease <- ggplot(umap_df, aes(x = umap_1, y = umap_2, color = Disease)) +
  geom_point(size = 0.1, alpha = 0.2) +
  scale_color_manual(values = c("None" = "grey70", "Diabetes" = "#E6550D")) +
  labs(title = "UMAP: Pazienti con Diabete vs Senza", x = "UMAP 1", y = "UMAP 2") +
  MyTheme + theme(aspect.ratio = 1)
save_fig(p_umap_disease, "Fig_QC_03_UMAP_Diabetes", w = 8, h = 7)

mixing_df <- merged_seurat@meta.data |>
  group_by(seurat_clusters, SampleID, Batch) |>
  tally() |>
  group_by(seurat_clusters) |>
  mutate(pct = n / sum(n) * 100)

p_mixing <- ggplot(mixing_df, aes(x = seurat_clusters, y = pct, fill = Batch)) +
  geom_bar(stat = "identity", position = "stack") +
  scale_fill_manual(values = CohortCols) +
  labs(title = "Sample Mixing per Cluster",
       subtitle = "Ogni cluster dovrebbe avere contributi da entrambe le coorti",
       x = "Cluster", y = "% cellule") +
  MyTheme + theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_fig(p_mixing, "Fig_QC_04_Cluster_Mixing", w = 14, h = 6)

message("  → Figure QC batch salvate.")


# ==============================================================================
# SEZ. 5: COMPOSIZIONE CELLULARE (Propeller + batch-balanced bar)
# [FIX-3] La stacked bar usa media per campione → media per gruppo
#         (ogni coorte pesa 50%, elimina il confounding)
# ==============================================================================

message("\n--- Sezione 5: Composizione Cellulare ---")

# 5.1 Proporzioni per campione con zeri espliciti
df_prop <- merged_seurat@meta.data |>
  group_by(SampleID, Sex, Condition, Batch, Disease, celltype) |>
  tally() |>
  group_by(SampleID) |>
  mutate(total_cells = sum(n), prop = n / total_cells * 100) |>
  ungroup() |>
  complete(nesting(SampleID, Sex, Condition, Batch, Disease),
           celltype, fill = list(n = 0, prop = 0)) |>
  group_by(SampleID) |>
  mutate(total_cells = max(total_cells, na.rm = TRUE)) |>
  ungroup()

write_csv(df_prop, file.path(OUT_DIR, "Composition_per_patient.csv"))

# 5.2 Propeller (usa SampleID come unità statistica — non affetto dal batch)
prop_healthy <- propeller(
  clusters = merged_seurat$celltype[merged_seurat$Condition == "Healthy"],
  sample   = merged_seurat$SampleID[merged_seurat$Condition == "Healthy"],
  group    = merged_seurat$Sex[merged_seurat$Condition == "Healthy"]
)
prop_perio <- propeller(
  clusters = merged_seurat$celltype[merged_seurat$Condition == "Periodontitis"],
  sample   = merged_seurat$SampleID[merged_seurat$Condition == "Periodontitis"],
  group    = merged_seurat$Sex[merged_seurat$Condition == "Periodontitis"]
)
idx_nodm <- merged_seurat$Disease == "None" & merged_seurat$Condition == "Periodontitis"
prop_perio_nodiab <- propeller(
  clusters = merged_seurat$celltype[idx_nodm],
  sample   = merged_seurat$SampleID[idx_nodm],
  group    = merged_seurat$Sex[idx_nodm]
)

write_csv(prop_healthy,      file.path(OUT_DIR, "Propeller_Sex_Healthy.csv"))
write_csv(prop_perio,        file.path(OUT_DIR, "Propeller_Sex_Periodontitis_Full.csv"))
write_csv(prop_perio_nodiab, file.path(OUT_DIR, "Propeller_Sex_Periodontitis_NoDM.csv"))

# 5.2b [R2-C] Abbondanza differenziale COHORT-ADJUSTED (analisi di sensibilita')
# Revisore 2: propeller() sopra NON include la coorte; qui il confounding
# coorte x sesso e' modellato esplicitamente con un design ~ Sex + Batch.
run_propeller_cohort <- function(obj, cond) {
  idx <- obj$Condition == cond
  props <- speckle::getTransformedProps(
    clusters = as.character(obj$celltype[idx]),
    sample   = as.character(obj$SampleID[idx]),
    transform = "asin")
  smeta <- obj@meta.data[idx, c("SampleID", "Sex", "Batch")] |>
    dplyr::distinct() |>
    tibble::remove_rownames() |>          # [R2-fix] i rownames (barcode) romperebbero column_to_rownames
    tibble::column_to_rownames("SampleID")
  smeta <- smeta[colnames(props$TransformedProps), , drop = FALSE]
  smeta$Sex    <- factor(smeta$Sex)
  smeta$Batch <- factor(smeta$Batch)
  if (nlevels(smeta$Sex) < 2 || min(table(smeta$Sex)) < 2) return(NULL)
  # [V8-6] propeller.ttest vuole un disegno SENZA intercetta e un contrasto fra i due gruppi (F - M):
  #        con "~ Sex + Batch" e un solo coefficiente nel contrasto la funzione si ferma con
  #        "dim(X) must have a positive length" (succedeva anche nella v7).
  design <- if (nlevels(smeta$Batch) > 1)
    model.matrix(~ 0 + Sex + Batch, data = smeta) else
      model.matrix(~ 0 + Sex, data = smeta)
  contr <- rep(0, ncol(design))
  contr[colnames(design) == "SexF"] <- 1; contr[colnames(design) == "SexM"] <- -1
  res <- tryCatch(
    speckle::propeller.ttest(prop.list = props, design = design,
                             contrasts = contr, robust = TRUE,
                             trend = FALSE, sort = TRUE),
    error = function(e) { message("    propeller cohort-adj: ", e$message); NULL })
  if (!is.null(res)) res$celltype <- rownames(res)
  res
}
prop_healthy_cohadj <- run_propeller_cohort(merged_seurat, "Healthy")
prop_perio_cohadj   <- run_propeller_cohort(merged_seurat, "Periodontitis")
if (!is.null(prop_healthy_cohadj))
  write_csv(prop_healthy_cohadj, file.path(OUT_DIR, "Propeller_Sex_Healthy_CohortAdj_v7.csv"))
if (!is.null(prop_perio_cohadj))
  write_csv(prop_perio_cohadj,   file.path(OUT_DIR, "Propeller_Sex_Periodontitis_CohortAdj_v7.csv"))
message("  [R2-C] Propeller cohort-adjusted (sensibilita') salvato.")

# 5.3 [FIX-3] Stacked bar BATCH-BALANCED
# Logica: media % per campione → media per (StatusSex, Batch) → media non pesata
comp_balanced <- df_prop |>
  group_by(SampleID, Sex, Condition, Batch, celltype) |>
  summarise(prop = mean(prop, na.rm = TRUE), .groups = "drop") |>
  mutate(StatusSex = paste(Condition, Sex, sep = "_")) |>
  group_by(StatusSex, Batch, celltype) |>
  summarise(prop_cohort = mean(prop, na.rm = TRUE), .groups = "drop") |>
  group_by(StatusSex, celltype) |>
  summarise(prop_balanced = mean(prop_cohort, na.rm = TRUE), .groups = "drop") |>
  mutate(StatusSex = factor(StatusSex, levels = names(ComboCols)))

n_ct   <- length(unique(comp_balanced$celltype))
ct_pal <- scCustomize::DiscretePalette_scCustomize(num_colors = n_ct, palette = "polychrome")

p_comp_balanced <- ggplot(comp_balanced,
                          aes(x = StatusSex, y = prop_balanced, fill = celltype)) +
  geom_bar(stat = "identity", color = "white", linewidth = 0.2) +
  scale_fill_manual(values = ct_pal) +
  labs(
    y        = "% cells (batch-balanced mean)",
    x        = "",
    title    = "Cellular Composition by Group — Batch-Balanced",
    subtitle = paste0(
      "Mean proportion per sample → mean per (group × cohort) → unweighted mean across cohorts\n",
      "Each cohort contributes equally regardless of cell number imbalance"
    )
  ) +
  MyTheme + theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_fig(p_comp_balanced, "Fig2_Composition_Stacked_BatchBalanced", w = 8, h = 7)

# 5.4 Boxplot proporzioni per paziente (donor-level, non affetto dal batch)
p_comp_box <- ggplot(df_prop, aes(x = Sex, y = prop, fill = Sex)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.5) +
  geom_jitter(aes(color = Sex), width = 0.2, size = 1.5) +
  facet_grid(Condition ~ celltype, scales = "free_y") +
  scale_fill_manual(values  = SexCols) +
  scale_color_manual(values = SexCols) +
  stat_compare_means(method = "wilcox.test", label = "p.signif",
                     label.x = 1.5, hide.ns = TRUE) +
  labs(y = "% of total PBMCs",
       title = "Cell-Type Composition: Sex × Condition (donor-level)",
       caption = "Test formale: Propeller (vedi CSV)") +
  MyTheme + theme(aspect.ratio = NULL, axis.text.x = element_text(angle = 45, hjust = 1))
save_fig(p_comp_box, "Fig2b_Composition_Boxplot_DonorLevel", w = 22, h = 9)

message("  → Composizione cellulare completata.")


# ==============================================================================
# SEZ. 6: PSEUDOBULK PCA
# ==============================================================================

message("\n--- Sezione 6: Pseudobulk PCA ---")

pb <- AggregateExpression(merged_seurat, group.by = "SampleID",
                          assays = "RNA", return.seurat = TRUE)
pb <- NormalizeData(pb, verbose = FALSE)
pb <- FindVariableFeatures(pb, nfeatures = 2000, verbose = FALSE)
pb <- ScaleData(pb, verbose = FALSE)
n_pcs <- min(ncol(pb) - 2, 20)
pb <- RunPCA(pb, features = VariableFeatures(pb), npcs = n_pcs,
             seed.use = GLOBAL_SEED, verbose = FALSE)

pca_coords <- as.data.frame(Embeddings(pb, reduction = "pca")) |>
  tibble::rownames_to_column("SampleID")

patient_info <- merged_seurat@meta.data |>
  select(SampleID, Sex, Condition, Batch, Disease, Age) |>
  distinct()

pca_final <- left_join(pca_coords, patient_info, by = "SampleID")

p_pca <- ggplot(pca_final, aes(x = PC_1, y = PC_2,
                               color = Sex, shape = Condition)) +
  geom_point(aes(size = if_else(Disease == "Diabetes", 5, 3)), alpha = 0.9) +
  scale_size_identity() +
  stat_ellipse(aes(fill = Sex, group = interaction(Sex, Condition)),
               geom = "polygon", alpha = 0.08) +
  geom_text_repel(aes(label = SampleID), size = 2.8, fontface = "bold",
                  force = 3, max.overlaps = Inf, box.padding = 0.4) +
  facet_wrap(~ Batch) +
  scale_color_manual(values = SexCols) +
  scale_fill_manual(values  = SexCols) +
  labs(title    = "Pseudobulk PCA: Landscape Trascrizionale Pazienti",
       subtitle = "Punti grandi = DM2 | Colore = Sesso | Forma = Condizione | Facet = Coorte",
       x = "PC 1", y = "PC 2",
       caption  = "Facet per coorte = controllo visivo per batch residuo") +
  MyTheme + theme(aspect.ratio = 1)
save_fig(p_pca, "Fig3_PCA_Pseudobulk", w = 14, h = 7)
message("  → PCA pseudobulk completata.")


# ==============================================================================
# SEZ. 7: DE PSEUDOBULK (edgeR — ~ Condition * Sex + Batch)
# ==============================================================================

message("\n--- Sezione 7: Pseudobulk DE Analysis (edgeR) ---")

pb_counts <- AggregateExpression(merged_seurat, assays = "RNA",
                                 group.by = "SampleID",
                                 return.seurat = FALSE)$RNA

pb_meta <- merged_seurat@meta.data |>
  dplyr::select(SampleID, Condition, Sex, Batch, Disease, Age) |>
  dplyr::distinct() |>
  tibble::remove_rownames() |>
  tibble::column_to_rownames("SampleID")

common_samples <- intersect(colnames(pb_counts), rownames(pb_meta))
pb_counts <- pb_counts[, common_samples]
pb_meta   <- pb_meta[common_samples, ]
stopifnot(identical(colnames(pb_counts), rownames(pb_meta)))

pb_meta$Sex       <- factor(pb_meta$Sex,       levels = c("M", "F"))
pb_meta$Condition <- factor(pb_meta$Condition, levels = c("Healthy", "Periodontitis"))
pb_meta$Batch    <- factor(pb_meta$Batch)
pb_meta$Disease   <- factor(pb_meta$Disease)

message(sprintf("  Pseudobulk: %d campioni x %d geni",
                ncol(pb_counts), nrow(pb_counts)))

clean_design_cols <- function(mat) {
  colnames(mat) <- colnames(mat) |>
    gsub(pattern = "Condition",   replacement = "") |>
    gsub(pattern = "Sex",         replacement = "") |>
    gsub(pattern = "BatchBatch",  replacement = "Batch_") |>
    gsub(pattern = ":",           replacement = "_") |>
    make.names()
  mat
}

# --- 7A: FULL ---
message(sprintf("  7A: Modello completo (n=%d)...", ncol(pb_counts)))
dge_full    <- DGEList(counts = pb_counts, samples = pb_meta)
design_full <- clean_design_cols(
  model.matrix(~ Condition * Sex + Batch, data = pb_meta)
)
keep_full   <- filterByExpr(dge_full, design = design_full)
dge_full    <- dge_full[keep_full, , keep.lib.sizes = FALSE]
dge_full    <- calcNormFactors(dge_full)
stopifnot("7A: design non full rank" = qr(design_full)$rank == ncol(design_full))
dge_full    <- estimateDisp(dge_full, design_full)
fit_full    <- glmQLFit(dge_full, design_full)
cont_inter  <- makeContrasts(Interaction = Periodontitis_F, levels = design_full)
res_full    <- glmQLFTest(fit_full, contrast = cont_inter)
top_inter_full <- topTags(res_full, n = Inf)$table |>
  tibble::rownames_to_column("gene") |>
  dplyr::filter(!is.na(gene))
write_csv(top_inter_full, file.path(OUT_DIR, "Pseudobulk_Interaction_Full.csv"))
message(sprintf("  7A → %d geni testati, FDR<0.05: %d",
                nrow(top_inter_full), sum(top_inter_full$FDR < 0.05, na.rm = TRUE)))

# --- 7B: NoDM ---
idx_nodiab   <- rownames(pb_meta)[pb_meta$Disease == "None"]
message(sprintf("  7B: Sensibilità senza DM2 (n=%d)...", length(idx_nodiab)))
pb_counts_nd <- pb_counts[, idx_nodiab]
pb_meta_nd   <- pb_meta[idx_nodiab, ]
pb_meta_nd$Disease <- NULL
pb_meta_nd$Batch  <- droplevels(pb_meta_nd$Batch)
dge_nd    <- DGEList(counts = pb_counts_nd, samples = pb_meta_nd)
design_nd <- clean_design_cols(model.matrix(~ Condition * Sex + Batch, data = pb_meta_nd))
keep_nd   <- filterByExpr(dge_nd, design = design_nd)
dge_nd    <- dge_nd[keep_nd, , keep.lib.sizes = FALSE]
dge_nd    <- calcNormFactors(dge_nd)
dge_nd    <- estimateDisp(dge_nd, design_nd)
fit_nd    <- glmQLFit(dge_nd, design_nd)
cont_nd   <- makeContrasts(Interaction = Periodontitis_F, levels = design_nd)
top_inter_nd <- topTags(glmQLFTest(fit_nd, contrast = cont_nd), n = Inf)$table |>
  tibble::rownames_to_column("gene") |> dplyr::filter(!is.na(gene))
write_csv(top_inter_nd, file.path(OUT_DIR, "Pseudobulk_Interaction_NoDM.csv"))
message(sprintf("  7B → %d geni, FDR<0.05: %d",
                nrow(top_inter_nd), sum(top_inter_nd$FDR < 0.05, na.rm = TRUE)))

# --- 7C: modello con l'eta' --- [V8-4] non eseguibile: l'eta' e' nota per 6 donatori, nessuna donna con
#     parodontite, quindi l'interazione sesso x condizione non e' stimabile. File vuoto per compatibilita'.
message("  7C: modello con l'eta' non eseguibile nella v8 (eta' nota per ", sum(!is.na(pb_meta$Age)), " donatori)")
top_inter_ca <- top_inter_full[0, ]
write_csv(top_inter_ca, file.path(OUT_DIR, "Pseudobulk_Interaction_CohortA_Age.csv"))

# [R2-D] Sommario consolidato del test di INTERAZIONE sesso x condizione
# Revisore 2: il test formale e' gia' calcolato -> qui e' reso riportabile.
interaction_summary <- tibble::tibble(
  model = c(sprintf("Full (n=%d)", ncol(pb_counts)), sprintf("NoDM2 (n=%d)", length(idx_nodiab)), "Age-adjusted (not estimable in v8)"),
  n_genes_tested = c(nrow(top_inter_full), nrow(top_inter_nd), NA_integer_),
  n_sig_FDR05    = c(sum(top_inter_full$FDR < 0.05, na.rm = TRUE),
                     sum(top_inter_nd$FDR   < 0.05, na.rm = TRUE),
                     NA_integer_)
)
write_csv(interaction_summary, file.path(OUT_DIR, "Pseudobulk_Interaction_Summary_v7.csv"))
message("  [R2-D] Sommario interazione salvato:")
print(as.data.frame(interaction_summary))

# Volcano pseudobulk
p_volc_pseudo <- EnhancedVolcano(
  top_inter_full,
  lab      = top_inter_full$gene,
  x        = "logFC",
  y        = "FDR",
  pCutoff  = 0.05,
  FCcutoff = 0.5,
  title    = sprintf("Interaction Effect: Sex × Condition (edgeR pseudobulk, n=%d)", ncol(pb_counts)),
  subtitle = "Positivo = arricchito in F con parodontite | Batch incluso come covariata"
) + MyTheme
save_fig(p_volc_pseudo, "Fig4_Volcano_Pseudobulk_Interaction", w = 9, h = 9)
message("  → Pseudobulk DE completata.")


# ==============================================================================
# SEZ. 8: GSEA (Hallmarks + GO-BP)
# ==============================================================================

message("\n--- Sezione 8: GSEA ---")

m_hallmark  <- msigdbr(species = "Homo sapiens", category = "H") |>
  select(gs_name, gene_symbol)
ranked_full <- sort(setNames(top_inter_full$logFC, top_inter_full$gene), decreasing = TRUE)

set.seed(GLOBAL_SEED)
gsea_hallmark <- GSEA(ranked_full, TERM2GENE = m_hallmark,
                      pvalueCutoff = 0.1, eps = 0, seed = TRUE)
set.seed(GLOBAL_SEED)
gsea_gobp <- gseGO(geneList = ranked_full, OrgDb = org.Hs.eg.db,
                   ont = "BP", keyType = "SYMBOL",
                   minGSSize = 15, maxGSSize = 500,
                   pvalueCutoff = 0.1, verbose = FALSE, seed = TRUE)

df_gsea <- as.data.frame(gsea_hallmark) |>
  arrange(NES) |>
  (\(d) bind_rows(head(d, 10), tail(d, 10)))()

p_gsea <- ggplot(df_gsea, aes(x = NES, y = reorder(ID, NES))) +
  geom_segment(aes(x = 0, xend = NES, y = ID, yend = ID), color = "grey60") +
  geom_point(aes(fill = NES), shape = 21, size = 5) +
  scale_fill_gradient2(low  = ComboCols["Periodontitis_M"],
                       mid  = "white",
                       high = ComboCols["Periodontitis_F"],
                       midpoint = 0) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  labs(title    = "GSEA Hallmarks — Interaction Effect (edgeR pseudobulk)",
       subtitle = "NES > 0 = pathway arricchito in F paro vs M paro\nRanked list: logFC interazione Condition × Sex",
       x = "NES", y = NULL) +
  MyTheme + theme(aspect.ratio = NULL)
save_fig(p_gsea, "Fig5_GSEA_Hallmarks_Interaction", w = 11, h = 8)
message("  → GSEA completata.")


# ==============================================================================
# SEZ. 9: MAST CELL-TYPE SPECIFIC DE — [FIX-1]
# latent.vars = "Batch" in ogni chiamata FindMarkers
# MOTIVAZIONE: senza questa covariata il confronto F vs M in Healthy
# è confuso con PRJNA730788 vs PRJNA1023400 (sbilanciamento 77%/86%)
# ==============================================================================

message("\n--- Sezione 9: Cell-Type Specific DE Analysis (MAST + Batch) ---")
message("  [FIX-1] latent.vars='Batch' attivo in tutti i FindMarkers")

run_celltype_de <- function(seurat_obj, ct, cond,
                            ident1 = "F", ident2 = "M",
                            test_use = "MAST",
                            min_cells_per_group = 15) {
  
  cells <- colnames(seurat_obj)[
    seurat_obj$celltype == ct & seurat_obj$Condition == cond
  ]
  
  sex_in_subset <- unique(seurat_obj$Sex[cells])
  n1 <- sum(seurat_obj$Sex[cells] == ident1)
  n2 <- sum(seurat_obj$Sex[cells] == ident2)
  
  if (!all(c("F", "M") %in% sex_in_subset) ||
      n1 < min_cells_per_group || n2 < min_cells_per_group) {
    message(sprintf("    SKIP %s/%s: n_F=%d n_M=%d", ct, cond, n1, n2))
    return(NULL)
  }
  
  # Verifica che Batch sia variabile in questo subset (altrimenti latent.vars fallisce)
  cohort_in_subset <- unique(seurat_obj$Batch[cells])
  use_latent <- if (length(cohort_in_subset) > 1) "Batch" else NULL
  
  if (is.null(use_latent)) {
    message(sprintf("    AVVISO %s/%s: una sola coorte, latent.vars non applicato", ct, cond))
  }
  
  tryCatch({
    res <- FindMarkers(
      seurat_obj[, cells],
      ident.1         = ident1,
      ident.2         = ident2,
      group.by        = "Sex",
      test.use        = test_use,
      logfc.threshold = 0,
      min.pct         = 0.05,
      latent.vars     = use_latent,   # [FIX-1]
      verbose         = FALSE
    )
    res |>
      tibble::rownames_to_column("gene") |>
      mutate(celltype = ct, Condition = cond, n_F = n1, n_M = n2,
             cohort_corrected = !is.null(use_latent))
  }, error = function(e) {
    message(sprintf("    ERRORE %s/%s: %s", ct, cond, e$message))
    NULL
  })
}

de_list <- list()
for (ct in cell_types) {
  for (cond in c("Healthy", "Periodontitis")) {
    key <- paste(ct, cond, sep = "__")
    de_list[[key]] <- run_celltype_de(merged_seurat, ct, cond)
  }
}

de_all <- bind_rows(Filter(Negate(is.null), de_list))

# [R2-A] Annotazione cromosomica GENOME-WIDE (sostituisce la shortlist hard-coded)
# Revisore 2: la shortlist sottostima i geni X-linked (TLR7/8, CD40LG, CXCR3,
# IL2RG, BTK, FOXP3, ...) e gonfia la frazione "autosomica". Qui la cromosomia
# e' assegnata via org.Hs.eg.db (SYMBOL -> CHR).
# Alternativa (piu' completa) con biomaRt, se disponibile la rete:
#   mart <- biomaRt::useEnsembl("genes", dataset = "hsapiens_gene_ensembl")
#   bm <- biomaRt::getBM(c("hgnc_symbol","chromosome_name"),
#                        "hgnc_symbol", unique(de_all$gene), mart)
annotate_chr <- function(symbols) {
  symbols <- unique(symbols)
  tryCatch(
    AnnotationDbi::mapIds(org.Hs.eg.db, keys = symbols, keytype = "SYMBOL",
                          column = "CHR", multiVals = "first"),
    error = function(e) setNames(rep(NA_character_, length(symbols)), symbols))
}
chr_map <- annotate_chr(de_all$gene)

de_all <- de_all |>
  mutate(
    chromosome = unname(chr_map[gene]),
    gonosome   = dplyr::case_when(
      is.na(chromosome) ~ "unannotated",
      chromosome == "X" ~ "chrX",
      chromosome == "Y" ~ "chrY",
      TRUE              ~ "autosomal"),
    sex_chrom  = gonosome %in% c("chrX", "chrY")
  )

# [R2-B] FDR Benjamini-Hochberg per analisi (celltype x Condition)
# Revisore 2: Seurat FindMarkers -> p_val_adj = Bonferroni; il manoscritto usa FDR.
# Ricalcoliamo BH sul p-value grezzo, per gruppo di test. p_val_adj resta per confronto.
de_all <- de_all |>
  group_by(celltype, Condition) |>
  mutate(FDR = p.adjust(p_val, method = "BH")) |>
  ungroup()

write_csv(de_all, file.path(OUT_DIR, "DE_CellType_Specific_SexEffect_v6.csv"))

# [R2-A] Frazione gonosomica/autosomica sui DEG significativi (FDR<0.05, |LFC|>0.25)
autosomal_summary <- de_all |>
  dplyr::filter(FDR < 0.05, abs(avg_log2FC) > 0.25) |>
  dplyr::count(gonosome, name = "n") |>
  dplyr::mutate(pct = 100 * n / sum(n))
write_csv(autosomal_summary, file.path(OUT_DIR, "Autosomal_Fraction_SexDEG_v7.csv"))
message("  [R2-A] Frazione per classe cromosomica (DEG F-vs-M significativi):")
print(as.data.frame(autosomal_summary))

# Report coverage
de_report <- de_all |>
  group_by(celltype, Condition, cohort_corrected) |>
  summarise(n_genes = n(),
            n_sig   = sum(FDR < 0.05 & abs(avg_log2FC) > 0.25, na.rm = TRUE),
            .groups = "drop")
message("  → Report DE coverage:")
print(as.data.frame(de_report))
write_csv(de_report, file.path(OUT_DIR, "DE_Coverage_Report_v6.csv"))

# Mega-volcano
genes_to_label <- c("XIST", "TSIX", "UTY", "EIF1AY", "KDM5D", "RPS4Y1",
                    "IL1B", "TNF", "GZMB", "PRF1", "IFNG", "CD14",
                    "HLA-DRA", "HLA-DRB1", "MIF", "RETN", "TNFSF14",
                    "S100A8", "S100A9", "NLRP3", "TLR4", "HMOX1")

volcano_list <- list()
for (ct in cell_types) {
  df_ct <- de_all |> filter(celltype == ct)
  if (nrow(df_ct) == 0) next
  df_ct <- df_ct |>
    mutate(diffcolor = case_when(
      FDR < 0.05 & avg_log2FC >  0.25 ~ "F > M",
      FDR < 0.05 & avg_log2FC < -0.25 ~ "M > F",
      TRUE ~ "NS"
    ))
  p <- ggplot(df_ct, aes(x = avg_log2FC, y = pmin(-log10(FDR + 1e-300), 50))) +
    geom_point(aes(color = diffcolor), alpha = 0.35, size = 0.7) +
    scale_color_manual(values = c("F > M" = SexCols["F"],
                                  "M > F" = SexCols["M"],
                                  "NS"    = "grey85")) +
    geom_text_repel(
      data = df_ct |> filter(gene %in% genes_to_label | FDR < 1e-30),
      aes(label = gene), size = 2.5, max.overlaps = 12,
      box.padding = 0.4, color = "black"
    ) +
    geom_vline(xintercept = c(-0.25, 0.25), linetype = "dotted", color = "grey50") +
    geom_hline(yintercept = -log10(0.05), linetype = "dotted", color = "grey50") +
    facet_wrap(~ Condition, ncol = 2) +
    coord_cartesian(xlim = c(-8, 8)) +
    labs(title = ct, x = NULL, y = "-log10(FDR) [cap 50]") +
    MyTheme + theme(legend.position = "none", aspect.ratio = 1,
                    strip.text = element_text(size = 9))
  volcano_list[[ct]] <- p
}
n_panels <- length(volcano_list)
p_mega <- wrap_plots(volcano_list, ncol = 2) +
  plot_layout(guides = "collect") +
  plot_annotation(
    title    = "Sex Differences per Cell Type — MAST (Batch-corrected)",
    subtitle = "latent.vars='Batch' incluso | -log10(FDR) capped a 50 | |LFC| > 0.25",
    theme    = theme(plot.title = element_text(face = "bold", size = 14))
  )
save_fig(p_mega, "Fig6_MegaVolcano_CellType_CohortCorrected",
         w = 14, h = 3.5 * ceiling(n_panels / 2))
message("  → DE cell-type specific completata.")


# ==============================================================================
# SEZ. 10: GSEA PER TIPO CELLULARE
# ==============================================================================

message("\n--- Sezione 10: GSEA Cell-Type Specific ---")

key_celltypes <- intersect(
  c("Monocytes", "CD4+ T cells", "CD8+ T cells", "NK cells", "B cells",
    "Dendritic cells"),
  cell_types
)

run_celltype_gsea <- function(de_df, ct, cond, ont = "BP", pcut = 0.1) {
  df_sub <- de_df |>
    filter(celltype == ct, Condition == cond, !is.na(avg_log2FC))
  if (nrow(df_sub) < 50) return(NULL)
  ranked <- sort(setNames(df_sub$avg_log2FC, df_sub$gene), decreasing = TRUE)
  set.seed(GLOBAL_SEED)
  tryCatch({
    gseGO(geneList = ranked, OrgDb = org.Hs.eg.db,
          ont = ont, keyType = "SYMBOL",
          minGSSize = 10, maxGSSize = 500,
          pvalueCutoff = pcut, verbose = FALSE, seed = TRUE)
  }, error = function(e) NULL)
}

gsea_ct <- list()
for (ct in key_celltypes) {
  for (cond in c("Healthy", "Periodontitis")) {
    key <- paste(ct, cond, sep = "__")
    gsea_ct[[key]] <- run_celltype_gsea(de_all, ct, cond)
  }
}

if (!is.null(gsea_ct[["Monocytes__Periodontitis"]])) {
  p_ridge <- ridgeplot(gsea_ct[["Monocytes__Periodontitis"]], showCategory = 12) +
    scale_fill_gradientn(colors = c(SexCols["M"], "white", SexCols["F"])) +
    labs(title = "GSEA GO-BP: Monocytes in Periodontitis (F vs M, Batch-corrected)") +
    MyTheme
  save_fig(p_ridge, "Fig7_GSEA_Monocytes_Periodontitis", w = 10, h = 8)
}
message("  → GSEA cell-type specific completata.")


# ==============================================================================
# SEZ. 11: IMMUNOSENESCENZA — [FIX-4]
# LME: Score ~ Sex * Condition + Batch + (1|SampleID)
# MOTIVAZIONE: Batch come effetto fisso rimuove il confounding strutturale
# dato che Healthy_M è 86% PRJNA1023400
# ==============================================================================

message("\n--- Sezione 11: Immunosenescenza [FIX-4] ---")
message("  [FIX-4] Modello LME include Batch come effetto fisso")

senescence_sigs <- list(
  T_senescent      = c("KLRG1","CX3CR1","GZMB","PRF1","FCGR3A","FGFBP2","PLAC8"),
  T_naive_loss     = c("IL2RA","CD28","CCR7","TCF7","LEF1","SELL"),
  SASP             = c("IL6","IL1B","TNF","CXCL8","MMP9","IGFBP3","SERPINE1","CXCL1"),
  NK_senescent     = c("KLRG1","CX3CR1","FCGR3A","FGFBP2","PLAC8"),
  CellCycle_arrest = c("CDKN1A","CDKN2A","TP53","RB1"),
  Inflammaging     = c("IL6","TNF","IL1B","IL18","CXCL10","IFNG","IL2")
)

for (sig_name in names(senescence_sigs)) {
  genes_ok <- intersect(senescence_sigs[[sig_name]], rownames(merged_seurat))
  if (length(genes_ok) < 3) {
    message(sprintf("  Salto %s: solo %d geni presenti", sig_name, length(genes_ok)))
    next
  }
  merged_seurat <- AddModuleScore(
    merged_seurat, features = list(genes_ok),
    name = paste0("Sen_", sig_name), seed = GLOBAL_SEED
  )
  old <- paste0("Sen_", sig_name, "1")
  new <- paste0("Sen_", sig_name)
  merged_seurat@meta.data[[new]] <- merged_seurat@meta.data[[old]]
  merged_seurat@meta.data[[old]] <- NULL
}

score_cols <- paste0("Sen_", names(senescence_sigs))
score_cols <- intersect(score_cols, colnames(merged_seurat@meta.data))

df_scores <- merged_seurat@meta.data |>
  select(all_of(c("celltype", "StatusSex", "Sex", "Condition",
                  "SampleID", "Disease", "Age", "Batch", score_cols))) |>
  pivot_longer(cols = all_of(score_cols),
               names_to = "Signature", values_to = "Score") |>
  mutate(Signature = gsub("Sen_", "", Signature))

p_sen_violin <- ggplot(
  df_scores |> filter(celltype %in% key_celltypes),
  aes(x = StatusSex, y = Score, fill = StatusSex)
) +
  geom_violin(trim = TRUE, alpha = 0.7) +
  geom_boxplot(width = 0.1, fill = "white", outlier.shape = NA) +
  scale_fill_manual(values = ComboCols) +
  facet_grid(Signature ~ celltype, scales = "free_y") +
  labs(title    = "Immunosenescence Signatures",
       x = NULL, y = "Module Score") +
  MyTheme + theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
                  legend.position = "none")
save_fig(p_sen_violin, "Fig8_Immunosenescence_Violin",
         w = 3.5 * length(key_celltypes), h = 3 * length(score_cols))

# [FIX-4] LME con Batch
sen_lme_res <- list()
for (sig in unique(df_scores$Signature)) {
  for (ct in key_celltypes) {
    df_sub <- df_scores |>
      filter(Signature == sig, celltype == ct, !is.na(Score)) |>
      mutate(Batch = factor(Batch))
    if (nrow(df_sub) < 30) next
    n_cohorts <- length(unique(df_sub$Batch))
    formula_mod <- if (n_cohorts > 1) {
      Score ~ Sex * Condition + Batch + (1 | SampleID)
    } else {
      Score ~ Sex * Condition + (1 | SampleID)
    }
    tryCatch({
      mod <- lmer(formula_mod, data = df_sub, REML = FALSE,
                  control = lmerControl(optimizer = "bobyqa"))
      res <- as.data.frame(coef(summary(mod))) |>
        tibble::rownames_to_column("term") |>
        mutate(Signature = sig, celltype = ct,
               cohort_corrected = (n_cohorts > 1))
      sen_lme_res[[paste(sig, ct, sep = "__")]] <- res
    }, error = function(e) NULL)
  }
}

if (length(sen_lme_res) > 0) {
  df_lme <- bind_rows(sen_lme_res)
  write_csv(df_lme, file.path(OUT_DIR, "Immunosenescence_LME_v6.csv"))
  message(sprintf("  LME: %d combinazioni testate", length(sen_lme_res)))
}

# Correlazione score vs età
df_scores_age <- df_scores |>
  dplyr::filter(!is.na(Age), Signature == "T_senescent",
                celltype %in% key_celltypes) |>
  dplyr::group_by(SampleID, Signature, celltype) |>
  dplyr::summarize(
    Score     = median(Score, na.rm = TRUE),
    Age       = Age[1L],
    Sex       = Sex[1L],
    Condition = Condition[1L],
    .groups   = "drop"
  ) |>
  dplyr::mutate(StatusSex = paste(Condition, Sex, sep = "_"))

if (nrow(df_scores_age) > 0) {
  p_sen_age <- ggplot(df_scores_age,
                      aes(x = Age, y = Score, color = StatusSex)) +
    geom_point(size = 4) +
    geom_smooth(method = "lm", se = TRUE, alpha = 0.15,
                aes(group = 1), color = "grey40") +
    geom_text_repel(aes(label = SampleID), size = 3) +
    scale_color_manual(values = ComboCols) +
    facet_wrap(~ celltype, scales = "free_y") +
    labs(title    = "T-cell Senescence Score vs Age (donors with known age)",
         subtitle = "Unici campioni con età nota — n troppo basso per inferenza causale",
         x = "Age (years)", y = "T_senescent Score") +
    MyTheme + theme(aspect.ratio = 1)
  save_fig(p_sen_age, "Fig9_Senescence_vs_Age", w = 12, h = 8)
}

pdf(file.path(OUT_DIR, "Fig10_UMAP_SASP_Score.pdf"), width = 18, height = 5)
print(
  FeaturePlot(merged_seurat, features = "Sen_SASP",
              split.by = "StatusSex", order = TRUE,
              pt.size = 0.08, cols = c("grey92", "#8B1C2E")) &
    MyTheme & theme(aspect.ratio = 1)
)
dev.off()
message("  → Immunosenescenza completata.")


# ==============================================================================
# SEZ. 12: CELLCHAT
# ==============================================================================

message("\n--- Sezione 12: CellChat ---")

run_cellchat <- function(seurat_obj, group_by = "celltype",
                         min_cells = 10, downsample_n = 8000,
                         seed = GLOBAL_SEED) {
  set.seed(seed)
  if (ncol(seurat_obj) > downsample_n)
    seurat_obj <- seurat_obj[, sample(ncol(seurat_obj), downsample_n)]
  seurat_obj@meta.data[[group_by]] <-
    droplevels(factor(seurat_obj@meta.data[[group_by]]))
  Idents(seurat_obj) <- seurat_obj@meta.data[[group_by]]
  keep <- names(table(Idents(seurat_obj)))[table(Idents(seurat_obj)) >= min_cells]
  seurat_obj <- subset(seurat_obj, idents = keep)
  seurat_obj@meta.data[[group_by]] <-
    droplevels(factor(seurat_obj@meta.data[[group_by]]))
  Idents(seurat_obj) <- seurat_obj@meta.data[[group_by]]
  cc <- createCellChat(object = seurat_obj, group.by = group_by)
  cc@DB <- CellChatDB.human
  cc <- cc |>
    subsetData() |>
    identifyOverExpressedGenes() |>
    identifyOverExpressedInteractions() |>
    computeCommunProb() |>
    filterCommunication(min.cells = min_cells) |>
    computeCommunProbPathway() |>
    aggregateNet()
  return(cc)
}

cellchat_healthy_F <- run_cellchat(subset(merged_seurat, Condition == "Healthy"       & Sex == "F"))
cellchat_healthy_M <- run_cellchat(subset(merged_seurat, Condition == "Healthy"       & Sex == "M"))
cellchat_perio_F   <- run_cellchat(subset(merged_seurat, Condition == "Periodontitis" & Sex == "F"))
cellchat_perio_M   <- run_cellchat(subset(merged_seurat, Condition == "Periodontitis" & Sex == "M"))

# Calcola centralità — DEVE avvenire PRIMA di mergeCellChat
# (netAnalysis_signalingRole_heatmap richiede i slot di centralità già popolati)
message("  Calcolo centralita' di rete...")
cellchat_healthy_F <- netAnalysis_computeCentrality(cellchat_healthy_F)
cellchat_healthy_M <- netAnalysis_computeCentrality(cellchat_healthy_M)
cellchat_perio_F   <- netAnalysis_computeCentrality(cellchat_perio_F)
cellchat_perio_M   <- netAnalysis_computeCentrality(cellchat_perio_M)

saveRDS(cellchat_healthy_F, file.path(OUT_DIR, "CellChat_Healthy_F.rds"))
saveRDS(cellchat_healthy_M, file.path(OUT_DIR, "CellChat_Healthy_M.rds"))
saveRDS(cellchat_perio_F,   file.path(OUT_DIR, "CellChat_Perio_F.rds"))
saveRDS(cellchat_perio_M,   file.path(OUT_DIR, "CellChat_Perio_M.rds"))

cellchat_H <- mergeCellChat(list(F = cellchat_healthy_F, M = cellchat_healthy_M),
                            add.names = c("F", "M"))
cellchat_P <- mergeCellChat(list(F = cellchat_perio_F,   M = cellchat_perio_M),
                            add.names = c("F", "M"))

make_inter_bar <- function(cc_merged, title_str) {
  xd <- compareInteractions(cc_merged, show.legend = FALSE)@data
  ggplot(xd, aes(x = dataset, y = count, fill = dataset)) +
    geom_col(width = 0.5) +
    geom_label(aes(label = count), fill = "white", size = 5) +
    scale_fill_manual(values = SexCols) +
    scale_y_continuous(expand = c(0, 0), limits = c(0, max(xd$count) * 1.25)) +
    labs(x = "", y = "N interactions", title = title_str) +
    MyTheme + theme(legend.position = "none")
}
save_fig(
  make_inter_bar(cellchat_H, "Healthy: F vs M") +
    make_inter_bar(cellchat_P, "Periodontitis: F vs M"),
  "Fig11_CellChat_N_Interactions", w = 10, h = 5
)

a_rn <- rankNet(cellchat_P, mode = "comparison", stacked = TRUE,
                do.stat = TRUE, title = "Periodontitis", color.use = SexCols)
b_rn <- rankNet(cellchat_H, mode = "comparison", stacked = TRUE,
                do.stat = TRUE, title = "Healthy",       color.use = SexCols)
foo <- bind_rows(a_rn@data |> mutate(title = "Periodontitis"),
                 b_rn@data |> mutate(title = "Healthy"))
foo$name <- as.character(foo$name)
p_ranknet <- ggplot(foo, aes(x = contribution,
                             y = reorder_within(name, contribution.scaled, title),
                             fill = group)) +
  geom_bar(stat = "identity", position = "fill") +
  facet_wrap(~ title, scales = "free_y") +
  scale_y_reordered() +
  scale_fill_manual(values = SexCols) +
  geom_vline(xintercept = 0.5, linetype = "dashed", color = "grey40") +
  labs(x = "Relative information flow", y = NULL, fill = "Sex") +
  MyTheme + theme(axis.text.y = element_text(size = 8))
save_fig(p_ranknet, "Fig12_CellChat_RankNet", w = 12, h = 10)

pathways_common <- union(cellchat_perio_F@netP$pathways,
                         cellchat_perio_M@netP$pathways)
pdf(file.path(OUT_DIR, "Fig13_CellChat_SignalingRole_Heatmap.pdf"), w = 16, h = 8)
draw(
  netAnalysis_signalingRole_heatmap(cellchat_perio_F, pattern = "outgoing",
                                    signaling = pathways_common,
                                    title = "Outgoing — Periodontitis F") +
    netAnalysis_signalingRole_heatmap(cellchat_perio_M, pattern = "outgoing",
                                      signaling = pathways_common,
                                      title = "Outgoing — Periodontitis M")
)
dev.off()

pdf(file.path(OUT_DIR, "Fig14_CellChat_Bubble.pdf"), w = 14, h = 10)
netVisual_bubble(cellchat_P,
                 sources.use = c("Monocytes", "NK cells"),
                 targets.use = c("CD4+ T cells", "CD8+ T cells", "B cells"),
                 comparison = c(1, 2), remove.isolate = TRUE, angle.x = 45)
dev.off()

pathways_plot <- intersect(
  c("MHC-I", "MHC-II", "RESISTIN", "LIGHT", "CCL", "CXCL"),
  union(cellchat_perio_F@netP$pathways, cellchat_perio_M@netP$pathways)
)
if (length(pathways_plot) > 0) {
  pdf(file.path(OUT_DIR, "Fig15_CellChat_Pathway_Circles.pdf"),
      w = 10, h = 5 * length(pathways_plot))
  par(mfrow = c(length(pathways_plot), 2), mar = c(2, 2, 4, 2))
  for (path in pathways_plot) {
    lo <- list()
    if (path %in% cellchat_perio_F@netP$pathways) lo <- c(lo, list(cellchat_perio_F))
    if (path %in% cellchat_perio_M@netP$pathways) lo <- c(lo, list(cellchat_perio_M))
    w_max <- getMaxWeight(lo, slot.name = "netP", attribute = path)
    if (path %in% cellchat_perio_F@netP$pathways) {
      netVisual_aggregate(cellchat_perio_F, signaling = path, layout = "circle",
                          edge.weight.max = w_max, edge.width.max = 8)
      mtext(paste("F —", path), side = 3, line = 1, cex = 1, font = 2, col = SexCols["F"])
    } else {
      plot.new(); text(0.5, 0.5, "Not active in F", cex = 1, col = "grey50")
    }
    if (path %in% cellchat_perio_M@netP$pathways) {
      netVisual_aggregate(cellchat_perio_M, signaling = path, layout = "circle",
                          edge.weight.max = w_max, edge.width.max = 8)
      mtext(paste("M —", path), side = 3, line = 1, cex = 1, font = 2, col = SexCols["M"])
    } else {
      plot.new(); text(0.5, 0.5, "Not active in M", cex = 1, col = "grey50")
    }
  }
  dev.off()
}
# [R2-E] Stabilita' delle vie sesso-esclusive su piu' seed (Revisore 2)
# Le vie "esclusive" (es. CD160/BTLA/ANNEXIN) dipendono da un singolo downsample.
# Qui ripetiamo downsample+inferenza su K seed e misuriamo la frequenza con cui
# ciascuna via risulta F-only / M-only / condivisa. Nota: computazionalmente pesante.
RUN_CELLCHAT_STABILITY <- TRUE
K_SEEDS <- 10
if (RUN_CELLCHAT_STABILITY) {
  message("  [R2-E] Stabilita' vie sesso-esclusive CellChat su ", K_SEEDS, " seed...")
  perio_F <- subset(merged_seurat, Condition == "Periodontitis" & Sex == "F")
  perio_M <- subset(merged_seurat, Condition == "Periodontitis" & Sex == "M")
  stab <- purrr::map_dfr(seq_len(K_SEEDS), function(k) {
    ccF <- tryCatch(run_cellchat(perio_F, seed = k), error = function(e) NULL)
    ccM <- tryCatch(run_cellchat(perio_M, seed = k), error = function(e) NULL)
    if (is.null(ccF) || is.null(ccM)) return(NULL)
    pF <- ccF@netP$pathways; pM <- ccM@netP$pathways
    tibble::tibble(
      seed    = k,
      pathway = union(pF, pM),
      in_F    = union(pF, pM) %in% pF,
      in_M    = union(pF, pM) %in% pM)
  })
  if (nrow(stab) > 0) {
    stab_summary <- stab |>
      dplyr::mutate(class = dplyr::case_when(
        in_F & !in_M ~ "F_only",
        in_M & !in_F ~ "M_only",
        TRUE         ~ "shared")) |>
      dplyr::count(pathway, class, name = "n") |>
      tidyr::complete(pathway, class = c("F_only", "M_only", "shared"),
                      fill = list(n = 0)) |>
      tidyr::pivot_wider(names_from = class, values_from = n, values_fill = 0) |>
      dplyr::mutate(n_seeds     = K_SEEDS,
                    freq_F_only = F_only / K_SEEDS,
                    freq_M_only = M_only / K_SEEDS)
    write_csv(stab_summary, file.path(OUT_DIR, "CellChat_Exclusivity_Stability_v7.csv"))
    message("  [R2-E] Stabilita' salvata: CellChat_Exclusivity_Stability_v7.csv")
    print(as.data.frame(dplyr::filter(stab_summary,
                                      pathway %in% c("CD160","BTLA","ANNEXIN","SIRP"))))
  }
}
message("  → CellChat completata.")


# ==============================================================================
# SEZ. 13: WITHIN-SEX DE (Perio vs Healthy per sesso) — [FIX-2]
# latent.vars = "Batch" incluso
# ==============================================================================

message("\n--- Sezione 13: Within-Sex DE Analysis [FIX-2] ---")
message("  [FIX-2] latent.vars='Batch' attivo nel within-sex MAST")

run_within_de <- function(seurat_obj, sex, ct,
                          min_cells = 15, test_use = "MAST") {
  cells <- colnames(seurat_obj)[
    seurat_obj$Sex == sex & seurat_obj$celltype == ct
  ]
  cond_present <- unique(seurat_obj$Condition[cells])
  if (!all(c("Healthy", "Periodontitis") %in% cond_present)) return(NULL)
  n_perio  <- sum(seurat_obj$Condition[cells] == "Periodontitis")
  n_healthy <- sum(seurat_obj$Condition[cells] == "Healthy")
  if (n_perio < min_cells || n_healthy < min_cells) return(NULL)
  
  cohort_in_subset <- unique(seurat_obj$Batch[cells])
  use_latent <- if (length(cohort_in_subset) > 1) "Batch" else NULL
  
  tryCatch({
    res <- FindMarkers(
      seurat_obj[, cells],
      ident.1         = "Periodontitis",
      ident.2         = "Healthy",
      group.by        = "Condition",
      test.use        = test_use,
      logfc.threshold = 0,
      min.pct         = 0.05,
      latent.vars     = use_latent,   # [FIX-2]
      verbose         = FALSE
    )
    res |>
      tibble::rownames_to_column("gene") |>
      mutate(Sex = sex, celltype = ct,
             cohort_corrected = !is.null(use_latent))
  }, error = function(e) {
    message(sprintf("    ERRORE within %s/%s: %s", sex, ct, e$message))
    NULL
  })
}

within_list <- list()
for (sex in c("F", "M")) {
  for (ct in cell_types) {
    within_list[[paste(sex, ct, sep = "__")]] <-
      run_within_de(merged_seurat, sex, ct)
  }
}

within_all <- bind_rows(Filter(Negate(is.null), within_list))

# [R2-B] FDR Benjamini-Hochberg per analisi (Sex x celltype) nel within-sex DE
within_all <- within_all |>
  group_by(Sex, celltype) |>
  mutate(FDR = p.adjust(p_val, method = "BH")) |>
  ungroup()
write_csv(within_all, file.path(OUT_DIR, "DE_WithinSex_PeriodontitisVsHealthy_v6.csv"))

mono_within <- within_all |>
  filter(celltype == "Monocytes") |>
  mutate(diffcolor = case_when(
    FDR < 0.05 & avg_log2FC >  0.25 ~ "Up in Perio",
    FDR < 0.05 & avg_log2FC < -0.25 ~ "Down in Perio",
    TRUE ~ "NS"
  ))

if (nrow(mono_within) > 0) {
  p_within_mono <- ggplot(mono_within,
                          aes(x = avg_log2FC,
                              y = pmin(-log10(FDR + 1e-300), 50))) +
    geom_point(aes(color = diffcolor), alpha = 0.4, size = 0.8) +
    scale_color_manual(values = c("Up in Perio"   = CondCols["Periodontitis"],
                                  "Down in Perio" = "steelblue",
                                  "NS"            = "grey85")) +
    geom_text_repel(
      data = mono_within |> filter(gene %in% genes_to_label | FDR < 1e-20),
      aes(label = gene), size = 3, max.overlaps = 15, color = "black"
    ) +
    facet_wrap(~ Sex) +
    geom_vline(xintercept = c(-0.25, 0.25), linetype = "dotted", color = "grey50") +
    geom_hline(yintercept = -log10(0.05), linetype = "dotted", color = "grey50") +
    labs(title    = "Within-Sex: Perio vs Healthy in Monocytes (Batch-corrected)",
         subtitle = "latent.vars='Batch' | -log10(FDR) capped a 50",
         x = "log2 FC (Perio vs Healthy)", y = "-log10(FDR) [cap 50]") +
    MyTheme + theme(aspect.ratio = 1)
  save_fig(p_within_mono, "Fig16_WithinSex_Monocytes", w = 10, h = 7)
}
message("  → Within-sex DE completata.")


# ==============================================================================
# SEZ. 14: SALVATAGGIO FINALE
# ==============================================================================

message("\n--- Sezione 14: Salvataggio finale ---")

saveRDS(merged_seurat, file.path(OUT_DIR, "PBMC_SexDimorphism_Final_v6.rds"))

sink(file.path(OUT_DIR, "session_info_Step4_v6.txt"))
cat("Pipeline Step4 v6.0 — PBMC Sex Dimorphism\n")
cat("Data:", format(Sys.time(), "%Y-%m-%d %H:%M"), "\n")
cat("Fix applicati:\n")
cat("  [FIX-1] MAST latent.vars=Batch (Sez.9)\n")
cat("  [FIX-2] MAST within-sex latent.vars=Batch (Sez.13)\n")
cat("  [FIX-3] Composizione batch-balanced (Sez.5)\n")
cat("  [FIX-4] LME include Batch (Sez.11)\n\n")
print(sessionInfo())
sink()

message("================================================================")
message("STEP 4 v6.0 COMPLETATO")
message(paste("Output:", OUT_DIR))
message("CSV principali generati:")
message("  DE_CellType_Specific_SexEffect_v6.csv   ← MAST + Batch [FIX-1]")
message("  DE_WithinSex_PeriodontitisVsHealthy_v6.csv ← within + Batch [FIX-2]")
message("  Immunosenescence_LME_v6.csv             ← LME + Batch [FIX-4]")
message("  QC_CohortImbalance_per_StatusSex.csv    ← documentazione sbilanciamento")
message("================================================================")