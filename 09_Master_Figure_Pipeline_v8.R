# [2026-11-15] Percorsi aggiornati alla nuova struttura delle cartelle (vedi 00_LEGGIMI). Nessun'altra modifica.
# [2026-11-15 bis] Input e output in 04_Results_v8 (oggetto v8: 25 donatori unici). La covariata tecnica e' il lotto di
#                  allineamento "Batch" (prima "Cohort"): la sostituzione e' stata fatta in tutto lo script.
# ==============================================================================
# v8 (15 nov 2026) - correzioni dal lab meeting del 14/10/2026. NON ancora eseguito sui dati reali.
#   [LM-1] Palette unica di progetto: F #F88B9D, M #8ECEFD, Healthy #C7E9B4, Periodontitis #8C5383.
#          Le scale di z-score usano verde petrolio/marrone, per non confondersi con sesso e malattia.
#   [LM-2] Fig 1: tolto il pannello N donatori; nuovo ordine A workflow, B UMAP, C conteggi, D heatmap;
#          UMAP con etichette di condizione a sinistra; asse Y "Absolute cell count (x10^3)";
#          heatmap con F/M in grassetto e Younger/Older in corsivo; traiettorie con legenda a 4 voci,
#          spostate nei supplementari; caratteri uniformati (FS).
#   [LM-3] Pannelli 2A/2B/2C: disattivati qui (RUN_LEGACY_FIG2ABC), sostituiti da Step9 (selezione dei
#          geni corretta e a livello di donatore). I calcoli DE e i CSV restano invariati.
#   [LM-4] GO 2D/2E: la dimensione del punto era il n. di sessi in cui il termine e' arricchito (1 o 2),
#          cioe' la stessa informazione del colore: per questo comparivano solo due dimensioni.
#          Ora la dimensione e' il n. di geni DE nel termine. In piu' l'arricchimento usa come
#          universo i geni testati in quel sesso x tipo cellulare (GO_USE_TESTED_UNIVERSE).
#   [LM-5] Sottoclustering T -> figura supplementare: prima CD4 (A,B) poi CD8 (C,D); Slingshot opzionale.
#   [LM-6] CellChat 4C/4D: flusso relativo F vs M (barre al 100%) + flusso assoluto in scala log.
# ==============================================================================
# ==============================================================================
# STEP 8 — MASTER FIGURE PIPELINE (bozza di Sara)  —  v8
# PBMC scRNA-seq: Sexual Dimorphism in Periodontitis  |  Target: Cell Reports Medicine
# Ottimizzata per Apple M4 Max (16 core / 128 GB)  —  MEMORY-SAFE, pronta per copy-paste
# ==============================================================================
#
# NOTA METODOLOGICA GLOBALE
#   I confronti sono SEMPRE due: Healthy vs Periodontitis  E  F vs M.
#   Questa doppia logica e' applicata in tutte le figure.
#
# STRUTTURA FIGURE (dal PDF di Sara — seguita pannello per pannello)
#   FIG 1  A workflow(placeholder) | B N donatori/gruppo | C N cellule/subtype per sesso
#          (facet Healthy/Perio, ASSE Y CONDIVISO) | D UMAP 2x2 (Sex x Cond) per SUBTYPE fini
#          (naive/effettrici/memoria + M1/M2, Treg, Th17) | E heatmap frequenze fasce eta'
#          SURROGATA (H/P separati, giovani vs vecchi affiancati per sesso) |
#          F traiettorie immuno-aging: 4 linee (rosa/azzurro=sesso, continua/tratteggiata=H/P) + p globale.
#   FIG 2  A heatmap: 15 top-DEG up-in-F + 15 up-in-M (selezione POOLED su H+P), righe=geni,
#          colonne=tipi cellulari, facet_grid(Sex~Cond) | B bubble: geni top-15 da confronto
#          Healthy-vs-Perio; size=|log2FC(H vs P)|; fill=direzione sesso (azzurro M / rosa F);
#          stroke=FDR(H vs P)<0.05 | C due Venn (Healthy M-vs-F, Perio M-vs-F) |
#          D-E GO up(D)/down(E) Healthy-vs-Perio per sesso; colore=specificita' sesso
#          (azzurro M / rosa F / grigio uguale); size=n. GO term; solo TOP-15 GO.
#   FIG 3  CD8+ in PERIO only: A UMAP per sesso (7 sottotipi), B dotplot (4 gruppi), E trajectory |
#          CD4+ in PERIO only: C UMAP per sesso (11 sottotipi), D dotplot (4 gruppi), F trajectory.
#   FIG 4  CellChat: A-B network globali | C-D rankNet F-vs-M (Healthy/Perio) |
#          E-F pathway sesso-esclusivi (circle robusti + fallback).
#
# DECISIONI: [D1] input v6; [D2] subclustering+forzatura marker (res=1.0);
#   [D3] eta'=surrogato trascrittomico (+ SFig eta' reale n=8); [D4] velocity->Slingshot;
#   [D5] batch-balanced/cohort-corrected; [D6] Propeller+pseudobulk; [D7] unico script, PDF+TIFF 300dpi.
#
# RIFERIMENTI (letti e recepiti)
#   Sopena-Rios M. et al. Nat Aging 2026;6:932-949. doi:10.1038/s43587-026-01099-x
#     -> proporzioni donor-level vs eta', traiettorie immuno-aging, GO per specificita' di sesso
#        (Both/Female/Male-specific): base concettuale di Fig 1F e Fig 2D-E.
#   Tietscher S. et al. Nat Commun 2023;14:98. doi:10.1038/s41467-022-35238-w
#     -> subclustering graph-based + annotazione a marker (CD8 exhausted PDCD1/LAG3, Tfh, Treg);
#        CellChat con estrazione dei pathway significativi in un solo gruppo (Fig 4C-F, min.cells=10).
#   Aging clock: Zhu 2023 Sci Adv (eabq7599); scAgeClock npj Aging 2026.
#   SenMayo: Saul 2022 Nat Commun 13:4827.  Propeller: Phipson 2022.  Slingshot: Street 2018.
# ==============================================================================


# ==============================================================================
# SEZ. 0 — LIBRERIE + OTTIMIZZAZIONE M4 MAX (MEMORY-SAFE)
# ==============================================================================
suppressPackageStartupMessages({
  library(Seurat); library(tidyverse); library(scCustomize)
  library(SingleR); library(celldex); library(edgeR); library(speckle)
  library(clusterProfiler); library(msigdbr); library(org.Hs.eg.db); library(AnnotationDbi)
  library(ComplexHeatmap); library(circlize)
  library(ggrepel); library(patchwork); library(ggpubr); library(rstatix); library(tidytext); library(scales)
  library(slingshot); library(SingleCellExperiment); library(CellChat)
  library(future)
  if (!requireNamespace("ggvenn", quietly = TRUE)) message("NB: installare 'ggvenn' per Fig 2C")
})
select <- dplyr::select; filter <- dplyr::filter; rename <- dplyr::rename
mutate <- dplyr::mutate; count <- dplyr::count; arrange <- dplyr::arrange; slice <- dplyr::slice
if ("alabaster.base" %in% loadedNamespaces()) try(unloadNamespace("alabaster.base"), silent = TRUE)

# IMPORTANTE: NON usare plan(multisession, workers>1): copierebbe l'oggetto Seurat in ogni
# sessione -> esplosione RAM. Su Apple Silicon la velocita' arriva dal BLAS multi-thread
# (Accelerate) DENTRO un solo processo.
N_THREADS <- 10L
plan(sequential)
options(future.globals.maxSize = 8 * 1024^3, future.rng.onMisuse = "ignore")
try(data.table::setDTthreads(N_THREADS), silent = TRUE)
Sys.setenv(OMP_NUM_THREADS = N_THREADS, VECLIB_MAXIMUM_THREADS = N_THREADS, OPENBLAS_NUM_THREADS = N_THREADS)
if (requireNamespace("RhpcBLASctl", quietly = TRUE)) {
  RhpcBLASctl::blas_set_num_threads(N_THREADS); RhpcBLASctl::omp_set_num_threads(N_THREADS)
} else message("NB: 'RhpcBLASctl' consigliato per il threading BLAS su M4 Max.")
invisible(gc())

GLOBAL_SEED <- 2024; set.seed(GLOBAL_SEED)
SUBCLUSTER_RES <- 1.0                                   # [FIX] risoluzione alzata 0.6 -> 1.0

BASE     <- "./"
OUT_DIR  <- file.path(BASE, "04_Results_v8")
FIG_DIR  <- file.path(OUT_DIR, "Figures_Sara")
SFIG_DIR <- file.path(FIG_DIR, "Supplementary")
CACHE    <- file.path(OUT_DIR, "cache_step8")
for (d in c(OUT_DIR, FIG_DIR, SFIG_DIR, CACHE)) dir.create(d, showWarnings = FALSE, recursive = TRUE)
RDS_CANDIDATES <- file.path(OUT_DIR, c("PBMC_SexDimorphism_Final_v6.rds", "PBMC_Annotated_v6.rds"))
RDS_PATH <- RDS_CANDIDATES[file.exists(path.expand(RDS_CANDIDATES))][1]
if (is.na(RDS_PATH)) stop("Nessun RDS di input trovato in: ", OUT_DIR)
FIG2_COL <- "celltype"   # colonne di Fig 2A/2B/2D-E (tipi principali, come le immagini della bozza)


# ==============================================================================
# SEZ. 1 — TEMA E PALETTE
# ==============================================================================
MyTheme <- theme(
  panel.background = element_rect(fill = "white", colour = NA),
  panel.border     = element_rect(colour = "black", fill = NA, linewidth = 0.5),
  text = element_text(family = "Helvetica"),
  axis.text = element_text(colour = "black", size = 10),
  axis.title = element_text(colour = "black", face = "bold"),
  panel.grid = element_blank(), legend.key = element_blank(), legend.background = element_blank(),
  strip.background = element_rect(fill = "grey95", colour = "black", linewidth = 0.4),
  strip.text = element_text(face = "bold", size = 11))
# [LM-1] palette unica di progetto (color-blind safe)
SexCols   <- c("F"="#F88B9D","M"="#8ECEFD")                     # Female / Male
CondCols  <- c("Healthy"="#C7E9B4","Periodontitis"="#8C5383")   # sani / malati
# 4 gruppi: il colore indica il sesso; la condizione e' data da tratto, posizione o contorno
ComboCols <- c("Healthy_M"=SexCols[["M"]],"Healthy_F"=SexCols[["F"]],"Periodontitis_M"=SexCols[["M"]],"Periodontitis_F"=SexCols[["F"]])
GRP4_COL  <- c("Healthy M"=SexCols[["M"]],"Healthy F"=SexCols[["F"]],"Periodontitis F"=SexCols[["F"]],"Periodontitis M"=SexCols[["M"]])
GRP4_LTY  <- c("Healthy M"="solid","Healthy F"="solid","Periodontitis F"="dashed","Periodontitis M"="dashed")
ZLOW <- "#01665E"; ZHIGH <- "#8C510A"                           # scala divergente neutra per gli z-score
FS <- 8                                                          # [LM-2] dimensione unica del testo degli assi
RUN_LEGACY_FIG2ABC   <- FALSE   # [LM-3] TRUE = rigenera anche i vecchi pannelli 2A/2B/2C (selezione geni errata)
GO_USE_TESTED_UNIVERSE <- TRUE  # [LM-4] universo GO = geni testati (FALSE = comportamento v7)
RUN_SLINGSHOT_PANELS <- FALSE   # [LM-5] TRUE = genera anche le traiettorie Slingshot
CondLty   <- c("Healthy"="solid","Periodontitis"="dashed")     # continua / tratteggiata
# gradiente dimorfismo sesso: azzurro (up in M) -> bianco (0) -> rosa (up in F)
sex_grad <- scale_fill_gradient2(low = SexCols[["M"]], mid = "white", high = SexCols[["F"]],
                                 midpoint = 0, name = "log2FC (F vs M)")
sub_palette <- function(n) scCustomize::DiscretePalette_scCustomize(num_colors = max(n,3), palette = "polychrome")[seq_len(n)]


# ==============================================================================
# SEZ. 2 — UTILITY
# ==============================================================================
save_fig <- function(p, filename, w = 12, h = 9, dpi = 300, dir = FIG_DIR) {
  ggsave(file.path(dir, paste0(filename, ".pdf")),  plot = p, width = w, height = h, units = "in")
  ggsave(file.path(dir, paste0(filename, ".tiff")), plot = p, width = w, height = h, units = "in",
         dpi = dpi, compression = "lzw"); invisible(p)
}
donor_proportions <- function(obj, col) {
  obj@meta.data |> group_by(SampleID, Sex, Condition, Batch, .data[[col]]) |> tally() |>
    group_by(SampleID) |> mutate(prop = n/sum(n)*100) |> ungroup() |>
    complete(nesting(SampleID, Sex, Condition, Batch), !!rlang::sym(col), fill = list(n=0, prop=0)) |>
    mutate(StatusSex = paste(Condition, Sex, sep="_"))
}
force_annotate_by_markers <- function(obj, marker_sets, cluster_col = "sub_clusters", min_genes = 3, seed = GLOBAL_SEED) {
  present <- rownames(obj)
  sets_ok <- Filter(function(g) length(intersect(g, present)) >= min_genes, marker_sets)
  if (length(sets_ok) == 0) stop("Nessun marker set con geni sufficienti.")
  score_names <- character(0)
  for (nm in names(sets_ok)) {
    g <- intersect(sets_ok[[nm]], present)
    obj <- AddModuleScore(obj, features = list(g), name = paste0("MS_", make.names(nm), "_"),
                          seed = seed, ctrl = min(50, length(present)-1), nbin = 20)
    score_names[nm] <- paste0("MS_", make.names(nm), "_1")
  }
  md <- obj@meta.data; cl <- as.character(md[[cluster_col]])
  mbc <- sapply(score_names, function(sc) tapply(md[[sc]], cl, mean, na.rm = TRUE)); colnames(mbc) <- names(score_names)
  lab <- setNames(colnames(mbc)[max.col(mbc, "first")], rownames(mbc))
  pc <- lab[cl]; names(pc) <- colnames(obj); pc
}
subcluster_lineage <- function(obj, cells, marker_sets, res = SUBCLUSTER_RES, reduction = "scvi", dims = 1:30, seed = GLOBAL_SEED) {
  sub <- obj[, cells]
  red <- if (reduction %in% names(sub@reductions)) reduction
  else if ("harmony" %in% names(sub@reductions)) "harmony" else "pca"
  if (red == "pca" && !("pca" %in% names(sub@reductions)))
    sub <- sub |> NormalizeData(verbose=FALSE) |> FindVariableFeatures(nfeatures=2000, verbose=FALSE) |>
    ScaleData(verbose=FALSE) |> RunPCA(npcs=30, seed.use=seed, verbose=FALSE)
  sub <- NormalizeData(sub, verbose=FALSE)
  sub <- FindNeighbors(sub, reduction=red, dims=dims, verbose=FALSE)
  sub <- FindClusters(sub, resolution=res, random.seed=seed, verbose=FALSE)
  sub$sub_clusters <- sub$seurat_clusters
  sub <- tryCatch(RunUMAP(sub, reduction=red, dims=dims, seed.use=seed, verbose=FALSE,
                          reduction.name="umap_sub", reduction.key="subUMAP_"), error=function(e) sub)
  sub$subtype <- factor(force_annotate_by_markers(sub, marker_sets, "sub_clusters"))
  sub
}
# applica le etichette "display" richieste da Sara e scarta le cellule fuori-lista [FIX 3, opzione b]
apply_display <- function(sub, map) {
  sub$subtype_disp <- unname(map[as.character(sub$subtype)])
  sub <- sub[, !is.na(sub$subtype_disp)]
  sub$subtype_disp <- factor(sub$subtype_disp, levels = unique(unname(map)))
  sub
}
# DotPlot raggruppato (x=subtype, y=gene) facettato per gruppo
grouped_dotplot <- function(sub, features, group_col = "subtype_disp", split_col = "StatusSex", title = "") {
  features <- intersect(features, rownames(sub)); if (length(features) < 2) return(NULL)
  df <- FetchData(sub, vars = c(features, group_col, split_col), layer = "data")
  long <- df |> pivot_longer(all_of(features), names_to="gene", values_to="expr") |>
    group_by(.data[[split_col]], .data[[group_col]], gene) |>
    summarise(avg = mean(expm1(expr)), pct = mean(expr>0)*100, .groups="drop") |>
    group_by(gene) |> mutate(avg_s = as.numeric(scale(log1p(avg)))) |> ungroup()
  long$gene <- factor(long$gene, levels = features)
  ggplot(long, aes(.data[[group_col]], gene, size = pct, colour = avg_s)) +
    geom_point() + facet_wrap(vars(.data[[split_col]]), nrow = 1) +
    scale_colour_gradient2(low=ZLOW, mid="grey90", high=ZHIGH, name="Expr (z)") +
    scale_size(range=c(0,6), name="% cellule") + labs(title=title, x=NULL, y=NULL) +
    MyTheme + theme(axis.text.x = element_text(angle=90, hjust=1, vjust=.5, size=7))
}
# Slingshot robusto (SCE corretto + log errori) [FIX 3E/3F]
run_slingshot <- function(sub, reduction = "umap_sub", cluster_col = "subtype_disp") {
  red <- if (reduction %in% names(sub@reductions)) reduction else "umap"
  emb <- Embeddings(sub, red)[, 1:2]; cl <- as.character(sub@meta.data[[cluster_col]]); sx <- as.character(sub$Sex)
  keep <- !is.na(cl); emb <- emb[keep,,drop=FALSE]; cl <- cl[keep]; sx <- sx[keep]
  if (length(unique(cl)) < 2 || nrow(emb) < 50) { message("   Slingshot: <2 cluster o poche cellule -> salto."); return(NULL) }
  sce <- SingleCellExperiment(assays = list(counts = matrix(0, nrow = 1, ncol = nrow(emb))))
  reducedDims(sce) <- list(DR = emb); colData(sce)$cl <- cl; colData(sce)$Sex <- sx
  tryCatch(slingshot(sce, clusterLabels = "cl", reducedDim = "DR"),
           error = function(e) { message("   Slingshot errore: ", conditionMessage(e)); NULL })
}
plot_trajectory <- function(sce, palette, title) {
  emb <- reducedDims(sce)$DR
  dfE <- data.frame(UMAP_1 = emb[,1], UMAP_2 = emb[,2], subtype = sce$cl, Sex = sce$Sex)
  p <- ggplot(dfE, aes(UMAP_1, UMAP_2, colour = subtype)) +
    geom_point(size=.25, alpha=.45) + scale_colour_manual(values = palette) +
    facet_wrap(~ Sex) + labs(title = title, x="UMAP 1", y="UMAP 2") +
    MyTheme + theme(aspect.ratio = 1)
  for (cv in slingCurves(sce)) {
    cw <- as.data.frame(cv$s[cv$ord, 1:2]); colnames(cw) <- c("UMAP_1","UMAP_2")
    p <- p + geom_path(data = cw, aes(UMAP_1, UMAP_2), inherit.aes = FALSE, linewidth = .9, colour = "black")
  }
  p
}
# FindMarkers cohort-corrected con progress
de_run <- function(obj, ident.1, ident.2, group, latent, tag) {
  n1 <- sum(obj@meta.data[[group]] == ident.1); n2 <- sum(obj@meta.data[[group]] == ident.2)
  message(sprintf("     %-30s | %s=%d %s=%d", tag, ident.1, n1, ident.2, n2))
  if (n1 < 15 || n2 < 15) { message("        -> skip (poche cellule)"); return(NULL) }
  tryCatch(FindMarkers(obj, ident.1=ident.1, ident.2=ident.2, group.by=group, test.use="MAST",
                       logfc.threshold=0, min.pct=0.05, latent.vars=latent, verbose=FALSE) |>
             tibble::rownames_to_column("gene"),
           error = function(e) { message("        -> errore MAST: ", conditionMessage(e)); NULL })
}


# ==============================================================================
# SEZ. 3 — CARICAMENTO + RIDUZIONE MEMORIA
# ==============================================================================
message("\n=== SEZ. 3: Caricamento ===")
merged <- readRDS(path.expand(RDS_PATH))
stopifnot(all(c("Sex","Condition","Batch","SampleID","celltype") %in% colnames(merged@meta.data)))
merged$StatusSex <- factor(paste(merged$Condition, merged$Sex, sep="_"), levels = names(ComboCols))
DefaultAssay(merged) <- "RNA"
merged <- tryCatch(JoinLayers(merged), error=function(e) merged)
merged <- NormalizeData(merged, verbose=FALSE)
keep_red <- intersect(c("scvi","umap","harmony","pca"), names(merged@reductions))
merged <- tryCatch(DietSeurat(merged, assays="RNA", dimreducs=keep_red), error=function(e) merged)
invisible(gc())
message("  Cellule: ", ncol(merged), " | oggetto: ", format(object.size(merged), units="GB"))
donor_tbl <- merged@meta.data |> select(SampleID, Sex, Condition, Batch, StatusSex, any_of("Age")) |> distinct()
print(with(donor_tbl, table(Condition, Sex)))


# ==============================================================================
# SEZ. 4 — MARKER SETS + liste dotplot + mappe display
# ==============================================================================
MARKERS <- list()
MARKERS$CD8 <- list(
  "CD8 naive"=c("CCR7","SELL","TCF7","LEF1","IL7R","LRRN3"),
  "CD8 central memory"=c("CCR7","IL7R","TCF7","LTB","CD27","CD28"),
  "CD8 effector memory"=c("GZMK","CCL5","CXCR3","KLRG1","CD44"),
  "CD8 cytotoxic/effector"=c("NKG7","GNLY","PRF1","GZMB","GZMH","CST7","FGFBP2"),
  "CD8 exhausted"=c("PDCD1","LAG3","TIGIT","HAVCR2","TOX","CTLA4","ENTPD1"),
  "CD8 IFN-stimulated"=c("ISG15","IFIT1","IFIT3","MX1","OAS1","IFI6","IRF7"),
  "CD8 proliferating"=c("MKI67","TOP2A","STMN1","TYMS","PCNA"),
  "MAIT-like"=c("SLC4A10","KLRB1","TRAV1-2","IL7R","RORA"),
  "gdT"=c("TRDC","TRGC1","TRGC2","TRDV2"))
MARKERS$CD4 <- list(
  "CD4 naive"=c("CCR7","SELL","TCF7","LEF1","IL7R","LRRN3"),
  "CD4 central memory"=c("CCR7","IL7R","TCF7","LTB","CD27","CD28","PASK"),
  "CD4 effector memory"=c("GZMK","CCL5","CXCR3","KLRG1","CD44"),
  "CD4 activated/HLA-high"=c("CD69","CD40LG","HLA-DRA","HLA-DRB1","CD74","IL2RA"),
  "Th1-like"=c("TBX21","IFNG","CXCR3","STAT1","IL12RB2"),
  "Th2-like"=c("GATA3","IL4","IL5","IL13","CCR4"),
  "Th17-like"=c("RORC","IL17A","IL17F","CCR6","IL23R","KLRB1"),
  "Treg"=c("FOXP3","IL2RA","CTLA4","TIGIT","IKZF2","CCR8"),
  "Tfh-like"=c("CXCR5","ICOS","PDCD1","BCL6","IL21"),
  "CD4 cytotoxic"=c("NKG7","GNLY","GZMB","PRF1","CST7","CCL5"),
  "CD4 exhausted"=c("PDCD1","LAG3","TIGIT","HAVCR2","TOX","CTLA4"),
  "CD4 IFN-stimulated"=c("ISG15","IFIT1","IFIT3","MX1","OAS1","IFI6","IRF7"),
  "CD4 proliferating"=c("MKI67","TOP2A","STMN1","TYMS","PCNA"))
MARKERS$NK <- list(
  "CD56bright-like NK"=c("NCAM1","XCL1","XCL2","GZMK","KLRC1","IL7R"),
  "CD56dim cytotoxic NK"=c("FCGR3A","CX3CR1","PRF1","GZMB","GZMH","GNLY","NKG7"),
  "Activated NK"=c("IFNG","TNF","CCL3","CCL4","XCL1","XCL2","CD69"),
  "Cytotoxic NK"=c("NKG7","GNLY","PRF1","GZMB","GZMH","CST7","FGFBP2"),
  "Adaptive/memory-like NK"=c("FCGR3A","KLRC2","ZEB2","TBX21","PRDM1","B3GAT1"),
  "IFN-stimulated NK"=c("ISG15","IFIT1","IFIT3","MX1","OAS1","IFI6"),
  "Proliferating NK"=c("MKI67","TOP2A","STMN1","TYMS"))
MARKERS$Mono <- list(
  "Classical CD14+"=c("CD14","LST1","S100A8","S100A9","VCAN","FCN1","LYZ"),
  "Intermediate"=c("CD14","FCGR3A","MS4A7","LST1","HLA-DRA","CD74"),
  "Non-classical CD16+"=c("FCGR3A","MS4A7","CX3CR1","LILRB2","IFITM3"),
  "Inflammatory/M1-like"=c("IL1B","TNF","CXCL8","CCL2","CCL3","CCL4","NFKBIA","S100A8","S100A9"),
  "IFN-stimulated/M1-like"=c("ISG15","IFIT1","IFIT2","IFIT3","MX1","OAS1","IFI6","IRF7","STAT1","IRF1"),
  "Antigen-presenting/HLA-high"=c("HLA-DRA","HLA-DRB1","HLA-DPA1","HLA-DPB1","CD74","HLA-DQA1"),
  "RETN-high inflammatory"=c("RETN","S100A8","S100A9","LCN2","FCN1","VCAN"),
  "Chemokine/migratory"=c("CCL2","CCL3","CCL4","CXCL8","CCR2","CX3CR1"),
  "M2-like/resolving"=c("CD163","MRC1","MSR1","MAF","IL10","TGFB1","FOLR2"),
  "Lipid-associated/M2-like"=c("APOE","TREM2","C1QA","C1QB","C1QC","GPNMB","LPL"),
  "Proliferating monocytes"=c("MKI67","TOP2A","STMN1","TYMS"))
MARKERS$B <- list(
  "Naive B"=c("MS4A1","CD79A","CD79B","TCL1A","IGHD","IL4R"),
  "Memory B"=c("MS4A1","CD79A","CD27","TNFRSF13B","CD74"),
  "Class-switched memory B"=c("CD27","IGHG1","IGHG3","IGHA1","MS4A1"),
  "Activated B"=c("CD69","CD83","HLA-DRA","HLA-DRB1","CD86"),
  "Plasmablasts"=c("MZB1","JCHAIN","XBP1","IRF4","PRDM1","IGKC"))
MARKERS$DC <- list(
  "cDC1"=c("CLEC9A","XCR1","BATF3","IRF8","WDFY4"),
  "cDC2"=c("CD1C","FCER1A","CLEC10A","HLA-DRA","CD74"),
  "pDC"=c("LILRA4","GZMB","IRF7","TCF4","CLEC4C"),
  "LAMP3+ mature DC"=c("LAMP3","CCR7","FSCN1","CCL19","CD83"),
  "Activated/HLA-high DC"=c("HLA-DRA","HLA-DRB1","CD74","CD86","CD40"))

DOT_CD8 <- c("CCR7","SELL","TCF7","LEF1","IL7R","GZMK","NKG7","GNLY","GZMB","PRF1","PDCD1","LAG3","TIGIT","MKI67")
DOT_CD4 <- c("CCR7","SELL","TCF7","IL7R","CD69","CD40LG","HLA-DRA","CD74","FOXP3","IL2RA","CTLA4","CXCR5","ICOS","RORC","IL17A","NKG7","GNLY")

# mappe display (solo i sottotipi richiesti in figura; il resto viene scartato dal pannello)
CD8_MAP <- c("CD8 naive"="Naive","CD8 central memory"="Central memory","CD8 effector memory"="Effector memory",
             "CD8 cytotoxic/effector"="Cytotoxic","CD8 exhausted"="Exhausted","CD8 IFN-stimulated"="IFN-stimulated",
             "CD8 proliferating"="Proliferating")
CD4_MAP <- c("CD4 naive"="Naive","CD4 central memory"="Central memory","CD4 effector memory"="Effector memory",
             "CD4 activated/HLA-high"="Activated/HLA-high","Th1-like"="Th1","Th2-like"="Th2","Th17-like"="Th17",
             "Treg"="Tregs","CD4 cytotoxic"="Cytotoxic","CD4 proliferating"="Proliferating","Tfh-like"="Tfh-like")
LINEAGE_CT <- list(CD4="CD4+ T cells", CD8="CD8+ T cells", NK="NK cells", Mono="Monocytes", B="B cells", DC="Dendritic cells")


# ==============================================================================
# SEZ. 5 — SURROGATO DI ETA' TRASCRITTOMICA [D3]
# ==============================================================================
message("\n=== SEZ. 5: Surrogato di eta' trascrittomica ===")
SenMayo <- c("CCL2","CCL20","CCL3","CCL4","CCL5","CCL7","CCL8","CXCL1","CXCL10","CXCL12","CXCL2","CXCL8",
             "IL15","IL1A","IL1B","IL6","IL7","MMP9","SERPINE1","TNF","TNFRSF1A","TNFRSF1B","IGFBP3","IGFBP7",
             "TIMP1","TIMP2","VEGFA","ICAM1","PLAUR","CD9")
aging_sigs <- list(SenMayo=SenMayo,
                   Inflammaging=c("IL6","TNF","IL1B","IL18","CXCL10","IFNG","IL2"),
                   SASP=c("IL6","IL1B","TNF","CXCL8","MMP9","IGFBP3","SERPINE1","CXCL1"),
                   T_senescent=c("KLRG1","CX3CR1","GZMB","PRF1","FCGR3A","FGFBP2","PLAC8"),
                   Naive_loss=c("IL2RA","CD28","CCR7","TCF7","LEF1","SELL"))
for (nm in names(aging_sigs)) {
  g <- intersect(aging_sigs[[nm]], rownames(merged)); if (length(g) < 3) next
  merged <- AddModuleScore(merged, features=list(g), name=paste0("Age_",nm,"_"), seed=GLOBAL_SEED, nbin=20, ctrl=50)
  merged@meta.data[[paste0("Age_",nm)]] <- merged@meta.data[[paste0("Age_",nm,"_1")]]
  merged@meta.data[[paste0("Age_",nm,"_1")]] <- NULL; invisible(gc())
}
age_cols <- intersect(paste0("Age_", names(aging_sigs)), colnames(merged@meta.data))
zsc <- function(x) as.numeric(scale(x))
comb <- rowMeans(sapply(age_cols, function(cc){ v <- zsc(merged@meta.data[[cc]]); if (cc=="Age_Naive_loss") v <- -v; v }), na.rm=TRUE)
merged$TransAge_cell <- comb
transage_donor <- merged@meta.data |> group_by(SampleID, Sex, Condition, Batch, StatusSex) |>
  summarise(TransAge = mean(TransAge_cell, na.rm=TRUE), .groups="drop")
med_ta <- median(transage_donor$TransAge, na.rm=TRUE)
transage_donor <- transage_donor |> mutate(TransAge_bin = if_else(TransAge >= med_ta, "Older-like", "Younger-like"))
merged$TransAge_bin <- transage_donor$TransAge_bin[match(merged$SampleID, transage_donor$SampleID)]
write_csv(transage_donor, file.path(OUT_DIR, "TransAge_surrogate_donor_level.csv"))
message("  Surrogato per ", nrow(transage_donor), " donatori (mediana=", round(med_ta,3), ").")


# ==============================================================================
# SEZ. 6 — SUBCLUSTERING + ANNOTAZIONE (res = 1.0)
# ==============================================================================
message("\n=== SEZ. 6: Subclustering (res=", SUBCLUSTER_RES, ") ===")
lineage_objs <- list(); merged$subtype <- NA_character_
for (lin in names(LINEAGE_CT)) {
  cells <- colnames(merged)[merged$celltype == LINEAGE_CT[[lin]]]
  if (length(cells) < 100) { message("  [", lin, "] poche cellule — salto."); next }
  # [V8-10] il nome della cache contiene data e ora dell'oggetto di input: se l'oggetto viene rigenerato
  #         (per esempio dopo una nuova integrazione scVI) le vecchie cache non vengono piu' riusate
  cache_file <- file.path(CACHE, paste0("sub_", lin, "_res", SUBCLUSTER_RES, "_", format(file.mtime(path.expand(RDS_PATH)), "%Y%m%d%H%M"), ".rds"))
  if (file.exists(cache_file)) { sub <- readRDS(cache_file); message("  [", lin, "] da cache.")
  } else { message("  [", lin, "] subclustering di ", length(cells), " cellule...")
    sub <- subcluster_lineage(merged, cells, MARKERS[[lin]]); saveRDS(sub, cache_file) }
  lineage_objs[[lin]] <- sub
  merged$subtype[match(colnames(sub), colnames(merged))] <- as.character(sub$subtype)
  invisible(gc())
}
merged$subtype <- factor(merged$subtype)
saveRDS(merged, file.path(OUT_DIR, "PBMC_Subannotated_Sara.rds"))
message("  Subtype annotati: ", nlevels(merged$subtype))


# ==============================================================================
# SEZ. 7 — FIGURE 1
# ==============================================================================
message("\n=== SEZ. 7: FIGURE 1 ===")

## 1A placeholder workflow
p1a <- ggplot() + annotate("text", x=.5, y=.6, label="FIGURE 1A — Workflow PBMC & scRNA-seq", size=6, fontface="bold") +
  annotate("text", x=.5, y=.4, label="Schema da produrre in BioRender/Illustrator (placeholder)", size=4, colour="grey40") +
  theme_void() + xlim(0,1) + ylim(0,1)
save_fig(p1a, "Fig1A_Workflow_placeholder", 8, 4)

## 1B N donatori
n_don <- donor_tbl |> count(Condition, Sex, name="N")
p1b <- ggplot(n_don, aes(interaction(Condition, Sex, sep=" "), N, fill=paste(Condition, Sex, sep="_"))) +
  geom_col(width=.7, colour="black", linewidth=.3) + geom_text(aes(label=N), vjust=-.4, fontface="bold") +
  scale_fill_manual(values=ComboCols, guide="none") + scale_y_continuous(expand=expansion(mult=c(0,.15))) +
  labs(x=NULL, y="N donatori", title="Figure 1B — Popolazione studiata") +
  MyTheme + theme(axis.text.x=element_text(angle=30, hjust=1))
# [LM-2] pannello N donatori tolto dalla figura: non viene piu' salvato

## 1C N cellule per subtype per sesso — ASSE Y CONDIVISO [FIX]
cc_df <- merged@meta.data |> filter(!is.na(subtype)) |> count(subtype, Sex, Condition, name="n") |>
  group_by(subtype) |> mutate(tot=sum(n)) |> ungroup() |> mutate(subtype=fct_reorder(subtype, tot, .desc=TRUE))
p1c <- ggplot(cc_df, aes(subtype, n/1e3, fill=Sex)) + geom_col(width=.8) +
  facet_wrap(~ Condition, ncol=1) +                              # niente free_y -> Y condiviso
  scale_fill_manual(values=SexCols, name="Sex", labels=c(F="Female", M="Male")) +
  labs(x=NULL, y=expression(bold("Absolute cell count (" %*% 10^3 * ")")), title="Figure 1C - Cells per subtype, by sex (shared y axis)") +
  MyTheme + theme(axis.text.x=element_text(angle=90, hjust=1, vjust=.5, size=FS), axis.text.y=element_text(size=FS))
save_fig(p1c, "Fig1C_CellCounts_bySex_byCondition", 12, 8)

## 1D UMAP 2x2 per subtype fini (M1/M2/Th17 inclusi se annotati)
umap_df <- as.data.frame(Embeddings(merged,"umap")) |> setNames(c("UMAP_1","UMAP_2")) |>
  bind_cols(merged@meta.data |> select(subtype, Sex, Condition)) |> filter(!is.na(subtype))
lab_df <- umap_df |> group_by(subtype) |> summarise(UMAP_1=median(UMAP_1), UMAP_2=median(UMAP_2), .groups="drop")
p1d <- ggplot(umap_df, aes(UMAP_1, UMAP_2, colour=subtype)) +
  geom_point(size=.08, alpha=.15, show.legend=FALSE) +
  geom_text_repel(data=lab_df, aes(label=subtype), colour="black", size=2.4, bg.color="white", bg.r=.12, max.overlaps=50) +
  facet_grid(Condition ~ Sex, switch="y", labeller=labeller(Sex=c(F="Female", M="Male"))) +   # [LM-2] condizione a sinistra
  labs(title="Figure 1B - PBMC map by fine subtype", x="UMAP 1", y="UMAP 2") +
  MyTheme + theme(legend.position="none", aspect.ratio=1, strip.placement="outside",
                  axis.text=element_text(size=FS))
save_fig(p1d, "Fig1B_UMAP_Subtype_2x2", 13, 11)

## 1E heatmap frequenze per fasce eta' surrogata (H/P separati, young|old per sesso)
prop_e <- merged@meta.data |> filter(!is.na(subtype)) |>
  group_by(SampleID, Sex, Condition, Batch, TransAge_bin, subtype) |> tally() |>
  group_by(SampleID) |> mutate(prop=n/sum(n)*100) |> ungroup()
bb_e <- prop_e |> group_by(subtype, Condition, Sex, TransAge_bin, Batch) |>
  summarise(prop=mean(prop, na.rm=TRUE), .groups="drop") |>
  group_by(subtype, Condition, Sex, TransAge_bin) |> summarise(prop=mean(prop, na.rm=TRUE), .groups="drop") |>
  group_by(subtype) |> mutate(prop_z=as.numeric(scale(prop))) |> ungroup() |>
  mutate(AgeLab=factor(if_else(TransAge_bin=="Younger-like","Younger","Older"), levels=c("Younger","Older")))
# [LM-2] F/M in grassetto (strip), Younger/Older in corsivo (asse x); le due eta' restano affiancate per sesso
p1e <- ggplot(bb_e, aes(AgeLab, subtype, fill=prop_z)) + geom_tile(colour="white", linewidth=.3) +
  facet_grid(. ~ Condition + Sex) +
  scale_fill_gradient2(low=ZLOW, mid="white", high=ZHIGH, name="freq (z)") +
  labs(title="Figure 1D - Subtype frequencies by transcriptomic-age (surrogate) bin", x=NULL, y=NULL) +
  MyTheme + theme(axis.text.y=element_text(size=FS), axis.text.x=element_text(size=FS, face="italic"),
                  strip.text=element_text(face="bold"))
save_fig(p1e, "Fig1D_Freq_Heatmap_TransAgeBins", 11, 10)
# [LM-2] "La malattia appiattisce le differenze fra i sessi?" - verifica numerica dell'impressione visiva:
#   per ogni sottotipo e fascia d'eta', |z(F) - z(M)| nei sani e nei malati; confronto appaiato fra sottotipi.
#   Solo descrittivo: le frequenze dei sottotipi non sono indipendenti fra loro e ogni cella ha pochi donatori.
flat_e <- bb_e |> select(subtype, Condition, Sex, AgeLab, prop_z) |>
  tidyr::pivot_wider(names_from=Sex, values_from=prop_z, names_prefix="z_") |>
  mutate(abs_diff_FM=abs(z_F - z_M)) |> select(subtype, AgeLab, Condition, abs_diff_FM) |>
  tidyr::pivot_wider(names_from=Condition, values_from=abs_diff_FM)
if (all(c("Healthy","Periodontitis") %in% colnames(flat_e))) {
  flat_sum <- flat_e |> group_by(AgeLab) |>
    summarise(n_subtypes=sum(!is.na(Healthy) & !is.na(Periodontitis)),
              median_absdiff_Healthy=median(Healthy, na.rm=TRUE), median_absdiff_Perio=median(Periodontitis, na.rm=TRUE),
              p_wilcoxon_paired=tryCatch(wilcox.test(Healthy, Periodontitis, paired=TRUE)$p.value, error=function(e) NA_real_),
              .groups="drop")
  write_csv(flat_e, file.path(OUT_DIR, "Fig1D_SexDifference_bySubtype_Healthy_vs_Perio.csv"))
  write_csv(flat_sum, file.path(OUT_DIR, "Fig1D_SexDifference_summary_Healthy_vs_Perio.csv"))
  message("  Differenza F-M (|z|), sani vs malati:"); print(as.data.frame(flat_sum))
}

## 1F traiettorie: 4 linee (colore=sesso, linetype=condizione) + p globale per riquadro
freq_donor <- merged@meta.data |> filter(!is.na(subtype)) |>
  group_by(SampleID, subtype) |> tally() |> group_by(SampleID) |> mutate(freq=n/sum(n)) |> ungroup() |>
  left_join(transage_donor, by="SampleID") |> group_by(subtype) |> mutate(freq_z=as.numeric(scale(freq))) |> ungroup()
freq_donor$grp4 <- factor(paste(freq_donor$Condition, freq_donor$Sex), levels=names(GRP4_COL))   # [LM-2] legenda a 4 voci
global_p <- freq_donor |> group_by(subtype) |> group_modify(~{
  d <- .x; if (n_distinct(d$Sex)<2 || nrow(d)<8) return(tibble(p=NA_real_))
  full <- try(lm(freq_z ~ TransAge*Sex*Condition, d), silent=TRUE); null <- try(lm(freq_z ~ TransAge, d), silent=TRUE)
  if (inherits(full,"try-error")||inherits(null,"try-error")) return(tibble(p=NA_real_))
  tibble(p = anova(null, full)$`Pr(>F)`[2])
}) |> ungroup()
lab_map <- global_p |> mutate(lab=ifelse(is.na(p), as.character(subtype), sprintf("%s (p=%.2g)", subtype, p))) |>
  select(subtype, lab) |> tibble::deframe()
plot_1f <- function(levs) ggplot(freq_donor |> filter(subtype %in% levs),
                                 aes(TransAge, freq_z, colour=grp4, linetype=grp4)) +
  geom_point(aes(shape=Condition), size=1.4, alpha=.6, show.legend=FALSE) +
  geom_smooth(method="loess", se=FALSE, span=1, linewidth=.9) +
  facet_wrap(~ subtype, scales="free_y", ncol=4, labeller=labeller(subtype=lab_map)) +
  scale_colour_manual(values=GRP4_COL, name=NULL, drop=FALSE) + scale_linetype_manual(values=GRP4_LTY, name=NULL, drop=FALSE) +
  labs(title="Supplementary - Exploratory immune-aging trajectories (transcriptomic-age surrogate)",
       subtitle="solid = healthy, dashed = periodontitis; blue = male, pink = female; p = global test per panel",
       x="Transcriptomic age (surrogate)", y="Subtype frequency (z-score)") +
  MyTheme + theme(legend.key.width=unit(1.4,"cm"), legend.position="right")
sig_order <- global_p |> arrange(p) |> filter(!is.na(p)) |> pull(subtype)
main_sub <- head(as.character(sig_order), 8); if (length(main_sub)<4) main_sub <- head(levels(merged$subtype), 8)
save_fig(plot_1f(main_sub), "SFig_ImmuneAging_MAIN", 15, 8, dir=SFIG_DIR)   # [LM-2] nei supplementari
save_fig(plot_1f(levels(droplevels(merged$subtype))), "SFig_Fig1F_ImmuneAging_ALL", 16, 22, dir=SFIG_DIR)
write_csv(global_p, file.path(OUT_DIR, "Fig1F_globalP_bySubtype.csv"))
message("  FIGURE 1 completata.")


# ==============================================================================
# SEZ. 8 — FIGURE 2  (tre contrasti pre-calcolati con progress)
# ==============================================================================
message("\n=== SEZ. 8: FIGURE 2 ===")
ct_levels <- levels(factor(merged@meta.data[[FIG2_COL]]))

## [R2 v7.0] Helper: annotazione cromosomica genome-wide + FDR BH per gruppo
## Revisore 2 (Cell Reports Medicine):
##  - la classe cromosomica non deve derivare da una shortlist hard-coded ma da
##    una mappatura genome-wide (org.Hs.eg.db SYMBOL->CHR);
##  - la significativita' deve usare FDR Benjamini-Hochberg (Seurat -> Bonferroni).
.annotate_chr_v7 <- function(symbols) {
  u <- unique(symbols)
  tryCatch(AnnotationDbi::mapIds(org.Hs.eg.db, keys = u, keytype = "SYMBOL",
           column = "CHR", multiVals = "first"),
    error = function(e) setNames(rep(NA_character_, length(u)), u))
}
add_fdr_chr <- function(df, group_cols) {
  cm <- .annotate_chr_v7(df$gene)
  df |>
    dplyr::mutate(chromosome = unname(cm[gene]),
                  gonosome = dplyr::case_when(
                    is.na(chromosome) ~ "unannotated",
                    chromosome == "X" ~ "chrX",
                    chromosome == "Y" ~ "chrY",
                    TRUE ~ "autosomal")) |>
    dplyr::group_by(dplyr::across(dplyr::all_of(group_cols))) |>
    dplyr::mutate(FDR = p.adjust(p_val, method = "BH")) |>
    dplyr::ungroup()
}

## 8.1 DE per-celltype x condizione: F vs M (per Venn 2C)
message("  [DE 1/3] F vs M per celltype x condizione (Venn)...")
de_ct <- list()
for (ct in ct_levels) for (cond in c("Healthy","Periodontitis")) {
  cells <- colnames(merged)[merged@meta.data[[FIG2_COL]]==ct & merged$Condition==cond]
  if (length(cells) < 40) next
  sub <- merged[, cells]; ul <- if (length(unique(sub$Batch))>1) "Batch" else NULL
  r <- de_run(sub, "F","M","Sex", ul, paste(ct, cond))
  if (!is.null(r)) de_ct[[paste(ct,cond,sep="__")]] <- r |> mutate(celltype=ct, Condition=cond)
}
de_ct <- bind_rows(de_ct)
de_ct <- add_fdr_chr(de_ct, c("celltype", "Condition"))   # [R2] chromosome + FDR BH
write_csv(de_ct, file.path(OUT_DIR, "DE_FvsM_byCelltype_Group.csv"))

## [R2] Numeri "headline" ricalcolati su FDR BH e cromosomia genome-wide
# Frazione per classe cromosomica sui DEG F-vs-M significativi
autosomal_summary <- de_ct |>
  dplyr::filter(FDR < 0.05) |>
  dplyr::count(gonosome, name = "n") |>
  dplyr::mutate(pct = 100 * n / sum(n))
write_csv(autosomal_summary, file.path(OUT_DIR, "Autosomal_Fraction_SexDEG_v7.csv"))
# Conteggi DEG F-vs-M per celltype x condizione (i valori citati nei Results)
deg_counts_FvsM <- de_ct |>
  dplyr::group_by(celltype, Condition) |>
  dplyr::summarise(n_sig_FDR      = sum(FDR < 0.05, na.rm = TRUE),
                   n_sig_FDR_LFC  = sum(FDR < 0.05 & abs(avg_log2FC) > 0.25, na.rm = TRUE),
                   .groups = "drop")
write_csv(deg_counts_FvsM, file.path(OUT_DIR, "DEG_Counts_FvsM_byCelltype_v7.csv"))
message("  [R2] Frazione cromosomica (genome-wide) sui DEG F-vs-M significativi:")
print(as.data.frame(autosomal_summary))

## 8.2 DE per-celltype: F vs M POOLED su H+P (per Fig 2A e fill di 2B) — latent Batch+Condition
message("  [DE 2/3] F vs M POOLED (Batch+Condition) per celltype (Fig 2A/2B fill)...")
de_FvsM_pool <- list()
for (ct in ct_levels) {
  cells <- colnames(merged)[merged@meta.data[[FIG2_COL]]==ct]
  if (length(cells) < 40) next
  sub <- merged[, cells]
  ul <- intersect(c("Batch","Condition"), colnames(sub@meta.data)); ul <- ul[sapply(ul, function(v) length(unique(sub@meta.data[[v]]))>1)]
  r <- de_run(sub, "F","M","Sex", if(length(ul)) ul else NULL, paste(ct,"pooled"))
  if (!is.null(r)) de_FvsM_pool[[ct]] <- r |> mutate(celltype=ct)
}
de_FvsM_pool <- bind_rows(de_FvsM_pool)
de_FvsM_pool <- add_fdr_chr(de_FvsM_pool, "celltype")   # [R2] chromosome + FDR BH

## 8.3 DE per-celltype: Periodontitis vs Healthy POOLED sui sessi (per selezione + size di 2B) — latent Batch+Sex
message("  [DE 3/3] Periodontitis vs Healthy per celltype (Fig 2B selezione+size, Fig 2D/E)...")
de_HvsP <- list()
for (ct in ct_levels) {
  cells <- colnames(merged)[merged@meta.data[[FIG2_COL]]==ct]
  if (length(cells) < 40) next
  sub <- merged[, cells]
  ul <- intersect(c("Batch","Sex"), colnames(sub@meta.data)); ul <- ul[sapply(ul, function(v) length(unique(sub@meta.data[[v]]))>1)]
  r <- de_run(sub, "Periodontitis","Healthy","Condition", if(length(ul)) ul else NULL, paste(ct,"H-vs-P"))
  if (!is.null(r)) de_HvsP[[ct]] <- r |> mutate(celltype=ct)
}
de_HvsP <- bind_rows(de_HvsP)
de_HvsP <- add_fdr_chr(de_HvsP, "celltype")   # [R2] chromosome + FDR BH
write_csv(de_HvsP, file.path(OUT_DIR, "DE_PeriodontitisVsHealthy_byCelltype.csv"))

## FIG 2A — 15 top up-in-F + 15 top up-in-M (selezione POOLED), righe=geni, colonne=CT, facet Sex~Cond
sig_pool <- de_FvsM_pool |> filter(FDR < 0.05)
top15F <- sig_pool |> filter(avg_log2FC > 0) |> group_by(gene) |> summarise(b=min(FDR)) |> arrange(b) |> slice_head(n=15) |> pull(gene)
top15M <- sig_pool |> filter(avg_log2FC < 0) |> group_by(gene) |> summarise(b=min(FDR)) |> arrange(b) |> slice_head(n=15) |> pull(gene)
genes_a <- intersect(c(top15F, top15M), rownames(merged))
sig_group <- setNames(c(rep("F-signature", length(top15F)), rep("M-signature", length(top15M))), c(top15F, top15M))
if (RUN_LEGACY_FIG2ABC && length(genes_a) >= 2) {   # [LM-3] sostituito da Step9
  expr <- FetchData(merged, vars=c(genes_a, FIG2_COL, "Sex","Condition","Batch","SampleID"), layer="data")
  colnames(expr)[colnames(expr)==FIG2_COL] <- "CT"
  bb_a <- expr |> pivot_longer(all_of(genes_a), names_to="gene", values_to="e") |>
    group_by(gene, CT, Sex, Condition, Batch, SampleID) |> summarise(e=mean(e), .groups="drop") |>
    group_by(gene, CT, Sex, Condition, Batch) |> summarise(e=mean(e), .groups="drop") |>
    group_by(gene, CT, Sex, Condition) |> summarise(e=mean(e), .groups="drop") |>   # batch-balanced
    group_by(gene) |> mutate(e_z=as.numeric(scale(e))) |> ungroup() |>
    mutate(sig=sig_group[gene], gene=factor(gene, levels=rev(c(top15F, top15M))))
  p2a <- ggplot(bb_a, aes(CT, gene, fill=e_z)) + geom_tile(colour="white", linewidth=.3) +
    facet_grid(Sex ~ Condition) +
    scale_fill_gradient2(low=ZLOW, mid="white", high=ZHIGH, name="Expr (z)") +
    labs(title="Figure 2A — Top-15 geni up-in-F + top-15 up-in-M (F vs M, selezione pooled H+P)",
         subtitle="Stessi 30 geni nei due gruppi: mostra se la firma di sesso si 'accende' diversamente in Healthy vs Periodontitis",
         x=NULL, y=NULL) +
    MyTheme + theme(axis.text.x=element_text(angle=45, hjust=1, size=8), axis.text.y=element_text(size=6))
  save_fig(p2a, "Fig2A_TopDEG_Heatmap_facet", 11, 9)
}

## FIG 2B — bubble: geni top-15 da Healthy-vs-Perio; size=|log2FC(H vs P)|; fill=direzione sesso; stroke=FDR(H vs P)
top15_hp <- de_HvsP |> filter(FDR < 0.05) |> group_by(gene) |> summarise(b=min(FDR)) |> arrange(b) |> slice_head(n=15) |> pull(gene)
b_hp <- de_HvsP |> filter(gene %in% top15_hp) |>
  transmute(gene, celltype, absFC_HP=abs(avg_log2FC), sig_HP=FDR < 0.05)
b_fm <- de_FvsM_pool |> filter(gene %in% top15_hp) |> transmute(gene, celltype, lfc_FM=avg_log2FC)
bub <- b_hp |> left_join(b_fm, by=c("gene","celltype")) |>
  mutate(lfc_FM = replace_na(lfc_FM, 0),
         sig_lab = if_else(sig_HP, "FDR<0.05", "FDR>=0.05"),
         gene = factor(gene, levels=rev(top15_hp)))
if (RUN_LEGACY_FIG2ABC && nrow(bub) > 0) {   # [LM-3] sostituito da Step9
  p2b <- ggplot(bub, aes(celltype, gene, size=absFC_HP, fill=lfc_FM, colour=sig_lab)) +
    geom_point(shape=21, stroke=1.1) +
    sex_grad +
    scale_colour_manual(values=c("FDR<0.05"="black","FDR>=0.05"="grey75"), name="H vs P") +
    scale_size(range=c(1,9), name="|log2FC| (H vs P)") +
    labs(title="Figure 2B — Top-15 DEG Healthy-vs-Periodontitis",
         subtitle="Selezione geni: overall Healthy-vs-Perio | SIZE = |log2FC| Healthy-vs-Perio (entita' del cambio in malattia) | FILL = direzione di sesso (azzurro=up in M, bianco=0, rosa=up in F) | STROKE spesso = FDR(H vs P)<0.05",
         x="Cell types", y="Top-15 genes (Healthy vs Perio)") +
    MyTheme + theme(axis.text.x=element_text(angle=45, hjust=1, size=8)) +
    guides(colour=guide_legend(override.aes=list(size=5)))
  save_fig(p2b, "Fig2B_Bubble_Top15_HvsP", 12, 8)
}

## FIG 2C — due Venn distinti: Healthy (M vs F), Perio (M vs F)
make_sex_sets <- function(cond) {
  d <- de_ct |> filter(Condition==cond, FDR < 0.05)
  list(Female=d |> filter(avg_log2FC>0) |> arrange(FDR) |> slice_head(n=15) |> pull(gene) |> unique(),
       Male  =d |> filter(avg_log2FC<0) |> arrange(FDR) |> slice_head(n=15) |> pull(gene) |> unique())
}
venn_one <- function(sets, title) if (requireNamespace("ggvenn", quietly=TRUE))
  ggvenn::ggvenn(sets, fill_color=c(SexCols[["F"]], SexCols[["M"]]), stroke_size=.4,
                 set_name_size=4, text_size=4, show_percentage=FALSE) +
  labs(title=title) + theme(plot.title=element_text(face="bold", hjust=.5)) else
    ggplot()+annotate("text",x=.5,y=.5,label="Installare ggvenn")+theme_void()
sets_H <- make_sex_sets("Healthy"); sets_P <- make_sex_sets("Periodontitis")
if (RUN_LEGACY_FIG2ABC) save_fig(venn_one(sets_H,"Healthy — Male vs Female") + venn_one(sets_P,"Periodontitis — Male vs Female"),
         "Fig2C_Venn_HealthyPerio", 12, 6)   # [LM-3] sostituito dal bar plot divergente di Step9
purrr::iwalk(c(setNames(sets_H, paste0("Healthy_",names(sets_H))), setNames(sets_P, paste0("Perio_",names(sets_P)))),
             ~writeLines(.x, file.path(OUT_DIR, paste0("Venn_",.y,"_top15.txt"))))

## FIG 2D-E — GO Healthy-vs-Perio up(D)/down(E), colore = specificita' di sesso, TOP-15 GO
enrich_by_sex <- function(direction) {
  # per ogni (sesso, celltype) prende i geni up/down (PD vs H, dalla DE within-sex) e fa enrichGO
  within_csv <- file.path(OUT_DIR, "DE_WithinSex_PeriodontitisVsHealthy_v6.csv")
  if (file.exists(within_csv)) wa <- read_csv(within_csv, show_col_types=FALSE) else {
    message("   within-sex non trovato: calcolo..."); wl <- list()
    for (sx in c("F","M")) for (ct in unique(merged$celltype)) {
      cells <- colnames(merged)[merged$Sex==sx & merged$celltype==ct]; if (length(cells)<40) next
      sub <- merged[,cells]; if (!all(c("Healthy","Periodontitis") %in% sub$Condition)) next
      ul <- if (length(unique(sub$Batch))>1) "Batch" else NULL
      r <- de_run(sub,"Periodontitis","Healthy","Condition", ul, paste(sx,ct,"within"))
      if (!is.null(r)) wl[[paste(sx,ct,sep="__")]] <- r |> mutate(Sex=sx, celltype=ct)
    }
    wa <- bind_rows(wl); write_csv(wa, within_csv)
  }
  # [R2] garantisce la colonna FDR (BH per Sex x celltype) anche su CSV v6 legacy
  if (!"FDR" %in% names(wa) && all(c("p_val","Sex","celltype") %in% names(wa))) {
    wa <- wa |> group_by(Sex, celltype) |>
      mutate(FDR = p.adjust(p_val, method = "BH")) |> ungroup()
  }
  res <- list()
  for (sx in c("F","M")) for (ct in unique(wa$celltype)) {
    d <- wa |> filter(Sex==sx, celltype==ct, FDR<0.05)
    g <- if (direction=="up") d |> filter(avg_log2FC>.25) |> pull(gene) else d |> filter(avg_log2FC< -.25) |> pull(gene)
    g <- unique(g); if (length(g)<10) next
    # [LM-4] universo = geni testati in questo sesso x tipo cellulare: senza, i geni molto espressi
    #        (ribosoma, traduzione, OXPHOS) risultano arricchiti per il solo fatto di essere rilevabili
    univ <- if (GO_USE_TESTED_UNIVERSE) unique(wa$gene[wa$Sex==sx & wa$celltype==ct]) else NULL
    eg <- tryCatch(enrichGO(g, org.Hs.eg.db, keyType="SYMBOL", ont="BP", pvalueCutoff=.1, qvalueCutoff=.2,
                            minGSSize=10, maxGSSize=500, universe=univ), error=function(e) NULL)
    if (is.null(eg)||nrow(as.data.frame(eg))==0) next
    res[[paste(sx,ct,sep="__")]] <- as.data.frame(eg) |> mutate(Sex=sx, celltype=ct)
  }
  bind_rows(res)
}
plot_go_sexspec <- function(direction, panel, ttl) {
  go <- enrich_by_sex(direction)
  if (nrow(go)==0) return(save_fig(ggplot()+annotate("text",x=.5,y=.5,label=paste(panel,"— nessun termine"))+theme_void(),
                                   paste0(panel,"_GO_", direction), 8, 4))
  # specificita' di sesso per (term, celltype): F-specific / M-specific / both
  spec <- go |> distinct(Description, celltype, Sex) |>
    group_by(Description, celltype) |>
    summarise(sexes=paste(sort(unique(Sex)), collapse=""), .groups="drop") |>
    mutate(spec = factor(case_when(sexes=="F" ~ "Female-only", sexes=="M" ~ "Male-only", TRUE ~ "Shared"),
                         levels=c("Female-only","Male-only","Shared")))
  # size = numero di GO term enriched (conteggio per term aggregato) ; TOP-15 GO per FDR
  top_terms <- go |> group_by(Description) |> summarise(best=min(p.adjust), nterms=n(), .groups="drop") |>
    arrange(best, desc(nterms), Description) |> slice_head(n=15)       # a parita' di FDR: niente ordine casuale
  # [LM-4] dimensione = n. di geni DE nel termine (il massimo fra i due sessi), non piu' il n. di sessi
  dat <- go |> filter(Description %in% top_terms$Description) |>
    group_by(Description, celltype) |> summarise(ngenes=max(Count), .groups="drop") |>
    left_join(spec, by=c("Description","celltype")) |>
    left_join(top_terms |> select(Description, best), by="Description") |>
    mutate(Description=fct_reorder(str_trunc(Description,45), -best))
  p <- ggplot(dat, aes(celltype, Description, size=ngenes, fill=spec)) +
    geom_point(shape=21, colour="grey25", stroke=.3) +              # contorno scuro: i colori pastello restano leggibili
    scale_size_area(max_size=8, name="DE genes in term (n)") +
    scale_fill_manual(values=c("Female-only"=SexCols[["F"]], "Male-only"=SexCols[["M"]], "Shared"="grey55"),
                      name="Enriched in", drop=FALSE) +
    guides(fill=guide_legend(override.aes=list(size=5))) +
    labs(title=paste0(panel," — ", ttl),
         subtitle="Periodontitis vs healthy, within sex | colour: sex in which the term is enriched | size: DE genes in the term | top-15 GO terms",
         x=NULL, y=NULL) +
    MyTheme + theme(axis.text.x=element_text(angle=45, hjust=1, size=8), axis.text.y=element_text(size=7))
  save_fig(p, paste0(panel,"_GO_", direction), 12, 9)
}
plot_go_sexspec("up",   "Fig2D", "GO BP up-regolati in Periodontitis")
plot_go_sexspec("down", "Fig2E", "GO BP down-regolati in Periodontitis")
message("  FIGURE 2 completata.")


# ==============================================================================
# SEZ. 9 — FIGURE 3: CD8+ (A,B,E) e CD4+ (C,D,F) in PERIODONTITE
# ==============================================================================
message("\n=== SEZ. 9: FIGURE 3 ===")
make_T_panels <- function(lin, dmap, dot_markers, pu, pd, pt, name_prefix) {
  if (is.null(lineage_objs[[lin]])) { message("  ", lin, " assente — salto."); return(invisible()) }
  full  <- apply_display(lineage_objs[[lin]], dmap)                 # tutte le condizioni, solo sottotipi richiesti
  perio <- full[, full$Condition == "Periodontitis"]
  perio$subtype_disp <- droplevels(factor(perio$subtype_disp))
  pal <- setNames(sub_palette(nlevels(perio$subtype_disp)), levels(perio$subtype_disp))
  
  # UMAP subcluster in PERIO, split per sesso
  red <- if ("umap_sub" %in% names(perio@reductions)) "umap_sub" else "umap"
  p_umap <- DimPlot(perio, group.by="subtype_disp", split.by="Sex", reduction=red, cols=pal,
                    raster=FALSE, pt.size=.3) +
    ggtitle(paste0("Supplementary Figure 3", pu, " — ", name_prefix, " subclusters (periodontitis, by sex)")) +
    MyTheme + theme(aspect.ratio=1)
  save_fig(p_umap, paste0("SFig3", pu, "_", lin, "_UMAP_Perio_bySex"), 12, 7)
  
  # DotPlot: x=sottotipi, y=marker, facet 4 gruppi
  p_dot <- grouped_dotplot(full, dot_markers, "subtype_disp", "StatusSex",
                           paste0("Supplementary Figure 3", pd, " — ", name_prefix, " markers (4 sex-by-disease groups)"))
  if (!is.null(p_dot)) save_fig(p_dot, paste0("SFig3", pd, "_", lin, "_dotplot_4groups"), 15, 7)
  
  # Propeller (Perio, per sesso) [D6]
  pt_res <- tryCatch(propeller(clusters=perio$subtype_disp, sample=perio$SampleID, group=perio$Sex), error=function(e) NULL)
  if (!is.null(pt_res)) write_csv(pt_res |> tibble::rownames_to_column("subtype"),
                                  file.path(OUT_DIR, paste0("Propeller_", lin, "_Perio_Sex.csv")))
  
  # Trajectory (Slingshot) [D4] — robusta
  if (RUN_SLINGSHOT_PANELS) {                                        # [LM-5] fuori dalla figura: solo su richiesta
    sce <- run_slingshot(perio, "umap_sub", "subtype_disp")
    if (!is.null(sce)) save_fig(plot_trajectory(sce, pal,
                                                paste0("Supplementary Figure 3", pt, " — ", name_prefix, " trajectory (Slingshot, Periodontitis)")),
                                paste0("SFig3", pt, "_", lin, "_Trajectory_Slingshot"), 12, 7)
    else message("  ", lin, " SFig3", pt, ": trajectory non generata (vedi log Slingshot).")
  }
}
make_T_panels("CD4", CD4_MAP, DOT_CD4, "A","B","E", "CD4+ T")    # [LM-5] prima CD4, poi CD8
make_T_panels("CD8", CD8_MAP, DOT_CD8, "C","D","F", "CD8+ T")
message("  FIGURE 3 completata.")


# ==============================================================================
# SEZ. 10 — FIGURE 4: CellChat (robusta)
# ==============================================================================
message("\n=== SEZ. 10: FIGURE 4 (CellChat) ===")
cc_paths <- file.path(OUT_DIR, c("CellChat_Healthy_F.rds","CellChat_Healthy_M.rds","CellChat_Perio_F.rds","CellChat_Perio_M.rds"))
grp_cells <- list(
  Healthy_F=colnames(merged)[merged$Condition=="Healthy" & merged$Sex=="F"],
  Healthy_M=colnames(merged)[merged$Condition=="Healthy" & merged$Sex=="M"],
  Perio_F  =colnames(merged)[merged$Condition=="Periodontitis" & merged$Sex=="F"],
  Perio_M  =colnames(merged)[merged$Condition=="Periodontitis" & merged$Sex=="M"])
run_cc <- function(cells) {
  sub <- merged[, cells]
  cc <- createCellChat(object=GetAssayData(sub, assay="RNA", layer="data"), meta=sub@meta.data, group.by="celltype")
  cc@DB <- CellChatDB.human; cc <- subsetData(cc)
  cc <- identifyOverExpressedGenes(cc); cc <- identifyOverExpressedInteractions(cc)
  cc <- computeCommunProb(cc); cc <- filterCommunication(cc, min.cells=10)     # min.cells=10 (Tietscher)
  cc <- computeCommunProbPathway(cc); cc <- aggregateNet(cc); netAnalysis_computeCentrality(cc)
}
cc_list <- list()
for (i in seq_along(cc_paths)) { nm <- names(grp_cells)[i]
if (file.exists(cc_paths[i])) { cc_list[[nm]] <- readRDS(cc_paths[i]); message("  ", nm, " caricato da Step4.")
} else { message("  ", nm, " ricalcolo CellChat..."); cc_list[[nm]] <- run_cc(grp_cells[[nm]]); saveRDS(cc_list[[nm]], cc_paths[i]) } }

## 4A-B network globali
pdf(file.path(FIG_DIR, "Fig4AB_CellChat_GlobalNetworks.pdf"), width=12, height=12)
par(mfrow=c(2,2), xpd=TRUE)
for (nm in names(cc_list)) tryCatch(
  netVisual_circle(cc_list[[nm]]@net$weight, weight.scale=TRUE, label.edge=FALSE,
                   title.name=paste0("Figure 4 — ", nm)), error=function(e) plot.new())
dev.off()

## 4C-D rankNet F vs M (ggplot, sempre renderizza) — deliverable robusto [FIX vuoti]
cc_H <- tryCatch(mergeCellChat(list(F=cc_list$Healthy_F, M=cc_list$Healthy_M), add.names=c("F","M")), error=function(e) NULL)
cc_P <- tryCatch(mergeCellChat(list(F=cc_list$Perio_F,   M=cc_list$Perio_M),   add.names=c("F","M")), error=function(e) NULL)
rank_gg <- function(ccm, title) {
  if (is.null(ccm)) return(ggplot()+annotate("text",x=.5,y=.5,label="merge fallito")+theme_void())
  gg <- tryCatch(rankNet(ccm, mode="comparison", stacked=TRUE, do.stat=TRUE, return.data=TRUE), error=function(e) NULL)
  if (is.null(gg)) return(ggplot()+annotate("text",x=.5,y=.5,label="rankNet non disponibile")+theme_void())
  d <- gg$signaling.contribution
  # [LM-6] con le barre assolute impilate MHC-I schiacciava tutto il resto. Due pannelli:
  #   sinistra = quota F vs M del flusso di ogni via (barre al 100%: confronto fra sessi leggibile per tutte le vie)
  #   destra   = flusso assoluto in scala log10 (punti, non barre: le barre impilate non sono valide in scala log)
  ord <- d |> group_by(name) |> summarise(tot=sum(contribution), .groups="drop") |> arrange(tot)
  d$name <- factor(as.character(d$name), levels=as.character(ord$name))
  p_rel <- ggplot(d, aes(x=contribution, y=name, fill=group)) +
    geom_col(position="fill", width=.8) + geom_vline(xintercept=.5, linetype="dashed", colour="grey30") +
    scale_fill_manual(values=SexCols, name="Sex", labels=c(F="Female", M="Male")) +
    scale_x_continuous(labels=scales::percent, expand=c(0,0)) +
    labs(title=title, x="Relative information flow (share by sex)", y=NULL) +
    MyTheme + theme(axis.text.y=element_text(size=FS), legend.position="bottom")
  p_abs <- ggplot(d |> filter(contribution > 0), aes(x=contribution, y=name, fill=group)) +
    geom_point(size=2.6, shape=21, colour="grey25", stroke=.3) + scale_fill_manual(values=SexCols, guide="none") + scale_x_log10() +
    scale_y_discrete(drop=FALSE) +
    labs(title=" ", x="Information flow (log10 scale)", y=NULL) +
    MyTheme + theme(axis.text.y=element_blank(), axis.ticks.y=element_blank())
  p_rel + p_abs + patchwork::plot_layout(widths=c(1.3, 1))
}
save_fig(rank_gg(cc_H, "Figure 4C — Pathway F vs M (Healthy)"), "Fig4C_rankNet_Healthy_FvsM", 11, 11)
save_fig(rank_gg(cc_P, "Figure 4D — Pathway F vs M (Periodontitis)"), "Fig4D_rankNet_Perio_FvsM", 11, 11)

## 4E-F pathway sesso-esclusivi (per gruppo) — circle robusti + export lista
sex_excl <- function(ccF, ccM) list(only_F=setdiff(ccF@netP$pathways, ccM@netP$pathways),
                                    only_M=setdiff(ccM@netP$pathways, ccF@netP$pathways))
eH <- sex_excl(cc_list$Healthy_F, cc_list$Healthy_M); eP <- sex_excl(cc_list$Perio_F, cc_list$Perio_M)
write_lines(c("== Healthy solo F ==", eH$only_F, "== Healthy solo M ==", eH$only_M,
              "== Perio solo F ==",   eP$only_F, "== Perio solo M ==",   eP$only_M),
            file.path(OUT_DIR, "Fig4_SexExclusive_Pathways.txt"))
plot_excl <- function(cc, paths, tag, fname, maxp=4) {
  paths <- head(paths, maxp)
  if (length(paths)==0) { message("  ", tag, ": nessun pathway esclusivo (niente PDF)."); return(invisible()) }
  ok <- FALSE
  pdf(file.path(FIG_DIR, fname), width=10, height=3*ceiling(length(paths)/2))
  par(mfrow=c(ceiling(length(paths)/2), 2), xpd=TRUE)
  for (pw in paths) ok <- tryCatch({ netVisual_aggregate(cc, signaling=pw, layout="circle",
                                                         title.name=paste0(tag," — ", pw)); TRUE }, error=function(e){ plot.new(); ok })
  dev.off()
  if (!ok) { file.remove(file.path(FIG_DIR, fname)); message("  ", tag, ": circle falliti, rimosso PDF vuoto (vedi CSV pathway).") }
}
plot_excl(cc_list$Perio_F, eP$only_F, "F — Perio esclusivi", "Fig4E_Perio_Female_exclusive.pdf")
plot_excl(cc_list$Perio_M, eP$only_M, "M — Perio esclusivi", "Fig4F_Perio_Male_exclusive.pdf")
message("  FIGURE 4 completata.")


# ==============================================================================
# SEZ. 11 — SUPPLEMENTARI
# ==============================================================================
message("\n=== SEZ. 11: Supplementari ===")
## NK/Mono/B/DC: UMAP + DotPlot + Propeller (tassonomia completa)
for (lin in c("NK","Mono","B","DC")) {
  if (is.null(lineage_objs[[lin]])) next
  sub <- lineage_objs[[lin]]; sub$subtype <- droplevels(factor(sub$subtype))
  n_sub <- nlevels(sub$subtype); pal <- setNames(sub_palette(n_sub), levels(sub$subtype))
  red <- if ("umap_sub" %in% names(sub@reductions)) "umap_sub" else "umap"
  pu <- DimPlot(sub, group.by="subtype", split.by="Sex", reduction=red, cols=pal, raster=FALSE, pt.size=.3) +
    ggtitle(paste0("SFig — ", lin, " subcluster (per sesso)")) + MyTheme + theme(aspect.ratio=1)
  save_fig(pu, paste0("SFig_", lin, "_UMAP"), 12, 6, dir=SFIG_DIR)
  dm <- grouped_dotplot(sub, unique(unlist(MARKERS[[lin]])), "subtype", "StatusSex", paste0("SFig — ", lin, " marker (4 gruppi)"))
  if (!is.null(dm)) save_fig(dm, paste0("SFig_", lin, "_dotplot"), 15, 6, dir=SFIG_DIR)
  pr <- tryCatch(propeller(clusters=sub$subtype, sample=sub$SampleID, group=sub$Sex), error=function(e) NULL)
  if (!is.null(pr)) write_csv(pr |> tibble::rownames_to_column("subtype"), file.path(SFIG_DIR, paste0("Propeller_", lin, "_Sex.csv")))
}
## Eta' reale (donatori con eta' nota) — esplorativa
if ("Age" %in% colnames(merged@meta.data) && any(!is.na(merged$Age))) {
  fr <- merged@meta.data |> filter(!is.na(subtype), !is.na(Age)) |>
    group_by(SampleID, subtype, Sex, Condition, Age) |> tally() |>
    group_by(SampleID) |> mutate(freq=n/sum(n)) |> ungroup() |>
    group_by(subtype) |> mutate(freq_z=as.numeric(scale(freq))) |> ungroup()
  n_real <- n_distinct(fr$SampleID); top_r <- names(sort(table(merged$subtype[!is.na(merged$Age)]), decreasing=TRUE))[1:min(12, nlevels(merged$subtype))]
  fr$grp4 <- factor(paste(fr$Condition, fr$Sex), levels=names(GRP4_COL))
  pS2 <- ggplot(fr |> filter(subtype %in% top_r), aes(Age, freq_z, colour=grp4, linetype=grp4)) +
    geom_point(size=2, show.legend=FALSE) + geom_smooth(method="lm", se=FALSE, linewidth=.8) +
    facet_wrap(~ subtype, scales="free_y", ncol=4) +
    scale_colour_manual(values=GRP4_COL, name=NULL, drop=FALSE) + scale_linetype_manual(values=GRP4_LTY, name=NULL, drop=FALSE) +
    theme(legend.key.width=unit(1.4,"cm")) +
    labs(title=paste0("SFig — Traiettorie con ETA' REALE (esplorativo, n=", n_real, ", donatori con eta' nota)"),
         subtitle="ATTENZIONE: n molto basso, monocoorte — solo descrittivo", x="Eta' (anni)", y="Frequenza (z-score)") + MyTheme
  save_fig(pS2, "SFig_RealAge_Trajectories_n8", 15, 8, dir=SFIG_DIR)
}
## QC surrogato eta'
pS3 <- ggplot(transage_donor, aes(StatusSex, TransAge, fill=StatusSex)) +
  geom_boxplot(aes(colour=Condition), outlier.shape=NA, alpha=.7, linewidth=.9) + geom_jitter(width=.15, size=2) +
  geom_hline(yintercept=med_ta, linetype="dashed", colour="grey40") + scale_fill_manual(values=ComboCols, guide="none") +
  scale_colour_manual(values=CondCols, name="Condition") +
  labs(title="SFig — Surrogato di eta' trascrittomica per gruppo", x=NULL, y="Eta' biologica trascrittomica (surrogato)") +
  MyTheme + theme(axis.text.x=element_text(angle=30, hjust=1))
save_fig(pS3, "SFig_TransAge_byGroup", 7, 6, dir=SFIG_DIR)
message("  Supplementari completate.")


# ==============================================================================
# SEZ. 12 — SALVATAGGIO
# ==============================================================================
saveRDS(lineage_objs, file.path(OUT_DIR, "Lineage_subobjects_Sara.rds"))
sink(file.path(OUT_DIR, "session_info_Step8.txt"))
cat("Step8 v3 — Master figure pipeline (Sara)\n", "Data:", format(Sys.time()), "\n",
    "Input:", basename(RDS_PATH), " | res subcluster:", SUBCLUSTER_RES, "\n\n"); print(sessionInfo()); sink()
plan(sequential)
message("\n================================================================")
message("STEP 8 v8 COMPLETATO — Figure: ", FIG_DIR)
message("Supplementari: ", SFIG_DIR)
message("================================================================")
