# ==============================================================================
# 07 — QUADRO D'INSIEME A LIVELLO DI DONATORE: che cosa fa variare i dati, e poi il sesso        v8
# ==============================================================================
# Perche' esiste: guardare i risultati senza partire dall'ipotesi. Prima si chiede ai dati che cosa
# distingue i donatori (lotto, stato tecnico del campione, eta', sesso, condizione, diabete); solo dopo
# si testa il sesso, con quei fattori nel modello.
#
# INPUT  (prodotti dagli script precedenti; nessun oggetto Seurat, gira in 2-5 minuti)
#   04_Results_v8/Step9_Pseudobulk_v8/Pseudobulk_counts_byCelltype_v8.rds   (script 05)
#   04_Results_v8/Step9_Pseudobulk_v8/PB_cells_per_donor_celltype.csv       (script 05)
#   01_Metadata/Metadata_campioni_v8.csv                                    (eta', lotto, duplicati)
# OUTPUT 04_Results_v8/Overview_DonorLevel_v8/
#   A_Donor_table_v8.csv                 una riga per donatore: eta', lotto, punteggi tecnici
#   B_Variance_drivers_v8.csv / .pdf     quanto ogni fattore spiega della variabilita' (per tipo cellulare)
#   C_Composition_models_v8.csv / .pdf   proporzioni cellulari: sesso, condizione, interazione, eta'
#   D_DE_robustness_counts_v8.csv        n. geni per contrasto con 3 modelli (lotto; +eta'; +eta'+stato tecnico)
#   D_DE_sex_genes_AgeAdjusted_v8.csv    geni F vs M (modello lotto + eta'), con cromosoma
#   E_GeneSets_inflammation_v8.csv       gruppi di geni infiammatori (fry), modello lotto + eta'
#
# NOTE
#  - Punteggio tecnico (TechScore): media di PLCG2, MTRNR2L12, H1-3, H1-4, H2AC20. Questi geni dividono i
#    campioni in due stati che non seguono la biologia (nei maschi sono uguali fra sani e malati).
#    Nelle femmine lo stato coincide con la condizione: li' malattia e stato tecnico NON sono separabili.
#  - L'eta' e' molto diversa fra i gruppi (sani piu' giovani): ogni confronto sani/malati va letto con l'eta'.
#  - Unita' statistica = donatore. Nessun test usa le cellule come repliche.
# ==============================================================================
suppressPackageStartupMessages({ library(edgeR); library(limma); library(dplyr); library(tidyr); library(ggplot2) })
options(stringsAsFactors = FALSE)

BASE    <- Sys.getenv("PBMC_BASE", ".")
RES     <- path.expand(file.path(BASE, "04_Results_v8"))
PB_RDS  <- file.path(RES, "Step9_Pseudobulk_v8", "Pseudobulk_counts_byCelltype_v8.rds")
NC_CSV  <- file.path(RES, "Step9_Pseudobulk_v8", "PB_cells_per_donor_celltype.csv")
META    <- path.expand(file.path(BASE, "01_Metadata", "Metadata_campioni_v8.csv"))
OUT     <- file.path(RES, "Overview_DonorLevel_v8")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
for (f in c(PB_RDS, NC_CSV, META)) if (!file.exists(f)) stop("File non trovato: ", f)

MIN_CELLS  <- 20        # cellule minime perche' un donatore entri nel test di un tipo cellulare
FDR_THR    <- 0.05
N_HVG      <- 2000
TECH_GENES <- c("PLCG2", "MTRNR2L12", "H1-3", "H1-4", "H2AC20")
PAL <- c("Healthy F" = "#F88B9D", "Healthy M" = "#8ECEFD", "Periodontitis F" = "#F88B9D", "Periodontitis M" = "#8ECEFD")

# ------------------------------ 1. DATI ---------------------------------------
x   <- readRDS(PB_RDS); pb <- x$counts
don <- as.data.frame(x$donors); rownames(don) <- don$SampleID
nc  <- read.csv(NC_CSV)
md  <- read.csv(META)
if (!all(don$SampleID %in% md$Geo_accession)) stop("Donatori senza riga nei metadati: ", paste(setdiff(don$SampleID, md$Geo_accession), collapse = ", "))
don$Age <- md$Age[match(don$SampleID, md$Geo_accession)]
if (anyNA(don$Age)) stop("Eta' mancante per: ", paste(don$SampleID[is.na(don$Age)], collapse = ", "))
don$Condition <- factor(don$Condition, c("Healthy", "Periodontitis")); don$Sex <- factor(don$Sex, c("M", "F"))
don$Diabetes  <- as.integer(don$Disease == "Diabetes")
don$grp <- factor(paste(substr(don$Condition, 1, 1), don$Sex, sep = "_"), c("H_M", "H_F", "P_M", "P_F"))

logcpm <- lapply(pb, function(m) cpm(normLibSizes(DGEList(m)), log = TRUE, prior.count = 1))
score_genes <- function(genes) {            # media sui tipi cellulari del logCPM medio dei geni indicati
  s <- sapply(logcpm, function(y) { g <- intersect(genes, rownames(y)); v <- setNames(rep(NA_real_, nrow(don)), don$SampleID)
    if (length(g)) v[colnames(y)] <- colMeans(y[g, , drop = FALSE]); v })
  rowMeans(s, na.rm = TRUE)
}
don$TechScore <- score_genes(TECH_GENES)[don$SampleID]
don$HBB_score <- score_genes(c("HBB", "HBA1", "HBA2"))[don$SampleID]
km <- kmeans(don$TechScore, centers = range(don$TechScore)); don$TechState <- ifelse(km$cluster == which.max(km$centers), "alto", "basso")
tot <- nc |> group_by(SampleID) |> summarise(n_cells_tot = sum(n_cells)); don$n_cells_tot <- tot$n_cells_tot[match(don$SampleID, tot$SampleID)]
don$log10_cells <- log10(don$n_cells_tot)
write.csv(don[, c("SampleID", "Sex", "Condition", "Disease", "Batch", "Age", "TechScore", "TechState", "HBB_score", "n_cells_tot")],
          file.path(OUT, "A_Donor_table_v8.csv"), row.names = FALSE)
message("Donatori: ", nrow(don), " | tipi cellulari: ", paste(names(pb), collapse = ", "))
message("Eta' media per gruppo:"); print(round(with(don, tapply(Age, list(Condition, Sex), mean)), 1))
message("Stato tecnico (alto/basso) per gruppo:"); print(with(don, table(paste(Condition, Sex), TechState)))

# cromosoma dei geni: org.Hs.eg.db se installato, altrimenti elenco ridotto dei geni X/Y piu' noti
all_genes <- unique(unlist(lapply(pb, rownames)))
chr_map <- NULL
if (requireNamespace("org.Hs.eg.db", quietly = TRUE) && requireNamespace("AnnotationDbi", quietly = TRUE))
  chr_map <- tryCatch(suppressWarnings(suppressMessages(AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db, keys = all_genes, keytype = "SYMBOL", column = "CHR", multiVals = "first"))),
                      error = function(e) NULL)
SEX_FALLBACK_Y <- c("RPS4Y1","RPS4Y2","DDX3Y","EIF1AY","UTY","USP9Y","KDM5D","ZFY","TXLNGY","NLGN4Y","TTTY14","TTTY15","TTTY10","LINC00278","PRKY","TMSB4Y","TBL1Y","AC010889.1","AC006157.1")
SEX_FALLBACK_X <- c("XIST","TSIX","JPX","FTX","KDM6A","KDM5C","DDX3X","EIF1AX","EIF2S3","ZFX","RPS4X","PRKX","TXLNG","ZRSR2","CXorf38","PPP1R2C","SMC1A","CA5B","PUDP","STS","AL683807.1","SEPTIN6","TSC22D3","CD99","TMSB4X","USP9X","UBA1")
GENE_CHR <- path.expand(file.path(BASE, "01_Metadata", "Gene_chromosome_v8.csv"))   # [17 nov] tabella dello script 06
if (file.exists(GENE_CHR)) { gc_tab <- read.csv(GENE_CHR); ens_chr <- setNames(gc_tab$chromosome, gc_tab$gene)[all_genes]
  chr_map <- if (is.null(chr_map)) ens_chr else ifelse(!is.na(ens_chr), ens_chr, unname(chr_map[all_genes])); names(chr_map) <- all_genes }
if (!is.null(chr_map)) { chrom <- unname(chr_map[all_genes]); names(chrom) <- all_genes
  chrom_source <- if (file.exists(GENE_CHR)) "Ensembl (Gene_chromosome_v8.csv) + org.Hs.eg.db" else "org.Hs.eg.db"
} else { chrom <- setNames(ifelse(all_genes %in% SEX_FALLBACK_Y, "Y", ifelse(all_genes %in% SEX_FALLBACK_X, "X", "autosomico o non annotato")), all_genes)
  chrom_source <- "elenco ridotto X/Y (org.Hs.eg.db non installato): la classe 'autosomico' puo' contenere qualche gene X/Y" }
gclass <- function(g) { ch <- chrom[g]; ifelse(is.na(ch), "non annotato", ifelse(ch == "X", "chrX", ifelse(ch == "Y", "chrY", ifelse(ch == "autosomico o non annotato", ch, "autosomico")))) }
is_sexchr <- function(g) gclass(g) %in% c("chrX", "chrY")
message("Cromosomi: ", chrom_source)

ids_for <- function(ct) { ok <- nc$SampleID[nc$celltype == ct & nc$n_cells >= MIN_CELLS]; intersect(intersect(colnames(pb[[ct]]), ok), don$SampleID) }

# ------------------- 2. CHE COSA FA VARIARE I DATI (PCA) ----------------------
COVARS <- c(Lotto = "Batch", Stato_tecnico = "TechScore", Emoglobina = "HBB_score", N_cellule = "log10_cells",
            Eta = "Age", Sesso = "Sex", Condizione = "Condition", Diabete = "Diabetes")
vd <- list()
for (ct in names(pb)) {
  ids <- ids_for(ct); if (length(ids) < 10) next
  y <- logcpm[[ct]][, ids]; y <- y[rowSums(pb[[ct]][rownames(y), ids] > 0) >= ceiling(length(ids) / 2), , drop = FALSE]
  y_auto <- y[!is_sexchr(rownames(y)), , drop = FALSE]
  v <- apply(y_auto, 1, var); top <- names(sort(v, decreasing = TRUE))[seq_len(min(N_HVG, length(v)))]
  pc <- prcomp(t(y_auto[top, ]), center = TRUE, scale. = FALSE); ve <- pc$sdev^2 / sum(pc$sdev^2); K <- min(5, ncol(pc$x))
  for (nm in names(COVARS)) {
    z <- don[ids, COVARS[[nm]]]; if (length(unique(z)) < 2) next
    r2 <- sapply(seq_len(K), function(k) summary(lm(pc$x[, k] ~ z))$r.squared)
    pv <- sapply(seq_len(K), function(k) { f <- summary(lm(pc$x[, k] ~ z))$fstatistic; pf(f[1], f[2], f[3], lower.tail = FALSE) })
    vd[[paste(ct, nm)]] <- data.frame(celltype = ct, fattore = nm, n_donatori = length(ids),
      quota_PC1_5 = sum(ve[1:K] * r2) / sum(ve[1:K]), R2_PC1 = r2[1], p_PC1 = pv[1], R2_PC2 = r2[2], p_PC2 = pv[2],
      var_PC1 = ve[1], var_PC2 = ve[2], PC_piu_associata = which.max(r2), R2_max = max(r2))
  }
}
vd <- bind_rows(vd); write.csv(vd, file.path(OUT, "B_Variance_drivers_v8.csv"), row.names = FALSE)
vd$fattore <- factor(vd$fattore, rev(names(COVARS)))
p_vd <- ggplot(vd, aes(celltype, fattore, fill = quota_PC1_5)) + geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.0f%%", 100 * quota_PC1_5)), size = 3) +
  scale_fill_gradient(low = "white", high = "#01665E", limits = c(0, 1), labels = scales::percent, name = "Share of PC1-5\nvariance explained") +
  labs(x = NULL, y = NULL, title = "What drives donor-to-donor variation?",
       subtitle = "Autosomal genes, donor-level pseudobulk; each factor tested alone (shares do not add up)") +
  theme_bw(base_size = 10) + theme(axis.text.x = element_text(angle = 40, hjust = 1), panel.grid = element_blank())
ggsave(file.path(OUT, "B_Variance_drivers_v8.pdf"), p_vd, width = 8, height = 4.6)
message("\n== 2. Quota della variabilita' (PC1-5, geni autosomici) associata a ogni fattore, media sui tipi cellulari:")
message("   (riferimento: un fattore senza alcun legame con i dati da' in media circa ", round(100 / (nrow(don) - 1)), "%)")
print(as.data.frame(vd |> group_by(fattore) |> summarise(media = round(100 * mean(quota_PC1_5), 1), min = round(100 * min(quota_PC1_5), 1), max = round(100 * max(quota_PC1_5), 1)) |> arrange(desc(media))), row.names = FALSE)

# ------------------------- 3. COMPOSIZIONE CELLULARE --------------------------
comp <- nc |> filter(SampleID %in% don$SampleID) |> select(SampleID, celltype, n_cells) |> group_by(SampleID) |> mutate(prop = n_cells / sum(n_cells)) |> ungroup()
P <- comp |> select(SampleID, celltype, prop) |> pivot_wider(names_from = SampleID, values_from = prop, values_fill = 0)
Pm <- as.matrix(P[, -1]); rownames(Pm) <- P$celltype; Pm <- Pm[, don$SampleID, drop = FALSE]; Tm <- asin(sqrt(Pm))
CONTR <- c(Sesso_nei_sani_FvsM = "H_F - H_M", Sesso_nella_parodontite_FvsM = "P_F - P_M", Interazione_sesso_x_condizione = "(P_F - P_M) - (H_F - H_M)",
           Parodontite_vs_sani = "(P_F + P_M)/2 - (H_F + H_M)/2")
MODELS <- list(lotto = "Batch", lotto_eta = c("Batch", "Age"), lotto_eta_tecnico = c("Batch", "Age", "TechScore"))
mk_design <- function(d, covs) { covs <- covs[sapply(covs, function(v) length(unique(d[[v]])) > 1)]
  des <- model.matrix(as.formula(paste("~ 0 + grp", if (length(covs)) paste("+", paste(covs, collapse = " + ")))), d)
  colnames(des) <- sub("^grp", "", colnames(des)); des }
ols_tests <- function(Y, d, covs) {          # test t ordinari (nessuna moderazione) su contrasti dei 4 gruppi
  des <- mk_design(d, covs); if (qr(des)$rank < ncol(des)) return(NULL)
  fit <- lmFit(Y, des); cm <- makeContrasts(contrasts = CONTR, levels = des); colnames(cm) <- names(CONTR)
  f2 <- contrasts.fit(fit, cm); tt <- f2$coefficients / (f2$stdev.unscaled * f2$sigma); pp <- 2 * pt(-abs(tt), f2$df.residual)
  out <- bind_rows(lapply(colnames(cm), function(k) data.frame(celltype = rownames(Y), test = k, stima = f2$coefficients[, k], t = tt[, k], p = pp[, k])))
  if ("Age" %in% colnames(des)) { ta <- fit$coefficients[, "Age"] / (fit$stdev.unscaled[, "Age"] * fit$sigma)
    out <- bind_rows(out, data.frame(celltype = rownames(Y), test = "Eta_per_anno", stima = fit$coefficients[, "Age"], t = ta, p = 2 * pt(-abs(ta), fit$df.residual))) }
  out
}
cm_res <- bind_rows(lapply(names(MODELS), function(m) { r <- ols_tests(Tm, don, MODELS[[m]]); if (is.null(r)) NULL else cbind(modello = m, r) }))
loo <- bind_rows(lapply(don$SampleID, function(o) { r <- ols_tests(Tm[, setdiff(don$SampleID, o)], don[setdiff(don$SampleID, o), ], MODELS$lotto_eta); if (is.null(r)) NULL else cbind(tolto = o, r) })) |>
  group_by(celltype, test) |> summarise(p_peggiore_togliendo_un_donatore = max(p), .groups = "drop")
grp_mean <- comp |> left_join(don[, c("SampleID", "grp")], by = "SampleID") |> group_by(celltype, grp) |> summarise(pct = 100 * mean(prop), .groups = "drop") |>
  pivot_wider(names_from = grp, values_from = pct, names_prefix = "pct_")
cm_res <- cm_res |> group_by(modello, test) |> mutate(FDR = p.adjust(p, "BH")) |> ungroup() |>
  left_join(loo, by = c("celltype", "test")) |> left_join(grp_mean, by = "celltype") |> arrange(modello, test, p)
write.csv(cm_res, file.path(OUT, "C_Composition_models_v8.csv"), row.names = FALSE)
message("\n== 3. Composizione: test con p < 0.05 nel modello lotto + eta'")
print(as.data.frame(cm_res |> filter(modello == "lotto_eta", p < 0.05) |> transmute(celltype, test, p = signif(p, 2), FDR = signif(FDR, 2), p_LOO = signif(p_peggiore_togliendo_un_donatore, 2),
      pct_H_F = round(pct_H_F, 1), pct_H_M = round(pct_H_M, 1), pct_P_F = round(pct_P_F, 1), pct_P_M = round(pct_P_M, 1))), row.names = FALSE)
cd <- comp |> left_join(don[, c("SampleID", "Sex", "Condition", "Disease")], by = "SampleID") |> mutate(g4 = factor(paste(Condition, Sex), names(PAL)))
p_cm <- ggplot(cd, aes(g4, 100 * prop, fill = g4)) + geom_boxplot(aes(linetype = Condition), outlier.shape = NA, alpha = .8, linewidth = .4) +
  geom_jitter(aes(shape = Disease), width = .15, size = 1.3) + facet_wrap(~ celltype, scales = "free_y", nrow = 2) +
  scale_fill_manual(values = PAL, guide = "none") + scale_shape_manual(values = c(None = 16, Diabetes = 17), name = NULL) +
  scale_linetype_manual(values = c(Healthy = "solid", Periodontitis = "dashed"), guide = "none") +
  labs(x = NULL, y = "% of PBMCs (per donor)", title = "Cell-type composition by sex and condition (one point per donor)") +
  theme_bw(base_size = 10) + theme(axis.text.x = element_text(angle = 40, hjust = 1), panel.grid = element_blank(), legend.position = "bottom")
ggsave(file.path(OUT, "C_Composition_boxplots_v8.pdf"), p_cm, width = 11, height = 6.5)

# -------------- 4. ESPRESSIONE: quanto reggono i contrasti ai fattori ---------
CONTR_DE <- c(CONTR, Parodontite_vs_sani_nelle_F = "P_F - H_F", Parodontite_vs_sani_nei_M = "P_M - H_M")
de_counts <- list(); sex_genes <- list(); voom_fits <- list()
for (ct in names(pb)) {
  ids <- ids_for(ct); d <- don[ids, ]; if (any(table(d$grp) < 3)) { message("  ", ct, ": un gruppo ha meno di 3 donatori, saltato"); next }
  for (m in names(MODELS)) {
    des <- mk_design(d, MODELS[[m]]); if (qr(des)$rank < ncol(des)) next
    y <- DGEList(pb[[ct]][, ids]); y <- y[filterByExpr(y, group = d$grp), , keep.lib.sizes = FALSE]; y <- normLibSizes(y)
    y <- estimateDisp(y, des, robust = TRUE); fit <- glmQLFit(y, des, robust = TRUE)
    cm <- makeContrasts(contrasts = CONTR_DE, levels = des); colnames(cm) <- names(CONTR_DE)
    for (k in colnames(cm)) {
      tt <- topTags(glmQLFTest(fit, contrast = cm[, k]), n = Inf, sort.by = "none")$table; tt$gene <- rownames(tt); sg <- tt[tt$FDR < FDR_THR, ]
      de_counts[[paste(ct, m, k)]] <- data.frame(celltype = ct, modello = m, contrasto = k, n_donatori = length(ids), n_testati = nrow(tt), n_sig = nrow(sg),
        n_sig_chrX = sum(gclass(sg$gene) == "chrX"), n_sig_chrY = sum(gclass(sg$gene) == "chrY"), n_sig_non_XY = sum(!is_sexchr(sg$gene)))
      if (m == "lotto_eta" && grepl("^Sesso|^Interazione", k) && nrow(sg))
        sex_genes[[paste(ct, k)]] <- data.frame(celltype = ct, contrasto = k, gene = sg$gene, log2FC = sg$logFC, p = sg$PValue, FDR = sg$FDR, classe = gclass(sg$gene), cromosoma = unname(chrom[sg$gene]))
    }
    if (m == "lotto_eta") voom_fits[[ct]] <- list(v = voom(y, des), des = des)
  }
}
de_counts <- bind_rows(de_counts); write.csv(de_counts, file.path(OUT, "D_DE_robustness_counts_v8.csv"), row.names = FALSE)
sex_genes <- bind_rows(sex_genes) |> arrange(contrasto, classe, celltype, FDR); write.csv(sex_genes, file.path(OUT, "D_DE_sex_genes_AgeAdjusted_v8.csv"), row.names = FALSE)
message("\n== 4. Geni significativi (FDR < ", FDR_THR, "), somma sui tipi cellulari, per contrasto e modello  [tutti | non X/Y]")
print(as.data.frame(de_counts |> group_by(contrasto, modello) |> summarise(v = paste0(sum(n_sig), " | ", sum(n_sig_non_XY)), .groups = "drop") |>
      pivot_wider(names_from = modello, values_from = v)), row.names = FALSE)
message("\nGeni non X/Y diversi fra i sessi (modello lotto + eta'):")
if (nrow(sex_genes)) print(as.data.frame(sex_genes |> filter(!classe %in% c("chrX", "chrY")) |> transmute(contrasto, celltype, gene, log2FC = round(log2FC, 2), FDR = signif(FDR, 2))), row.names = FALSE)

# ------------------ 5. GRUPPI DI GENI INFIAMMATORI (fry) ----------------------
sets <- list(
  NFkB_TNF = c("TNF","IL1B","IL6","CXCL8","CXCL2","CXCL3","CCL3","CCL4","CCL3L1","CCL4L2","NFKBIA","NFKBIZ","TNFAIP3","TNFAIP6","PTGS2","IER3","ICAM1","SOD2","NFKB1","NFKB2","RELB","BIRC3","TRAF1","CCL20","IL1A","IL1RN","NLRP3","PLAUR"),
  Interferon = c("ISG15","IFI6","IFI27","IFI44","IFI44L","IFIT1","IFIT2","IFIT3","IFITM1","IFITM3","MX1","MX2","OAS1","OAS2","OAS3","OASL","RSAD2","STAT1","IRF7","XAF1","EPSTI1","HERC5","LY6E","ISG20","USP18","CMPK2","SIGLEC1","EIF2AK2","SAMD9L","PARP9","IFIH1"),
  Myeloid_alarmins = c("S100A8","S100A9","S100A12","RETN","MNDA","CSF3R","FPR1","VCAN","FCN1","LYZ","CD14","SELL","PADI4","MMP9"),
  AP1_immediate_early = c("FOS","FOSB","JUN","JUNB","JUND","DUSP1","IER2","KLF2","KLF6","ZFP36","NR4A1","NR4A2","EGR1","ATF3","PPP1R15A","CD69"),
  Cytotoxicity = c("GZMB","GZMH","GZMA","GZMK","PRF1","GNLY","NKG7","FGFBP2","CST7","KLRD1","CTSW"),
  MHC_class_II = c("HLA-DRA","HLA-DRB1","HLA-DRB5","HLA-DPA1","HLA-DPB1","HLA-DQA1","HLA-DQB1","HLA-DMA","HLA-DMB","CD74","CIITA"))
set_source <- rep("curato", length(sets))
if (requireNamespace("msigdbr", quietly = TRUE)) {            # liste Hallmark, se il pacchetto e' installato
  hm <- tryCatch(msigdbr::msigdbr(species = "Homo sapiens", collection = "H"), error = function(e) tryCatch(msigdbr::msigdbr(species = "Homo sapiens", category = "H"), error = function(e2) NULL))
  if (!is.null(hm)) { hl <- split(hm$gene_symbol, hm$gs_name); sets <- c(sets, hl); set_source <- c(set_source, rep("MSigDB Hallmark", length(hl))) }
}
names(set_source) <- names(sets)
gs <- bind_rows(lapply(names(voom_fits), function(ct) { v <- voom_fits[[ct]]$v; des <- voom_fits[[ct]]$des
  idx <- ids2indices(sets, rownames(v)); idx <- idx[lengths(idx) >= 5]; cm <- makeContrasts(contrasts = CONTR, levels = des); colnames(cm) <- names(CONTR)
  bind_rows(lapply(colnames(cm), function(k) { f <- fry(v, idx, des, contrast = cm[, k])
    data.frame(celltype = ct, contrasto = k, set = rownames(f), origine = set_source[rownames(f)], n_geni = f$NGenes, direzione = f$Direction, p = f$PValue) })) }))
gs <- gs |> group_by(contrasto, origine) |> mutate(FDR = p.adjust(p, "BH")) |> ungroup() |> arrange(contrasto, p)
write.csv(gs, file.path(OUT, "E_GeneSets_inflammation_v8.csv"), row.names = FALSE)
message("\n== 5. Gruppi di geni (modello lotto + eta'): n. test con p < 0.05 e FDR minimo, per contrasto")
print(as.data.frame(gs |> group_by(contrasto, origine) |> summarise(n_test = n(), n_p05 = sum(p < 0.05), n_FDR05 = sum(FDR < 0.05), FDR_min = signif(min(FDR), 2), .groups = "drop")), row.names = FALSE)
if (any(gs$FDR < 0.1)) { message("Con FDR < 0.10:"); print(as.data.frame(gs |> filter(FDR < 0.1) |> mutate(p = signif(p, 2), FDR = signif(FDR, 2))), row.names = FALSE) }

sink(file.path(OUT, "session_info_Overview_v8.txt")); cat("06 Overview donor-level v8 -", format(Sys.time()), "\nCromosomi:", chrom_source, "\n\n"); print(sessionInfo()); sink()
message("\n06 OVERVIEW v8 COMPLETATO -> ", OUT)
