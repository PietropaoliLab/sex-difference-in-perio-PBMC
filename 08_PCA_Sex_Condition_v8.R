# ==============================================================================
# 08 — FIGURA FINALE: PCA dei trascrittomi per sesso e condizione                 v8
# PBMC scRNA-seq: Sexual Dimorphism in Periodontitis
# ==============================================================================
# DOMANDA
#   I trascrittomi di femmine e maschi sono lontani nei sani e si avvicinano nella parodontite?
#
# COME E' COSTRUITA (da riportare in legenda / Methods)
#   - Un punto = un DONATORE (27), non una cellula: in una PCA di 270.000 cellule la varianza e'
#     quasi tutta "tipo cellulare" e i quattro gruppi non si distinguono; inoltre l'unita' statistica
#     e' il donatore.
#   - Geni dei cromosomi X e Y esclusi (XIST e i geni dell'Y separerebbero i sessi per costruzione).
#     Restano solo i geni con posizione autosomica nota.
#   - Indipendente dalle frequenze dei tipi cellulari: il profilo di ogni donatore e' la media, a
#     pesi uguali, dei profili (logCPM) dei singoli tipi cellulari. Cosi' un donatore con piu'
#     linfociti T CD4+ non si sposta nella PCA solo per la sua composizione cellulare.
#     (La variante "PBMC intero", che invece risente della composizione, e' salvata a parte.)
#   - Versione principale: nessuna correzione (ne' lotto di allineamento, che coincide in parte con sesso e malattia,
#     ne' eta'). Le versioni corrette per eta', lotto e numero di cellule sono salvate come FigSupp_* (sensibilita').
#   - PCA sui 2000 geni piu' variabili, centrati e scalati.
#   - Test: distanza fra i centroidi F e M nei sani e nella parodontite, nello spazio delle prime
#     N_PC_TEST componenti; p-value per permutazione del sesso entro condizione (N_PERM volte).
#
# INPUT  : 04_Results_v8/Step9_Pseudobulk_v8/Pseudobulk_counts_byCelltype_v8.rds  (dallo script 05)
# OUTPUT : 04_Results_v8/Step10_PCA_v8/
#            FigFinal_PCA_SexByCondition_v8.pdf/.tiff          (pannello unico, figura finale: Marte = maschi, Venere = femmine,
#                                                               verde = sani, prugna = parodontite)
#            FigFinal_PCA_SexByCondition_wholePBMC_v8.pdf/.tiff (variante non standardizzata)
#            PCA_coordinates_v8.csv, PCA_centroid_distance_tests_v8.csv
# TEMPO  : meno di un minuto.
# ==============================================================================

BASE    <- Sys.getenv("PBMC_BASE", ".")
IN_RDS  <- file.path(BASE, "04_Results_v8", "Step9_Pseudobulk_v8", "Pseudobulk_counts_byCelltype_v8.rds")
NC_CSV  <- file.path(BASE, "04_Results_v8", "Step9_Pseudobulk_v8", "PB_cells_per_donor_celltype.csv")   # cellule per donatore e tipo
OUT_DIR <- path.expand(file.path(BASE, "04_Results_v8", "Step10_PCA_v8"))
N_HVG     <- 2000
N_PC_TEST <- 5          # componenti usate per le distanze fra centroidi
N_PERM    <- if (exists("N_PERM_TEST")) N_PERM_TEST else 10000
DM_LABEL  <- "Diabetes"
# [17 nov 2026] eta': letta dai metadati e usata solo nelle versioni di sensibilita' (FigSupp_*AgeAdj*).
META_V8   <- file.path(BASE, "01_Metadata", "Metadata_campioni_v8.csv")
SEED      <- 2024

suppressPackageStartupMessages({ library(edgeR); library(limma); library(dplyr); library(tidyr); library(readr); library(ggplot2); library(patchwork) })
select <- dplyr::select; filter <- dplyr::filter
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
set.seed(SEED)

SexCols  <- c("F" = "#F88B9D", "M" = "#8ECEFD")
SexDark  <- c("F" = "#C2456A", "M" = "#2F7FBF")
MyTheme <- theme(panel.background = element_rect(fill = "white", colour = NA),
                 panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5),
                 axis.text = element_text(colour = "black", size = 10), axis.title = element_text(colour = "black", face = "bold"),
                 panel.grid = element_blank(), legend.key = element_blank(), legend.background = element_blank())

if (!file.exists(path.expand(IN_RDS))) stop("File non trovato: ", IN_RDS, "\n  Eseguire prima 05_Pseudobulk_DonorLevel_v8.R")
x <- readRDS(path.expand(IN_RDS)); pb <- x$counts; donors <- x$donors
donors$Group <- factor(paste(donors$Condition, donors$Sex), levels = c("Healthy F", "Healthy M", "Periodontitis F", "Periodontitis M"))
donors$Diabetes <- donors$Disease == DM_LABEL
if (!file.exists(path.expand(META_V8))) stop("File non trovato: ", META_V8, " (serve l'eta' dei donatori)")
m8 <- read.csv(path.expand(META_V8)); donors$Age <- m8$Age[match(donors$SampleID, m8$Geo_accession)]
if (anyNA(donors$Age)) stop("Eta' mancante per: ", paste(donors$SampleID[is.na(donors$Age)], collapse = ", "))
message("Eta' media per gruppo:"); print(round(tapply(donors$Age, donors$Group, mean), 1))
# [17 nov 2026] numero di cellule per donatore (dopo il QC): fattore tecnico che pesa sul profilo (nello script 07
#   spiega circa il 13% della variabilita' fra donatori). Entra come covariata (log10) in una variante di sensibilita'.
if (!file.exists(path.expand(NC_CSV))) stop("File non trovato: ", NC_CSV, " (prodotto dallo script 05)")
nc <- read.csv(path.expand(NC_CSV)); tot <- tapply(nc$n_cells, nc$SampleID, sum)
donors$log10_cells <- log10(as.numeric(tot[donors$SampleID]))
if (anyNA(donors$log10_cells)) stop("Numero di cellule mancante per qualche donatore")
message("Donatori: ", nrow(donors)); print(table(donors$Group))

# ---- geni autosomici ---------------------------------------------------------
all_genes <- Reduce(union, lapply(pb, rownames))
chr_map <- if (exists("CHR_MAP_TEST")) CHR_MAP_TEST[all_genes] else {       # CHR_MAP_TEST: solo nei test automatici
  if (requireNamespace("org.Hs.eg.db", quietly = TRUE))
    suppressMessages(suppressWarnings(AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db, keys = all_genes, keytype = "SYMBOL",
                                                            column = "CHR", multiVals = "first")))
  else if (file.exists(path.expand(file.path(BASE, "01_Metadata", "Gene_chromosome_v8.csv")))) setNames(rep(NA_character_, length(all_genes)), all_genes)
  else stop("Serve org.Hs.eg.db (o la tabella Gene_chromosome_v8.csv dello script 06) per escludere i cromosomi X e Y")
}
names(chr_map) <- all_genes
# [17 nov 2026] org.Hs.eg.db non conosce la posizione di ~3.700 geni (RNA non codificanti con nome di clone, es.
#   AC006157.1): prima venivano esclusi tutti. Se esiste la tabella dello script 06 (cromosoma da Ensembl per tutti i
#   geni) la si usa: cosi' si escludono solo i geni X, Y e mitocondriali, e quelli davvero senza posizione.
GENE_CHR <- path.expand(file.path(BASE, "01_Metadata", "Gene_chromosome_v8.csv"))
if (!exists("CHR_MAP_TEST") && file.exists(GENE_CHR)) {
  gc_tab <- read.csv(GENE_CHR); ens_chr <- setNames(gc_tab$chromosome, gc_tab$gene)[all_genes]
  n_rescued <- sum(is.na(chr_map) & !is.na(ens_chr))
  chr_map <- ifelse(!is.na(ens_chr), ens_chr, chr_map); names(chr_map) <- all_genes
  message("Cromosomi da Ensembl (Gene_chromosome_v8.csv); geni recuperati rispetto a org.Hs.eg.db: ", n_rescued)
} else if (!exists("CHR_MAP_TEST")) message("NB: Gene_chromosome_v8.csv non trovato (script 06): i geni senza posizione in org.Hs.eg.db sono esclusi")
autosomal <- names(chr_map)[!is.na(chr_map) & chr_map %in% as.character(1:22)]
message("Geni: ", length(all_genes), " | autosomici con posizione nota: ", length(autosomal),
        " | esclusi X: ", sum(chr_map == "X", na.rm = TRUE), ", Y: ", sum(chr_map == "Y", na.rm = TRUE),
        ", senza posizione o mitocondriali: ", sum(is.na(chr_map) | !chr_map %in% c(as.character(1:22), "X", "Y")))

# ---- profili per donatore ----------------------------------------------------
logcpm_ct <- function(m) {                         # logCPM (TMM) di un tipo cellulare, geni autosomici espressi
  m <- m[intersect(rownames(m), autosomal), , drop = FALSE]
  y <- DGEList(m); keep <- filterByExpr(y, group = donors[colnames(m), "Group"])
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- if (exists("normLibSizes", envir = asNamespace("edgeR"))) edgeR::normLibSizes(y) else calcNormFactors(y)
  cpm(y, log = TRUE, prior.count = 2)
}
ct_all <- names(pb)[vapply(pb, function(m) all(donors$SampleID %in% colnames(m)), logical(1))]
if (length(ct_all) < 2) stop("Meno di due tipi cellulari presenti in tutti i donatori")
message("Tipi cellulari presenti in tutti i donatori (usati per il profilo standardizzato): ", paste(ct_all, collapse = ", "))
lc <- lapply(pb[ct_all], logcpm_ct)
g_common <- Reduce(intersect, lapply(lc, rownames))
expr_std <- Reduce(`+`, lapply(lc, function(m) m[g_common, donors$SampleID])) / length(lc)     # media a pesi uguali
whole <- Reduce(`+`, lapply(pb, function(m) { o <- matrix(0, length(all_genes), nrow(donors), dimnames = list(all_genes, donors$SampleID))
                                              o[rownames(m), colnames(m)] <- m; o }))
expr_whole <- logcpm_ct(whole)[, donors$SampleID]

# ---- PCA + test --------------------------------------------------------------
run_pca <- function(expr, label, adj_age = TRUE, adj_cells = FALSE, adj_batch = TRUE, n_hvg = N_HVG, scale_genes = TRUE) {
  des <- model.matrix(~ Group, donors)
  cv <- cbind(Age = donors$Age - mean(donors$Age), Cells = donors$log10_cells - mean(donors$log10_cells))[, c(adj_age, adj_cells), drop = FALSE]
  use_b <- adj_batch && length(unique(donors$Batch)) > 1
  if (use_b || ncol(cv)) expr <- removeBatchEffect(expr, batch = if (use_b) donors$Batch else NULL,
                                                   covariates = if (ncol(cv)) cv else NULL, design = des)
  adj_txt <- paste(c(if (use_b) "batch", if (adj_age) "age", if (adj_cells) "number of cells"), collapse = ", ")
  if (!nzchar(adj_txt)) adj_txt <- "nothing"
  label <- paste0(label, " | adjusted for ", adj_txt)
  v <- apply(expr, 1, var); v <- v[v > 0]; top <- names(sort(v, decreasing = TRUE))[seq_len(min(n_hvg, length(v)))]
  pc <- prcomp(t(expr[top, ]), center = TRUE, scale. = scale_genes)
  ve <- 100 * pc$sdev^2 / sum(pc$sdev^2)
  k  <- min(N_PC_TEST, ncol(pc$x))
  S  <- pc$x[, seq_len(k), drop = FALSE]
  cdist <- function(sex, idx) { f <- idx & sex == "F"; m <- idx & sex == "M"
    sqrt(sum((colMeans(S[f, , drop = FALSE]) - colMeans(S[m, , drop = FALSE]))^2)) }
  test_set <- function(keep, set_label) {
    isH <- keep & donors$Condition == "Healthy"; isP <- keep & donors$Condition == "Periodontitis"
    obs <- c(dH = cdist(donors$Sex, isH), dP = cdist(donors$Sex, isP)); obs["delta"] <- obs["dH"] - obs["dP"]
    perm <- t(replicate(N_PERM, { s <- donors$Sex; s[isH] <- sample(s[isH]); s[isP] <- sample(s[isP])
                                  c(cdist(s, isH), cdist(s, isP)) }))
    pd <- perm[, 1] - perm[, 2]
    tibble(profile = label, batch_adjusted = use_b, age_adjusted = adj_age, cells_adjusted = adj_cells, donor_set = set_label, n_PCs = k,
           n_F_Healthy = sum(isH & donors$Sex == "F"), n_M_Healthy = sum(isH & donors$Sex == "M"),
           n_F_Perio = sum(isP & donors$Sex == "F"), n_M_Perio = sum(isP & donors$Sex == "M"),
           dist_FM_Healthy = obs[["dH"]], p_Healthy = (1 + sum(perm[, 1] >= obs[["dH"]])) / (N_PERM + 1),
           dist_FM_Perio = obs[["dP"]],   p_Perio   = (1 + sum(perm[, 2] >= obs[["dP"]])) / (N_PERM + 1),
           delta_Healthy_minus_Perio = obs[["delta"]],
           p_delta_one_sided = (1 + sum(pd >= obs[["delta"]])) / (N_PERM + 1),
           p_delta_two_sided = (1 + sum(abs(pd) >= abs(obs[["delta"]]))) / (N_PERM + 1))
  }
  tests <- bind_rows(test_set(rep(TRUE, nrow(donors)), "All donors"),
                     if (sum(!donors$Diabetes & donors$Condition == "Periodontitis" & donors$Sex == "F") >= 2)
                       test_set(!donors$Diabetes, "Without diabetics"))
  list(coords = cbind(donors[, c("SampleID", "Sex", "Condition", "Batch", "Disease", "Group", "Age")], pc$x[, seq_len(min(10, ncol(pc$x)))], profile = label),
       ve = ve, tests = tests, n_genes = length(top), adj_age = adj_age, adj_txt = adj_txt)
}
fmt_p <- function(p) if (p < 0.001) "< 0.001" else sprintf("= %.3f", p)
# [17 nov 2026] figura semplice: un simbolo per donatore, niente centroidi, linee o aree.
#   maschi = scudo di Marte, femmine = specchio di Venere; colore = condizione (verde = sani, prugna = parodontite).
#   I simboli sono disegnati come linee (non come caratteri di testo), quindi escono uguali in PDF e TIFF su
#   qualunque computer, senza dipendere dai font installati. Con coord_equal hanno sempre la forma corretta.
CondCols <- c("Healthy" = "#C7E9B4", "Periodontitis" = "#8C5383")
MARK_DIABETES <- TRUE      # punto nero al centro del simbolo per i donatori con diabete (FALSE = nessun segno)
sex_glyph_paths <- function(x, y, sex, r, id) {
  th <- seq(0, 2 * pi, length.out = 49)
  out <- list(data.frame(pid = paste0(id, "_c"), x = x + r * cos(th), y = y + r * sin(th)))
  if (sex == "M") {                                   # Marte: freccia a 45 gradi in alto a destra
    a <- c(cos(pi / 4), sin(pi / 4)); s0 <- c(x, y) + r * a; s1 <- c(x, y) + 2.25 * r * a; h <- 0.85 * r
    out <- c(out, list(data.frame(pid = paste0(id, "_s"), x = c(s0[1], s1[1]), y = c(s0[2], s1[2])),
                       data.frame(pid = paste0(id, "_h"), x = c(s1[1] - h, s1[1], s1[1]), y = c(s1[2], s1[2], s1[2] - h))))
  } else {                                            # Venere: asta verso il basso con croce
    out <- c(out, list(data.frame(pid = paste0(id, "_s"), x = c(x, x), y = c(y - r, y - 2.3 * r)),
                       data.frame(pid = paste0(id, "_x"), x = c(x - 0.6 * r, x + 0.6 * r), y = c(y - 1.65 * r, y - 1.65 * r))))
  }
  do.call(rbind, out)
}
glyph_layers <- function(g, r, lw = 1.15) {          # g: data.frame con x, y, Sex, Condition, id, (Diabetes)
  paths <- do.call(rbind, lapply(seq_len(nrow(g)), function(i)
    cbind(sex_glyph_paths(g$x[i], g$y[i], g$Sex[i], r, g$id[i]), Condition = g$Condition[i])))
  circ <- paths[grepl("_c$", paths$pid), ]
  list(geom_polygon(data = circ, aes(x, y, group = pid), fill = "white", colour = NA, inherit.aes = FALSE),
       geom_path(data = paths, aes(x, y, group = pid), colour = "grey25", linewidth = lw + 0.7, lineend = "round", linejoin = "round", inherit.aes = FALSE),
       geom_path(data = paths, aes(x, y, group = pid, colour = Condition), linewidth = lw, lineend = "round", linejoin = "round", inherit.aes = FALSE),
       if (MARK_DIABETES && "Diabetes" %in% names(g) && any(g$Diabetes))
         geom_point(data = g[g$Diabetes, ], aes(x, y), size = 0.9, colour = "black", inherit.aes = FALSE),
       scale_colour_manual(values = CondCols, guide = "none"))
}
plot_pca <- function(r, title) {
  d <- r$coords; t1 <- r$tests[1, ]
  rng <- max(diff(range(d$PC1)), diff(range(d$PC2))); rad <- 0.026 * rng
  g <- data.frame(x = d$PC1, y = d$PC2, Sex = d$Sex, Condition = as.character(d$Condition), id = d$SampleID, Diabetes = d$Disease == DM_LABEL)
  p_main <- ggplot() + glyph_layers(g, rad) +
    coord_equal(xlim = range(d$PC1) + c(-3, 3.5) * rad, ylim = range(d$PC2) + c(-3, 3.5) * rad, expand = FALSE) +
    labs(x = sprintf("PC1 (%.1f%% of variance)", r$ve[1]), y = sprintf("PC2 (%.1f%% of variance)", r$ve[2])) +
    MyTheme + theme(axis.title = element_text(size = 11))
  # legenda disegnata con gli stessi simboli
  key <- data.frame(x = c(0, 0, 0, 0), y = c(3, 2, 1, 0), Sex = c("F", "F", "M", "M"), Condition = c("Healthy", "Periodontitis", "Healthy", "Periodontitis"),
                    id = paste0("k", 1:4), Diabetes = FALSE)
  key_lab <- c("Healthy female", "Periodontitis female", "Healthy male", "Periodontitis male")
  if (MARK_DIABETES && any(g$Diabetes)) { key <- rbind(key, data.frame(x = 0, y = -1, Sex = "F", Condition = "Periodontitis", id = "k5", Diabetes = TRUE)); key_lab <- c(key_lab, "Type 2 diabetes (dot)") }
  p_key <- ggplot() + glyph_layers(key, 0.22, lw = 1) +
    annotate("text", x = 0.75, y = key$y, label = key_lab, hjust = 0, size = 3.6) +
    coord_equal(xlim = c(-0.6, 4.6), ylim = c(min(key$y) - 0.7, 3.7), expand = FALSE) + theme_void()
  p <- if (requireNamespace("patchwork", quietly = TRUE)) patchwork::wrap_plots(p_main, p_key, widths = c(4, 1.35)) else p_main
  p + patchwork::plot_annotation(
    caption = sprintf("One symbol per donor (n = %d); %d autosomal genes; %s removed. %s.\nFemale-male distance (first %d PCs): healthy %.1f (P %s), periodontitis %.1f (P %s); difference P %s (permutation test).",
                      nrow(d), r$n_genes, sub("batch", "alignment batch", r$adj_txt), sub("^[^;]*; *", "", title), t1$n_PCs, t1$dist_FM_Healthy, fmt_p(t1$p_Healthy), t1$dist_FM_Perio, fmt_p(t1$p_Perio), fmt_p(t1$p_delta_two_sided)),
    theme = theme(plot.caption = element_text(size = 7.5, hjust = 0)))
}
save_fig <- function(p, filename, w = 9, h = 6.2) {
  ggsave(file.path(OUT_DIR, paste0(filename, ".pdf")), p, width = w, height = h, device = "pdf")
  ggsave(file.path(OUT_DIR, paste0(filename, ".tiff")), p, width = w, height = h, dpi = 300, device = "tiff", compression = "lzw")
  message("  salvata: ", filename)
}

# [17 nov 2026] VERSIONE PRINCIPALE (scelta del gruppo): NESSUNA correzione (ne' lotto ne' eta').
#   Lotto: coincide in parte con sesso, malattia e diabete (6 femmine su 8 nel lotto 1, 8 maschi malati su 10 e
#   5 diabetici su 6 nel lotto 2); non si puo' escludere che porti differenze reali fra i gruppi.
#   Eta': fa parte del fenotipo immunitario (immunosenescenza) e correggerla potrebbe togliere segnale. Entro
#   ciascuna condizione femmine e maschi hanno eta' simili (sani 41 e 36 anni, malati 58 e 58), quindi il confronto
#   F-M entro condizione ne risente poco. Le versioni corrette restano salvate come analisi di sensibilita' (FigSupp_*).
r_none    <- run_pca(expr_std,   "Composition-standardised (equal weight per cell type)", adj_age = FALSE, adj_batch = FALSE)
r_none_w  <- run_pca(expr_whole, "Whole PBMC pseudobulk (composition-dependent)",         adj_age = FALSE, adj_batch = FALSE)
r_age     <- run_pca(expr_std,   "Composition-standardised (equal weight per cell type)", adj_age = TRUE,  adj_batch = FALSE)
r_age_w   <- run_pca(expr_whole, "Whole PBMC pseudobulk (composition-dependent)",         adj_age = TRUE,  adj_batch = FALSE)
r_std     <- run_pca(expr_std,   "Composition-standardised (equal weight per cell type)", adj_age = TRUE)
r_whole   <- run_pca(expr_whole, "Whole PBMC pseudobulk (composition-dependent)",         adj_age = TRUE)
r_std_n   <- run_pca(expr_std,   "Composition-standardised (equal weight per cell type)", adj_age = FALSE)
r_whole_n <- run_pca(expr_whole, "Whole PBMC pseudobulk (composition-dependent)",         adj_age = FALSE)
r_std_c   <- run_pca(expr_std,   "Composition-standardised (equal weight per cell type)", adj_age = TRUE, adj_cells = TRUE)
r_whole_c <- run_pca(expr_whole, "Whole PBMC pseudobulk (composition-dependent)",         adj_age = TRUE, adj_cells = TRUE)
TT_STD <- "Autosomal genes; profile standardised for cell-type composition"
TT_WH  <- "Autosomal genes; whole-PBMC profile (depends on cell-type composition)"
save_fig(plot_pca(r_none,    TT_STD), "FigFinal_PCA_SexByCondition_v8")                     # principale: nessuna correzione
save_fig(plot_pca(r_none_w,  TT_WH),  "FigFinal_PCA_SexByCondition_wholePBMC_v8")
save_fig(plot_pca(r_age,     TT_STD), "FigSupp_PCA_SexByCondition_AgeAdj_v8")
save_fig(plot_pca(r_std,     TT_STD), "FigSupp_PCA_SexByCondition_BatchAgeAdj_v8")
save_fig(plot_pca(r_std_n,   TT_STD), "FigSupp_PCA_SexByCondition_BatchAdj_v8")
save_fig(plot_pca(r_std_c,   TT_STD), "FigSupp_PCA_SexByCondition_BatchAgeCellsAdj_v8")
# [17 nov 2026] PCA "RAW": il minimo indispensabile. Somma dei conteggi di TUTTE le cellule del donatore (nessuna
#   standardizzazione per la composizione), solo normalizzazione per la profondita' di sequenziamento (CPM in scala
#   logaritmica, senza TMM), TUTTI i geni autosomici espressi (nessuna selezione dei piu' variabili), geni solo
#   centrati (non scalati), nessuna covariata. I conteggi senza nemmeno la normalizzazione per profondita' non si usano:
#   la PCA misurerebbe solo quante letture ha ogni donatore.
raw_counts <- whole[intersect(rownames(whole), autosomal), donors$SampleID]
raw_counts <- raw_counts[rowSums(edgeR::cpm(raw_counts) >= 1) >= 3, ]
expr_raw <- log2(edgeR::cpm(raw_counts) + 1)
r_raw <- run_pca(expr_raw, "Raw: whole-PBMC log2(CPM+1), all expressed autosomal genes, centred only",
                 adj_age = FALSE, adj_batch = FALSE, n_hvg = Inf, scale_genes = FALSE)
save_fig(plot_pca(r_raw, "Autosomal genes; RAW whole-PBMC profile (log2 CPM, no TMM, no gene selection, no scaling, no covariates)"), "FigSupp_PCA_SexByCondition_RAW_v8")
message("PCA raw: ", nrow(expr_raw), " geni autosomici espressi (CPM >= 1 in almeno 3 donatori)")
res_all <- list(r_raw, r_none, r_none_w, r_age, r_age_w, r_std, r_whole, r_std_n, r_whole_n, r_std_c, r_whole_c)
write_csv(bind_rows(lapply(res_all, `[[`, "coords")), file.path(OUT_DIR, "PCA_coordinates_v8.csv"))
tests <- bind_rows(lapply(res_all, `[[`, "tests"))
write_csv(tests, file.path(OUT_DIR, "PCA_centroid_distance_tests_v8.csv"))
message("\n===== Distanza fra i centroidi F e M (permutazioni: ", N_PERM, ") =====")
print(as.data.frame(tests |> mutate(across(where(is.numeric), ~ signif(.x, 3))) |>
                      select(profile, donor_set, dist_FM_Healthy, p_Healthy, dist_FM_Perio, p_Perio, delta_Healthy_minus_Perio, p_delta_two_sided)))
message("\n08 PCA COMPLETATA - output in: ", OUT_DIR)
