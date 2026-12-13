# ==============================================================================
# 14 — PROFILO INFIAMMATORIO DIMORFICO A LIVELLO DI DONATORE                                   v8
# ==============================================================================
# Domanda: le differenze fra donne e uomini nei programmi infiammatori/immunitari dei PBMC sono
# presenti nei sani e si riducono nella parodontite? E chi si muove: le donne, gli uomini o entrambi?
#
# Metodo (unita' statistica = donatore, mai la cellula)
#  1. Per ogni tipo cellulare: pseudobulk dello script 05, filterByExpr, TMM, log2-CPM (voom E).
#  2. Punteggio di un gruppo di geni per donatore = media degli z-score (fra donatori) dei geni del gruppo
#     (>= 5 geni presenti). 14 gruppi "infiammatori/immunitari" (8 Hallmark + 6 curati, gli stessi dello script 07)
#     e, come termine di paragone, gli altri 42 Hallmark.
#  3. limma sui punteggi, disegno ~ 0 + gruppo(4) + lotto + eta' (lo stesso modello dello script 07).
#     Contrasti: F-M nei sani, F-M nella parodontite, interazione, malati-sani nelle F, malati-sani nei M.
#  4. Indice di appiattimento D = media|F-M sani| - media|F-M parodontite| sulle 98 combinazioni
#     (14 gruppi x 7 tipi cellulari). Test per permutazione: le etichette sani/malati vengono rimescolate
#     DENTRO ciascun sesso (4+5 F, 7+11 M), il modello viene rifatto ogni volta. Il test tiene conto che
#     i gruppi hanno numerosita' diverse (con meno donatori le stime sono piu' rumorose: il confronto e'
#     calibrato contro questa asimmetria).
#  5. Test separati "c'e' dimorfismo nei sani?" e "c'e' dimorfismo nella parodontite?": il sesso viene
#     rimescolato dentro ciascuna condizione.
#  5b. Test direzionali (AGGIUNTI DOPO aver visto, nei risultati fry dello script 07, che i punteggi sono piu'
#     alti nelle donne sane: vanno dichiarati come post hoc): media CON SEGNO di F-M nei sani e nella
#     parodontite (sesso rimescolato dentro condizione) e differenza fra le due (condizione rimescolata dentro sesso).
#  6. Sensibilita': senza correzione; senza diabetici; senza PD3 (GSM7818508, XIST positivo);
#     lotto + eta' + stato tecnico; lotto + ditta di sequenziamento (dati di Lee) + eta'.
#
# INPUT  04_Results_v8/Step9_Pseudobulk_v8/Pseudobulk_counts_byCelltype_v8.rds (script 05)
#        04_Results_v8/Step9_Pseudobulk_v8/PB_cells_per_donor_celltype.csv     (script 05)
#        01_Metadata/Metadata_campioni_v8.csv
#        pacchetto msigdbr (Hallmark). Se manca: install.packages("msigdbr")
# OUTPUT 04_Results_v8/Inflammatory_Dimorphism_v8/
#   INF_scores_per_donor_v8.csv          punteggio per donatore x tipo cellulare x gruppo di geni
#   INF_contrasts_v8.csv                 stime limma per tutti i contrasti e tutte le analisi di sensibilita'
#   INF_flattening_tests_v8.csv          indice D, permutazioni, test di dimorfismo per condizione
#   INF_who_moves_v8.csv                 malati-sani nelle F e nei M per i gruppi piu' alti nelle donne sane
#   INF_concordance_with_fry_v8.csv      confronto con i risultati fry dello script 07 (se presenti)
#   INF_CellChat_inflammatory_pathways_*.csv  stessa domanda sulle vie CellChat infiammatorie (se c'e' l'output dello script 12)
#   INF_Fig1_heatmap_FM.pdf, INF_Fig2_permutation.pdf, INF_Fig3_who_moves.pdf, INF_Fig4_examples.pdf
# Tempo: circa 5-10 minuti (2000 permutazioni per ciascuna delle 5 analisi).
# ==============================================================================
suppressPackageStartupMessages({ library(edgeR); library(limma); library(dplyr); library(tidyr); library(ggplot2) })
options(stringsAsFactors = FALSE)
set.seed(20261117)

BASE   <- Sys.getenv("PBMC_BASE", ".")
RES    <- path.expand(file.path(BASE, "04_Results_v8"))
PB_RDS <- file.path(RES, "Step9_Pseudobulk_v8", "Pseudobulk_counts_byCelltype_v8.rds")
NC_CSV <- file.path(RES, "Step9_Pseudobulk_v8", "PB_cells_per_donor_celltype.csv")
META   <- path.expand(file.path(BASE, "01_Metadata", "Metadata_campioni_v8.csv"))
FRY    <- file.path(RES, "Overview_DonorLevel_v8", "E_GeneSets_inflammation_v8.csv")
OUT    <- file.path(RES, "Inflammatory_Dimorphism_v8")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
for (f in c(PB_RDS, NC_CSV)) if (!file.exists(f)) stop("File non trovato: ", f)
# Metadati: prima 01_Metadata/Metadata_campioni_v8.csv; se Google Drive non l'ha ancora sincronizzato sul Mac,
# si usa la tabella donatori dello script 07 (eta' identica) e l'analisi con la ditta di sequenziamento viene saltata.
DONOR_TAB <- file.path(RES, "Overview_DonorLevel_v8", "A_Donor_table_v8.csv")
if (!file.exists(META)) {
  alt <- list.files(path.expand(c(BASE, file.path(BASE, "01_Metadata"), file.path(BASE, "01_Metadata", "meta"))),
                    pattern = "^Metadata_campioni_v8.*\\.csv$", full.names = TRUE)
  if (length(alt)) { META <- alt[1]; message("Metadati trovati in: ", META)
  } else if (file.exists(DONOR_TAB)) { META <- NA; message("ATTENZIONE: Metadata_campioni_v8.csv non trovato in 01_Metadata (Drive non sincronizzato?).\n",
                                         "  Uso l'eta' di ", DONOR_TAB, "; l'analisi con la ditta di sequenziamento viene saltata.")
  } else stop("Non trovo ne' ", META, " ne' ", DONOR_TAB)
}

MIN_CELLS <- 20; MIN_GENES <- 5; N_PERM <- as.integer(Sys.getenv("PBMC_NPERM", "2000"))
PD3 <- "GSM7818508"
TECH_GENES <- c("PLCG2", "MTRNR2L12", "H1-3", "H1-4", "H2AC20")

# ------------------------------ 1. DATI ---------------------------------------
x   <- readRDS(PB_RDS); pb <- x$counts
don <- as.data.frame(x$donors); rownames(don) <- don$SampleID
nc  <- read.csv(NC_CSV)
md  <- if (!is.na(META)) read.csv(META) else { a <- read.csv(DONOR_TAB); data.frame(Geo_accession = a$SampleID, Age = a$Age) }
don$Age <- md$Age[match(don$SampleID, md$Geo_accession)]
don$Provider <- if ("Seq_company_Lee" %in% colnames(md)) make.names(md$Seq_company_Lee[match(don$SampleID, md$Geo_accession)]) else NA
if (anyNA(don$Age)) stop("Eta' mancante")
don$Sex <- factor(don$Sex, c("M", "F")); don$Condition <- factor(don$Condition, c("Healthy", "Periodontitis"))
don$grp <- factor(paste(substr(don$Condition, 1, 1), don$Sex, sep = "_"), c("H_M", "H_F", "P_M", "P_F"))
lc_all <- lapply(pb, function(m) cpm(normLibSizes(DGEList(m)), log = TRUE, prior.count = 1))
don$TechScore <- rowMeans(sapply(lc_all, function(y) { g <- intersect(TECH_GENES, rownames(y)); v <- setNames(rep(NA_real_, nrow(don)), don$SampleID)
  v[colnames(y)] <- colMeans(y[g, , drop = FALSE]); v }), na.rm = TRUE)[don$SampleID]
ids_for <- function(ct, pool) { ok <- nc$SampleID[nc$celltype == ct & nc$n_cells >= MIN_CELLS]; intersect(intersect(colnames(pb[[ct]]), ok), pool) }
message("Donatori: ", nrow(don)); print(table(don$grp))

# ------------------------------ 2. GRUPPI DI GENI -----------------------------
curated <- list(   # identici allo script 07
  NFkB_TNF = c("TNF","IL1B","IL6","CXCL8","CXCL2","CXCL3","CCL3","CCL4","CCL3L1","CCL4L2","NFKBIA","NFKBIZ","TNFAIP3","TNFAIP6","PTGS2","IER3","ICAM1","SOD2","NFKB1","NFKB2","RELB","BIRC3","TRAF1","CCL20","IL1A","IL1RN","NLRP3","PLAUR"),
  Interferon = c("ISG15","IFI6","IFI27","IFI44","IFI44L","IFIT1","IFIT2","IFIT3","IFITM1","IFITM3","MX1","MX2","OAS1","OAS2","OAS3","OASL","RSAD2","STAT1","IRF7","XAF1","EPSTI1","HERC5","LY6E","ISG20","USP18","CMPK2","SIGLEC1","EIF2AK2","SAMD9L","PARP9","IFIH1"),
  Myeloid_alarmins = c("S100A8","S100A9","S100A12","RETN","MNDA","CSF3R","FPR1","VCAN","FCN1","LYZ","CD14","SELL","PADI4","MMP9"),
  AP1_immediate_early = c("FOS","FOSB","JUN","JUNB","JUND","DUSP1","IER2","KLF2","KLF6","ZFP36","NR4A1","NR4A2","EGR1","ATF3","PPP1R15A","CD69"),
  Cytotoxicity = c("GZMB","GZMH","GZMA","GZMK","PRF1","GNLY","NKG7","FGFBP2","CST7","KLRD1","CTSW"),
  MHC_class_II = c("HLA-DRA","HLA-DRB1","HLA-DRB5","HLA-DPA1","HLA-DPB1","HLA-DQA1","HLA-DQB1","HLA-DMA","HLA-DMB","CD74","CIITA"))
if (!requireNamespace("msigdbr", quietly = TRUE)) stop("Installare msigdbr: install.packages('msigdbr')")
hm <- tryCatch(msigdbr::msigdbr(species = "Homo sapiens", collection = "H"), error = function(e) msigdbr::msigdbr(species = "Homo sapiens", category = "H"))
hall <- split(hm$gene_symbol, hm$gs_name); hall <- lapply(hall, unique)
INFL_HALL <- paste0("HALLMARK_", c("INFLAMMATORY_RESPONSE", "TNFA_SIGNALING_VIA_NFKB", "IL6_JAK_STAT3_SIGNALING", "INTERFERON_GAMMA_RESPONSE",
                                    "INTERFERON_ALPHA_RESPONSE", "COMPLEMENT", "IL2_STAT5_SIGNALING", "ALLOGRAFT_REJECTION"))
sets <- c(curated, hall)
set_class <- setNames(ifelse(names(sets) %in% c(names(curated), INFL_HALL), "infiammatorio/immunitario", "altro Hallmark"), names(sets))
message("Gruppi di geni: ", length(sets), " (", sum(set_class == "infiammatorio/immunitario"), " infiammatori/immunitari); msigdbr ", packageVersion("msigdbr"))

# ------------------------------ 3. PUNTEGGI -----------------------------------
make_scores <- function(pool) {     # lista per tipo cellulare: matrice gruppi x donatori
  lapply(setNames(names(pb), names(pb)), function(ct) {
    ids <- ids_for(ct, pool); d <- don[ids, ]; if (any(table(droplevels(d$grp)) < 2) || nlevels(droplevels(d$grp)) < 4) return(NULL)
    y <- DGEList(pb[[ct]][, ids]); y <- y[filterByExpr(y, group = d$grp), , keep.lib.sizes = FALSE]; y <- normLibSizes(y)
    E <- voom(y)$E; Z <- t(scale(t(E))); Z[!is.finite(Z)] <- 0
    S <- t(sapply(sets, function(g) { g <- intersect(g, rownames(Z)); if (length(g) < MIN_GENES) rep(NA_real_, ncol(Z)) else colMeans(Z[g, , drop = FALSE]) }))
    colnames(S) <- ids; S[rowSums(is.na(S)) == 0, , drop = FALSE] })
}
CONTR <- c(Sex_in_Healthy = "H_F - H_M", Sex_in_Periodontitis = "P_F - P_M", Interaction = "(P_F - P_M) - (H_F - H_M)",
           Perio_vs_Healthy_in_F = "P_F - H_F", Perio_vs_Healthy_in_M = "P_M - H_M")
fit_scores <- function(SC, d_all, covs, grp_override = NULL) {
  bind_rows(lapply(names(SC), function(ct) { S <- SC[[ct]]; if (is.null(S)) return(NULL); d <- d_all[colnames(S), ]
    if (!is.null(grp_override)) d$grp <- grp_override[colnames(S)]
    covs2 <- covs[vapply(covs, function(v) length(unique(d[[v]])) > 1, logical(1))]
    des <- model.matrix(as.formula(paste("~ 0 + grp", if (length(covs2)) paste("+", paste(covs2, collapse = " + ")))), d); colnames(des) <- sub("^grp", "", colnames(des))
    if (qr(des)$rank < ncol(des)) return(NULL)
    f <- lmFit(S, des); cm <- makeContrasts(contrasts = CONTR, levels = des); colnames(cm) <- names(CONTR); f2 <- eBayes(contrasts.fit(f, cm))
    bind_rows(lapply(names(CONTR), function(k) data.frame(celltype = ct, set = rownames(S), contrast = k, estimate = f2$coefficients[, k],
      t = f2$t[, k], P = f2$p.value[, k]))) }))
}
D_stat <- function(r) { w <- r |> filter(set_class[set] == "infiammatorio/immunitario") |> select(celltype, set, contrast, estimate) |>
    pivot_wider(names_from = contrast, values_from = estimate)
  c(D = mean(abs(w$Sex_in_Healthy)) - mean(abs(w$Sex_in_Periodontitis)), mean_abs_H = mean(abs(w$Sex_in_Healthy)), mean_abs_P = mean(abs(w$Sex_in_Periodontitis)),
    frac_H_gt_P = mean(abs(w$Sex_in_Healthy) > abs(w$Sex_in_Periodontitis))) }
D_stat_other <- function(r) { w <- r |> filter(set_class[set] != "infiammatorio/immunitario") |> select(celltype, set, contrast, estimate) |> pivot_wider(names_from = contrast, values_from = estimate)
  mean(abs(w$Sex_in_Healthy)) - mean(abs(w$Sex_in_Periodontitis)) }

fast_D <- function(SC, d_all, covs, grp_override) {   # versione veloce per le permutazioni: solo le stime F-M
  INF <- names(set_class)[set_class == "infiammatorio/immunitario"]; eh <- ep <- c()
  for (ct in names(SC)) { S <- SC[[ct]]; if (is.null(S)) next; S <- S[intersect(INF, rownames(S)), , drop = FALSE]; d <- d_all[colnames(S), ]
    d$grp <- grp_override[colnames(S)]; covs2 <- covs[vapply(covs, function(v) length(unique(d[[v]])) > 1, logical(1))]
    des <- model.matrix(as.formula(paste("~ 0 + grp", if (length(covs2)) paste("+", paste(covs2, collapse = " + ")))), d); colnames(des) <- sub("^grp", "", colnames(des))
    if (qr(des)$rank < ncol(des)) next
    B <- t(qr.coef(qr(des), t(S))); eh <- c(eh, B[, "H_F"] - B[, "H_M"]); ep <- c(ep, B[, "P_F"] - B[, "P_M"]) }
  c(D = mean(abs(eh)) - mean(abs(ep)), mean_abs_H = mean(abs(eh)), mean_abs_P = mean(abs(ep)), mean_signed_H = mean(eh), mean_signed_P = mean(ep),
    D_signed = mean(eh) - mean(ep))
}
perm_within <- function(d, fixed, shuffled) {   # rimescola 'shuffled' dentro ciascun livello di 'fixed'
  g <- d[[shuffled]]; for (lv in unique(d[[fixed]])) { i <- which(d[[fixed]] == lv); g[i] <- g[i][sample.int(length(i))] }
  factor(paste(substr(if (shuffled == "Condition") g else d$Condition, 1, 1), if (shuffled == "Sex") g else d$Sex, sep = "_"), c("H_M", "H_F", "P_M", "P_F"))
}

ANALYSES <- list(
  main          = list(pool = don$SampleID,                                covs = c("Batch", "Age"),             label = "Lotto + eta' (principale)"),
  unadjusted    = list(pool = don$SampleID,                                covs = character(0),                 label = "Nessuna correzione"),
  no_diabetics  = list(pool = don$SampleID[don$Disease != "Diabetes"],     covs = c("Batch", "Age"),             label = "Lotto + eta', senza diabetici"),
  no_PD3        = list(pool = setdiff(don$SampleID, PD3),                  covs = c("Batch", "Age"),             label = "Lotto + eta', senza PD3 (GSM7818508)"),
  tech          = list(pool = don$SampleID,                                covs = c("Batch", "Age", "TechScore"), label = "Lotto + eta' + stato tecnico"),
  provider      = list(pool = don$SampleID,                                covs = c("Batch", "Provider", "Age"),  label = "Lotto + ditta di sequenziamento + eta'"))
if (all(is.na(don$Provider))) ANALYSES$provider <- NULL   # metadati senza la ditta di sequenziamento

all_res <- list(); tests <- list(); scores_main <- NULL
for (a in names(ANALYSES)) {
  A <- ANALYSES[[a]]; d <- don[A$pool, ]; SC <- make_scores(A$pool); if (a == "main") scores_main <- SC
  r <- fit_scores(SC, d, A$covs); r$analysis <- a; all_res[[a]] <- r
  obs <- D_stat(r); obs_other <- D_stat_other(r)
  nperm <- N_PERM
  nullC <- replicate(nperm, fast_D(SC, d, A$covs, setNames(perm_within(d, "Sex", "Condition"), rownames(d)))[c("D", "D_signed")]); nullD <- nullC["D", ]
  nullH <- replicate(nperm, fast_D(SC, d, A$covs, setNames(perm_within(d, "Condition", "Sex"), rownames(d)))[c("mean_abs_H", "mean_abs_P", "mean_signed_H", "mean_signed_P")])
  chk <- fast_D(SC, d, A$covs, setNames(d$grp, rownames(d))); if (abs(chk["D"] - obs["D"]) > 1e-8) stop("controllo interno fallito: stima veloce diversa da limma")
  tests[[a]] <- data.frame(analysis = a, label = A$label, n_donors = nrow(d), n_F_H = sum(d$grp == "H_F"), n_M_H = sum(d$grp == "H_M"), n_F_P = sum(d$grp == "P_F"), n_M_P = sum(d$grp == "P_M"),
    n_scores = sum(r$contrast == "Sex_in_Healthy" & set_class[r$set] == "infiammatorio/immunitario"),
    mean_abs_FM_Healthy = obs["mean_abs_H"], mean_abs_FM_Perio = obs["mean_abs_P"], D_flattening = obs["D"], frac_scores_H_gt_P = obs["frac_H_gt_P"],
    p_D_one_sided = (1 + sum(nullD >= obs["D"])) / (nperm + 1), p_D_two_sided = (1 + sum(abs(nullD) >= abs(obs["D"]))) / (nperm + 1),
    p_dimorphism_Healthy = (1 + sum(nullH["mean_abs_H", ] >= obs["mean_abs_H"])) / (nperm + 1),
    p_dimorphism_Perio = (1 + sum(nullH["mean_abs_P", ] >= obs["mean_abs_P"])) / (nperm + 1),
    mean_signed_FM_Healthy = chk["mean_signed_H"], mean_signed_FM_Perio = chk["mean_signed_P"],
    p_signed_Healthy_two_sided = (1 + sum(abs(nullH["mean_signed_H", ]) >= abs(chk["mean_signed_H"]))) / (nperm + 1),
    p_signed_Perio_two_sided = (1 + sum(abs(nullH["mean_signed_P", ]) >= abs(chk["mean_signed_P"]))) / (nperm + 1),
    D_signed = chk["D_signed"], p_D_signed_two_sided = (1 + sum(abs(nullC["D_signed", ]) >= abs(chk["D_signed"]))) / (nperm + 1),
    D_other_Hallmark = obs_other, n_perm = nperm,
    n_P05_Sex_in_Healthy = sum(r$contrast == "Sex_in_Healthy" & r$P < 0.05 & set_class[r$set] == "infiammatorio/immunitario"),
    n_P05_Sex_in_Perio = sum(r$contrast == "Sex_in_Periodontitis" & r$P < 0.05 & set_class[r$set] == "infiammatorio/immunitario"),
    n_higher_in_F_Healthy = sum(r$contrast == "Sex_in_Healthy" & r$estimate > 0 & set_class[r$set] == "infiammatorio/immunitario"),
    n_higher_in_F_Perio = sum(r$contrast == "Sex_in_Periodontitis" & r$estimate > 0 & set_class[r$set] == "infiammatorio/immunitario"))
  if (a == "main") { null_main <- nullD; obs_main <- obs }
  message(sprintf("%-13s |F-M| sani %.3f, parod. %.3f, D %.3f p1 %.4f | F-M con segno: sani %+.3f (p %.4f), parod. %+.3f (p %.4f), differenza p %.4f",
                  a, obs["mean_abs_H"], obs["mean_abs_P"], obs["D"], tests[[a]]$p_D_one_sided, chk["mean_signed_H"], tests[[a]]$p_signed_Healthy_two_sided,
                  chk["mean_signed_P"], tests[[a]]$p_signed_Perio_two_sided, tests[[a]]$p_D_signed_two_sided))
}
res <- bind_rows(all_res) |> mutate(set_class = set_class[set]) |> group_by(analysis, contrast, set_class) |> mutate(FDR = p.adjust(P, "BH")) |> ungroup()
tests <- bind_rows(tests)
write.csv(res, file.path(OUT, "INF_contrasts_v8.csv"), row.names = FALSE)
write.csv(tests, file.path(OUT, "INF_flattening_tests_v8.csv"), row.names = FALSE)
sc_long <- bind_rows(lapply(names(scores_main), function(ct) { S <- scores_main[[ct]]; if (is.null(S)) return(NULL)
  data.frame(celltype = ct, set = rep(rownames(S), ncol(S)), SampleID = rep(colnames(S), each = nrow(S)), score = as.vector(S)) })) |>
  left_join(don[, c("SampleID", "Sex", "Condition", "Disease", "Batch", "Age", "grp")], by = "SampleID")
write.csv(sc_long, file.path(OUT, "INF_scores_per_donor_v8.csv"), row.names = FALSE)

# ------------------------------ 4. CHI SI MUOVE --------------------------------
m <- res |> filter(analysis == "main", set_class == "infiammatorio/immunitario") |> select(celltype, set, contrast, estimate, P) |>
  pivot_wider(names_from = contrast, values_from = c(estimate, P))
who <- m |> filter(estimate_Sex_in_Healthy > 0) |>
  summarise(n_scores_higher_in_healthy_F = n(),
            mean_FM_Healthy = mean(estimate_Sex_in_Healthy), mean_FM_Perio = mean(estimate_Sex_in_Periodontitis),
            mean_PvsH_in_F = mean(estimate_Perio_vs_Healthy_in_F), mean_PvsH_in_M = mean(estimate_Perio_vs_Healthy_in_M),
            n_F_down = sum(estimate_Perio_vs_Healthy_in_F < 0), n_M_up = sum(estimate_Perio_vs_Healthy_in_M > 0))
who_by_set <- m |> group_by(set) |> summarise(mean_FM_Healthy = mean(estimate_Sex_in_Healthy), mean_FM_Perio = mean(estimate_Sex_in_Periodontitis),
  mean_PvsH_in_F = mean(estimate_Perio_vs_Healthy_in_F), mean_PvsH_in_M = mean(estimate_Perio_vs_Healthy_in_M),
  n_celltypes_FgtM_Healthy = sum(estimate_Sex_in_Healthy > 0), n_celltypes_FgtM_Perio = sum(estimate_Sex_in_Periodontitis > 0), .groups = "drop") |> arrange(desc(mean_FM_Healthy))
write.csv(bind_rows(cbind(set = "ALL (scores higher in healthy F)", who), who_by_set), file.path(OUT, "INF_who_moves_v8.csv"), row.names = FALSE)
message("\nChi si muove (punteggi piu' alti nelle donne sane):"); print(as.data.frame(who))
print(as.data.frame(who_by_set |> mutate(across(where(is.numeric), ~ round(.x, 3)))), row.names = FALSE)

# ------------------------------ 5. CONFRONTO CON fry (script 07) ---------------
if (file.exists(FRY)) {
  fry <- read.csv(FRY) |> mutate(contrast = recode(contrasto, Sesso_nei_sani_FvsM = "Sex_in_Healthy", Sesso_nella_parodontite_FvsM = "Sex_in_Periodontitis",
                                                   Interazione_sesso_x_condizione = "Interaction"))
  cc <- res |> filter(analysis == "main") |> inner_join(fry |> select(celltype, set, contrast, p_fry = p, dir_fry = direzione), by = c("celltype", "set", "contrast")) |>
    group_by(contrast) |> summarise(n = n(), spearman_logp = cor(-log10(P), -log10(p_fry), method = "spearman"),
                                    same_direction = mean(sign(estimate) == ifelse(dir_fry == "Up", 1, -1)), .groups = "drop")
  write.csv(cc, file.path(OUT, "INF_concordance_with_fry_v8.csv"), row.names = FALSE); message("\nConcordanza con fry:"); print(as.data.frame(cc))
}

# ------------------------------ 6. FIGURE --------------------------------------
lab_set <- function(s) gsub("_", " ", sub("^HALLMARK_", "", s))
hm_d <- res |> filter(analysis == "main", set_class == "infiammatorio/immunitario", contrast %in% c("Sex_in_Healthy", "Sex_in_Periodontitis")) |>
  mutate(contrast = recode(contrast, Sex_in_Healthy = "Healthy: F - M", Sex_in_Periodontitis = "Periodontitis: F - M"),
         star = ifelse(P < 0.01, "**", ifelse(P < 0.05, "*", "")), set = lab_set(set))
lim <- max(abs(hm_d$estimate))
p1 <- ggplot(hm_d, aes(celltype, set, fill = estimate)) + geom_tile(colour = "white") + geom_text(aes(label = star), size = 3.5) + facet_wrap(~ contrast) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", limits = c(-lim, lim), name = "F - M\n(score, SD units)") +
  labs(x = NULL, y = NULL, title = "Sex differences in inflammatory/immune programmes, donor level",
       subtitle = "limma on per-donor gene-set scores, model ~ group + batch + age; * P<0.05, ** P<0.01 (nominal)") +
  theme_bw(base_size = 10) + theme(axis.text.x = element_text(angle = 40, hjust = 1), panel.grid = element_blank())
ggsave(file.path(OUT, "INF_Fig1_heatmap_FM.pdf"), p1, width = 10, height = 5.5)
p2 <- ggplot(data.frame(D = null_main), aes(D)) + geom_histogram(bins = 50, fill = "grey75", colour = "white") +
  geom_vline(xintercept = obs_main["D"], colour = "#B2182B", linewidth = 1) +
  labs(x = "D = mean|F-M| healthy - mean|F-M| periodontitis", y = "Permutations",
       title = "Flattening of inflammatory sex differences: observed vs permutation null",
       subtitle = sprintf("Observed D = %.3f; one-sided P = %.4f (%d permutations of condition within sex)", obs_main["D"], tests$p_D_one_sided[tests$analysis == "main"], N_PERM)) +
  theme_bw(base_size = 10)
ggsave(file.path(OUT, "INF_Fig2_permutation.pdf"), p2, width = 7, height = 4.5)
gm <- sc_long |> filter(set %in% names(sets)[set_class == "infiammatorio/immunitario"]) |> group_by(set, celltype, Sex, Condition) |> summarise(s = mean(score), .groups = "drop") |>
  group_by(set, Sex, Condition) |> summarise(s = mean(s), .groups = "drop") |> mutate(set = lab_set(set))
p3 <- ggplot(gm, aes(Condition, s, colour = Sex, group = Sex)) + geom_line(linewidth = .8) + geom_point(size = 2) + facet_wrap(~ set, nrow = 2) +
  scale_colour_manual(values = c(F = "#E7298A", M = "#1F78B4")) +
  labs(x = NULL, y = "Mean score across cell types (unadjusted, SD units)", title = "Who moves? Group means of inflammatory programmes") +
  theme_bw(base_size = 9) + theme(axis.text.x = element_text(angle = 30, hjust = 1), panel.grid = element_blank())
ggsave(file.path(OUT, "INF_Fig3_who_moves.pdf"), p3, width = 12, height = 5)
top <- res |> filter(analysis == "main", contrast == "Sex_in_Healthy", set_class == "infiammatorio/immunitario") |> arrange(P) |> head(6)
ex <- sc_long |> semi_join(top, by = c("celltype", "set")) |> mutate(panel = paste(celltype, lab_set(set), sep = " - "), g4 = factor(paste(Condition, Sex), c("Healthy F", "Healthy M", "Periodontitis F", "Periodontitis M")))
p4 <- ggplot(ex, aes(g4, score, fill = Sex)) + geom_boxplot(outlier.shape = NA, alpha = .6) + geom_jitter(aes(shape = Disease), width = .15, size = 1.4) +
  facet_wrap(~ panel, scales = "free_y", nrow = 2) + scale_fill_manual(values = c(F = "#E7298A", M = "#1F78B4")) +
  scale_shape_manual(values = c(None = 16, Diabetes = 17), name = NULL) + labs(x = NULL, y = "Gene-set score (one point per donor)") +
  theme_bw(base_size = 9) + theme(axis.text.x = element_text(angle = 30, hjust = 1), panel.grid = element_blank())
ggsave(file.path(OUT, "INF_Fig4_examples.pdf"), p4, width = 11, height = 6)

# ------------------- 7. CellChat: solo le vie infiammatorie (script 12) --------
# Stessa domanda sulla comunicazione cellulare, limitata a citochine, chemochine e mediatori lipidici
# (elenco fissato prima di guardare i risultati di questo blocco). Flusso medio per donatore dello script 12.
CC_FLOW <- file.path(RES, "CellChat_DonorLevel_v8", "CC_pathway_flow_per_donor_v8.csv")
CC_INFL <- c("CCL", "CXCL", "IL1", "IL2", "IL4", "IL6", "IL10", "IL16", "IFN-I", "IFN-II", "TNF", "MIF", "RESISTIN", "TGFb", "VISFATIN",
             "Prostaglandin", "CysLTs", "LT", "ANNEXIN", "GALECTIN", "COMPLEMENT", "OSM", "CSF")
if (file.exists(CC_FLOW)) {
  cf <- read.csv(CC_FLOW) |> filter(analysed, pathway %in% CC_INFL)
  Fm <- cf |> select(pathway, SampleID, flow) |> pivot_wider(names_from = SampleID, values_from = flow, values_fill = 0)
  Fm <- as.matrix(data.frame(Fm[, -1], check.names = FALSE, row.names = Fm$pathway)); Fm <- Fm[, intersect(colnames(Fm), don$SampleID), drop = FALSE]
  Lc <- log2(Fm + apply(Fm, 1, function(v) min(v[v > 0]) / 2))
  message("\nCellChat, vie infiammatorie analizzate (", nrow(Lc), "): ", paste(rownames(Lc), collapse = ", "))
  cc_one <- function(covs, grp) { d <- don[colnames(Lc), ]; d$grp <- grp[colnames(Lc)]
    des <- model.matrix(as.formula(paste("~ 0 + grp", if (length(covs)) paste("+", paste(covs, collapse = " + ")))), d); colnames(des) <- sub("^grp", "", colnames(des))
    B <- t(qr.coef(qr(des), t(Lc))); cbind(H = B[, "H_F"] - B[, "H_M"], P = B[, "P_F"] - B[, "P_M"]) }
  cc_tests <- bind_rows(lapply(list(none = character(0), batch = "Batch", batch_age = c("Batch", "Age")), function(cv) {
    o <- cc_one(cv, setNames(don$grp, don$SampleID)); Dobs <- mean(abs(o[, "H"])) - mean(abs(o[, "P"]))
    nl <- replicate(N_PERM, { g <- setNames(perm_within(don, "Sex", "Condition"), don$SampleID); x <- cc_one(cv, g); mean(abs(x[, "H"])) - mean(abs(x[, "P"])) })
    data.frame(covariates = if (length(cv)) paste(cv, collapse = " + ") else "none", n_pathways = nrow(Lc),
               mean_abs_log2FM_Healthy = mean(abs(o[, "H"])), mean_abs_log2FM_Perio = mean(abs(o[, "P"])), D = Dobs,
               n_pathways_H_gt_P = sum(abs(o[, "H"]) > abs(o[, "P"])), p_one_sided = (1 + sum(nl >= Dobs)) / (N_PERM + 1)) }))
  cc_path <- data.frame(pathway = rownames(Lc), cc_one(c("Batch", "Age"), setNames(don$grp, don$SampleID)), row.names = NULL) |>
    rename(log2FM_Healthy = H, log2FM_Perio = P)
  write.csv(cc_tests, file.path(OUT, "INF_CellChat_inflammatory_pathways_tests_v8.csv"), row.names = FALSE)
  write.csv(cc_path, file.path(OUT, "INF_CellChat_inflammatory_pathways_FM_v8.csv"), row.names = FALSE)
  message("CellChat, vie infiammatorie: |log2 F/M| sani contro parodontite"); print(cc_tests, row.names = FALSE)
  print(cc_path |> mutate(across(where(is.numeric), ~ round(.x, 2))), row.names = FALSE)
} else message("\n(CellChat per donatore non trovato: blocco 7 saltato)")

sink(file.path(OUT, "session_info_Inflammatory_v8.txt")); cat("14 Inflammatory dimorphism v8 -", format(Sys.time()), "\nmsigdbr", as.character(packageVersion("msigdbr")), "\n\n"); print(sessionInfo()); sink()
message("\n14 PROFILO INFIAMMATORIO v8 COMPLETATO -> ", OUT)
