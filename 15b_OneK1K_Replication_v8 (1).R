# ==============================================================================
# 15b — REPLICAZIONE DEL DIMORFISMO DEI SANI IN UN ATLANTE ESTERNO (OneK1K)     v8
# ==============================================================================
# Domanda. Nei nostri sani (4 donne, 7 uomini) i programmi infiammatori/immunitari dei PBMC sono piu' alti
# nelle donne, e nella parodontite questa differenza si riduce (script 14). Con 4 donne la differenza dei sani
# potrebbe essere un caso. Se la stessa differenza c'e' in quasi mille persone sane (OneK1K), il nostro
# risultato si legge come "la parodontite attenua un dimorfismo noto", non come un'osservazione isolata.
#
# Metodo (unita' statistica = donatore; stessi punteggi dello script 14)
#  0. Controllo del sesso dichiarato con XIST e geni del cromosoma Y; i donatori discordanti sono esclusi.
#  1. Per ogni tipo cellulare: pseudobulk dello script 15a, donatori con >= 20 cellule, filterByExpr, TMM,
#     log2-CPM (lo stesso valore di voom E). Punteggio = media degli z-score dei geni del gruppo (>= 5 geni).
#     Gruppi di geni IDENTICI allo script 14 (14 infiammatori/immunitari + 42 altri Hallmark come confronto).
#  2. limma sui punteggi: ~ sesso + eta' + pool di sequenziamento (il "lotto" di OneK1K). Stima = F - M.
#     Sensibilita': senza pool; solo donatori con l'eta' dei nostri sani; solo donatori con l'eta' dei nostri malati.
#  3. Confronto con le nostre stime F - M (INF_contrasts_v8.csv, analisi principale): stesso segno? correlazione?
#     Ci aspettiamo accordo con i nostri SANI e meno accordo con i nostri MALATI.
#  4. Eta' e menopausa. I nostri malati sono piu' anziani dei sani (donne malate 38-73 anni, sane 35-45).
#     Se in OneK1K la differenza F - M si riducesse con l'eta', parte del nostro "appiattimento" potrebbe essere
#     eta', non malattia. Test: interazione sesso x eta' (continua, per decennio) e sesso x (eta' > 50 anni).
#  5. Pseudo-coorti (la calibrazione piu' diretta). Si estraggono da OneK1K, mille volte, 27 persone SANE
#     con lo stesso sesso e la stessa eta' (+/- 3 anni) dei nostri 27 donatori; a 11 si da' l'etichetta
#     "sano" e a 16 l'etichetta "malato", come i nostri. Si rifa' esattamente l'analisi dello script 14
#     (~ 0 + gruppo + eta') e si calcola l'indice di appiattimento D. Siccome in OneK1K nessuno e' malato,
#     queste D mostrano quanto appiattimento producono da soli il caso (pochi donatori) e la differenza di eta'.
#     Se la nostra D (0,193) e' piu' alta di quasi tutte le D delle pseudo-coorti, l'appiattimento non si
#     spiega con eta' e numerosita'.
#
# INPUT  ONEK1K_DIR/pseudobulk_v8/ (script 15a; ONEK1K_DIR predefinita data/OneK1K)
#        04_Results_v8/Inflammatory_Dimorphism_v8/INF_contrasts_v8.csv e INF_flattening_tests_v8.csv (script 14)
#        04_Results_v8/Step9_Pseudobulk_v8/PB_cells_per_donor_celltype.csv (script 05: sesso, condizione dei nostri donatori)
#        01_Metadata/Metadata_campioni_v8.csv (eta'; in mancanza Overview_DonorLevel_v8/A_Donor_table_v8.csv)
# OUTPUT 04_Results_v8/OneK1K_Replication_v8/
#   OK1K_sex_check_v8.csv            sesso dichiarato e sesso dall'espressione, per donatore
#   OK1K_donors_used_v8.csv          numero di donatori per tipo cellulare e analisi
#   OK1K_contrasts_v8.csv            stime F - M (e interazioni con l'eta') per tutti i gruppi, tipi e analisi
#   OK1K_vs_ours_v8.csv              stime affiancate: OneK1K e nostra coorte (sani e malati)
#   OK1K_concordance_v8.csv          accordo di segno e correlazione, per analisi
#   OK1K_key_programmes_v8.csv       MHC-II, interferone, AP-1: tabella per tipo cellulare
#   OK1K_age_interaction_v8.csv      riassunto del punto 4
#   OK1K_pseudocohorts_v8.csv        una riga per pseudo-coorte (D, |F-M| sani e malati, ...)
#   OK1K_pseudocohort_test_v8.csv    confronto della nostra D con la distribuzione delle pseudo-coorti
#   OK1K_SUMMARY_v8.txt              i numeri principali in italiano
#   OK1K_Fig1..Fig4 (pdf)
# USO: Rscript 15b_OneK1K_Replication_v8.R     (dopo 15a)
# Variabili facoltative: PBMC_BASE, ONEK1K_DIR, PBMC_NPSEUDO (pseudo-coorti, predefinito 1000),
#                        PBMC_NBOOT (bootstrap, predefinito 1000), ONEK1K_MIN_CELLS (predefinito 20)
# Tempo: 10-25 minuti. Pacchetti: edgeR, limma, Matrix, dplyr, tidyr, ggplot2, msigdbr.
# ==============================================================================
suppressPackageStartupMessages({ library(edgeR); library(limma); library(Matrix); library(dplyr); library(tidyr); library(ggplot2) })
options(stringsAsFactors = FALSE, dplyr.summarise.inform = FALSE)
set.seed(20261118)

BASE     <- Sys.getenv("PBMC_BASE", ".")
RES      <- path.expand(file.path(BASE, "04_Results_v8"))
PBD      <- path.expand(file.path(Sys.getenv("ONEK1K_DIR", "data/OneK1K"), "pseudobulk_v8"))
OUR_CON  <- file.path(RES, "Inflammatory_Dimorphism_v8", "INF_contrasts_v8.csv")
OUR_TST  <- file.path(RES, "Inflammatory_Dimorphism_v8", "INF_flattening_tests_v8.csv")
OUR_NC   <- file.path(RES, "Step9_Pseudobulk_v8", "PB_cells_per_donor_celltype.csv")
META     <- path.expand(file.path(BASE, "01_Metadata", "Metadata_campioni_v8.csv"))
DONOR_TAB <- file.path(RES, "Overview_DonorLevel_v8", "A_Donor_table_v8.csv")
OUT      <- file.path(RES, "OneK1K_Replication_v8")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
for (f in c(file.path(PBD, "genes.txt"), file.path(PBD, "donors.csv"), OUR_CON, OUR_TST, OUR_NC)) if (!file.exists(f)) stop("File non trovato: ", f)

MIN_CELLS <- as.integer(Sys.getenv("ONEK1K_MIN_CELLS", "20")); MIN_GENES <- 5
N_PSEUDO  <- as.integer(Sys.getenv("PBMC_NPSEUDO", "1000")); N_BOOT <- as.integer(Sys.getenv("PBMC_NBOOT", "1000"))
AGE_TOL   <- c(3, 6, 10)            # tolleranza d'eta' per l'appaiamento, allargata solo se manca un candidato
OUR_TYPES <- c("B cells", "CD4+ T cells", "CD8+ T cells", "Dendritic cells", "Monocytes", "NK cells", "T cells")
KEY       <- c(MHC_class_II = "MHC-II", Interferon = "Interferone", AP1_immediate_early = "AP-1 / risposta precoce")
Y_GENES   <- c("RPS4Y1", "DDX3Y", "UTY", "KDM5D", "EIF1AY", "USP9Y", "ZFY")

# ------------------------------ 1. GRUPPI DI GENI (identici allo script 14) ----
curated <- list(
  NFkB_TNF = c("TNF","IL1B","IL6","CXCL8","CXCL2","CXCL3","CCL3","CCL4","CCL3L1","CCL4L2","NFKBIA","NFKBIZ","TNFAIP3","TNFAIP6","PTGS2","IER3","ICAM1","SOD2","NFKB1","NFKB2","RELB","BIRC3","TRAF1","CCL20","IL1A","IL1RN","NLRP3","PLAUR"),
  Interferon = c("ISG15","IFI6","IFI27","IFI44","IFI44L","IFIT1","IFIT2","IFIT3","IFITM1","IFITM3","MX1","MX2","OAS1","OAS2","OAS3","OASL","RSAD2","STAT1","IRF7","XAF1","EPSTI1","HERC5","LY6E","ISG20","USP18","CMPK2","SIGLEC1","EIF2AK2","SAMD9L","PARP9","IFIH1"),
  Myeloid_alarmins = c("S100A8","S100A9","S100A12","RETN","MNDA","CSF3R","FPR1","VCAN","FCN1","LYZ","CD14","SELL","PADI4","MMP9"),
  AP1_immediate_early = c("FOS","FOSB","JUN","JUNB","JUND","DUSP1","IER2","KLF2","KLF6","ZFP36","NR4A1","NR4A2","EGR1","ATF3","PPP1R15A","CD69"),
  Cytotoxicity = c("GZMB","GZMH","GZMA","GZMK","PRF1","GNLY","NKG7","FGFBP2","CST7","KLRD1","CTSW"),
  MHC_class_II = c("HLA-DRA","HLA-DRB1","HLA-DRB5","HLA-DPA1","HLA-DPB1","HLA-DQA1","HLA-DQB1","HLA-DMA","HLA-DMB","CD74","CIITA"))
if (!requireNamespace("msigdbr", quietly = TRUE)) stop("Installare msigdbr: install.packages('msigdbr')")
hm <- tryCatch(msigdbr::msigdbr(species = "Homo sapiens", collection = "H"), error = function(e) msigdbr::msigdbr(species = "Homo sapiens", category = "H"))
hall <- lapply(split(hm$gene_symbol, hm$gs_name), unique)
INFL_HALL <- paste0("HALLMARK_", c("INFLAMMATORY_RESPONSE", "TNFA_SIGNALING_VIA_NFKB", "IL6_JAK_STAT3_SIGNALING", "INTERFERON_GAMMA_RESPONSE",
                                    "INTERFERON_ALPHA_RESPONSE", "COMPLEMENT", "IL2_STAT5_SIGNALING", "ALLOGRAFT_REJECTION"))
sets <- c(curated, hall)
set_class <- setNames(ifelse(names(sets) %in% c(names(curated), INFL_HALL), "infiammatorio/immunitario", "altro Hallmark"), names(sets))
INF <- names(set_class)[set_class == "infiammatorio/immunitario"]

# ------------------------------ 2. DATI ONEK1K --------------------------------
tag   <- function(ct) gsub("^_|_$", "", gsub("[^A-Za-z0-9]+", "_", ct))
genes <- readLines(file.path(PBD, "genes.txt"))
dn    <- read.csv(file.path(PBD, "donors.csv")); dn$donor_id <- as.character(dn$donor_id); rownames(dn) <- dn$donor_id
cpd   <- read.csv(file.path(PBD, "cells_per_donor_celltype.csv")); cpd$donor_id <- as.character(cpd$donor_id)
pb <- list()
for (ct in OUR_TYPES) { f <- file.path(PBD, paste0("counts_", tag(ct), ".mtx.gz")); if (!file.exists(f)) { message(ct, ": assente in OneK1K"); next }
  m <- as(readMM(f), "CsparseMatrix"); dimnames(m) <- list(genes, readLines(file.path(PBD, paste0("donors_", tag(ct), ".txt")))); pb[[ct]] <- m }
message("OneK1K: ", nrow(dn), " donatori; tipi cellulari: ", paste(names(pb), collapse = ", "))
if (file.exists(file.path(PBD, "run_info.json"))) message(paste(readLines(file.path(PBD, "run_info.json"), warn = FALSE), collapse = "\n"))

# 2a. Controllo del sesso: XIST contro geni Y sul pseudobulk di tutti i tipi cellulari sommati
if (!"XIST" %in% genes) stop("XIST assente dalla lista dei geni: controllo del sesso impossibile")
tot <- Reduce(`+`, lapply(pb, function(m) { z <- Matrix(0, length(genes), nrow(dn), sparse = TRUE, dimnames = list(genes, dn$donor_id)); z[, colnames(m)] <- m; z }))
lib <- colSums(tot); xist <- tot["XIST", ] / lib * 1e6; ycpm <- colSums(tot[intersect(Y_GENES, genes), , drop = FALSE]) / lib * 1e6
sex_expr <- ifelse(log2((xist + 1) / (ycpm + 1)) > 0, "F", "M")
sc <- data.frame(donor_id = dn$donor_id, sex_declared = dn$sex, XIST_cpm = round(xist, 1), Y_cpm = round(ycpm, 1), sex_expression = sex_expr,
                 consistent = dn$sex == sex_expr)
write.csv(sc, file.path(OUT, "OK1K_sex_check_v8.csv"), row.names = FALSE)
message("Controllo del sesso: ", sum(!sc$consistent, na.rm = TRUE), " donatori discordanti (esclusi)")
pool_ok <- "pool" %in% colnames(dn) && length(unique(na.omit(dn$pool))) > 1
dn <- dn[dn$sex %in% c("F", "M") & !is.na(dn$age) & sc$consistent %in% TRUE, ]
dn$Sex <- factor(dn$sex, c("M", "F")); if (pool_ok) dn$Pool <- factor(dn$pool)
message(sprintf("Donatori usati: %d (%d F, %d M), eta' %d-%d (mediana %.0f); pool: %s", nrow(dn), sum(dn$sex == "F"), sum(dn$sex == "M"),
                min(dn$age), max(dn$age), median(dn$age), if (pool_ok) nlevels(dn$Pool) else "non disponibile"))
ids_ct <- function(ct, pool) { ok <- cpd$donor_id[cpd$celltype == ct & cpd$n_cells >= MIN_CELLS]; intersect(intersect(colnames(pb[[ct]]), ok), pool) }

# ------------------------------ 3. NOSTRA COORTE ------------------------------
onc <- read.csv(OUR_NC); od <- unique(onc[, c("SampleID", "Sex", "Condition")])
if (file.exists(META)) { md <- read.csv(META); od$Age <- md$Age[match(od$SampleID, md$Geo_accession)]
} else if (file.exists(DONOR_TAB)) { md <- read.csv(DONOR_TAB); od$Age <- md$Age[match(od$SampleID, md$SampleID)]
} else stop("Mancano le eta' dei nostri donatori (", META, ")")
if (anyNA(od$Age)) stop("Eta' mancante per qualche nostro donatore")
od$grp <- factor(paste(substr(od$Condition, 1, 1), od$Sex, sep = "_"), c("H_M", "H_F", "P_M", "P_F"))
AGE_H <- range(od$Age[od$Condition == "Healthy"]); AGE_P <- range(od$Age[od$Condition == "Periodontitis"])
message(sprintf("Nostra coorte: %d donatori; eta' sani %d-%d, malati %d-%d", nrow(od), AGE_H[1], AGE_H[2], AGE_P[1], AGE_P[2]))
ours <- read.csv(OUR_CON) |> filter(analysis == "main", contrast %in% c("Sex_in_Healthy", "Sex_in_Periodontitis")) |>
  select(celltype, set, contrast, estimate, P) |> pivot_wider(names_from = contrast, values_from = c(estimate, P)) |>
  rename(ours_FM_Healthy = estimate_Sex_in_Healthy, ours_FM_Perio = estimate_Sex_in_Periodontitis, ours_P_Healthy = P_Sex_in_Healthy, ours_P_Perio = P_Sex_in_Periodontitis)
our_tests <- read.csv(OUR_TST)
D_OBS <- our_tests$D_flattening[our_tests$analysis == "main"]; D_OBS_UNADJ <- our_tests$D_flattening[our_tests$analysis == "unadjusted"]

# ------------------------------ 4. PUNTEGGI -----------------------------------
# log2-CPM come voom E: log2((conteggio + 0.5) / (libreria efficace + 1) * 1e6)
logcpm_voom <- function(y) { ls <- y$samples$lib.size * y$samples$norm.factors; t(log2(t(y$counts + 0.5) / (ls + 1) * 1e6)) }
score_sets <- function(counts, group, use_sets = sets) {
  y <- DGEList(counts); y <- y[filterByExpr(y, group = group), , keep.lib.sizes = FALSE]; y <- normLibSizes(y)
  Z <- t(scale(t(logcpm_voom(y)))); Z[!is.finite(Z)] <- 0
  ng <- vapply(use_sets, function(g) length(intersect(g, rownames(Z))), integer(1))
  S <- t(vapply(use_sets, function(g) { g <- intersect(g, rownames(Z)); if (length(g) < MIN_GENES) rep(NA_real_, ncol(Z)) else colMeans(Z[g, , drop = FALSE]) }, numeric(ncol(Z))))
  colnames(S) <- colnames(counts); list(S = S[rowSums(is.na(S)) == 0, , drop = FALSE], n_genes = ng, n_kept = nrow(y))
}
local({ ct <- names(pb)[1]; ids <- head(ids_ct(ct, dn$donor_id), 60); y <- DGEList(pb[[ct]][, ids]); y <- y[filterByExpr(y, group = dn[ids, "Sex"]), , keep.lib.sizes = FALSE]
  y <- normLibSizes(y); if (max(abs(logcpm_voom(y) - voom(y)$E)) > 1e-8) stop("controllo interno fallito: log2-CPM diverso da voom E") })

# Il pool (75 livelli) costa un grado di liberta' per livello. Nei sottogruppi piccoli (es. cellule dendritiche fra i donatori
# di 20-53 anni) lascerebbe troppo pochi gradi di liberta' residui (o nessuno): in quel caso il pool viene tolto dal modello
# e la tabella lo dichiara (colonne model, df_resid).
MIN_DF <- 20
fit_sex <- function(S, d, ftxt, coefs) {
  build <- function(ft) { des <- model.matrix(as.formula(paste("~", ft)), d)
    if (qr(des)$rank < ncol(des)) { keep <- qr(des)$pivot[seq_len(qr(des)$rank)]; des <- des[, keep, drop = FALSE] }
    list(des = des, df = nrow(des) - ncol(des), ft = ft) }
  m <- build(ftxt)
  if (grepl("Pool", ftxt) && (m$df < MIN_DF || nlevels(droplevels(d$Pool)) > nrow(d) / 3)) m <- build(trimws(gsub("\\+ *Pool", "", ftxt)))
  if (m$df < 3) return(NULL)
  f <- tryCatch(eBayes(lmFit(S, m$des)), error = function(e) { message("   modello non stimabile (", conditionMessage(e), "): saltato"); NULL })
  if (is.null(f)) return(NULL)
  bind_rows(lapply(intersect(coefs, colnames(m$des)), function(k) { tt <- topTable(f, coef = k, number = Inf, sort.by = "none", confint = TRUE)
    data.frame(set = rownames(tt), term = k, estimate = tt$logFC, CI_low = tt$CI.L, CI_high = tt$CI.R, t = tt$t, P = tt$P.Value,
               model = m$ft, df_resid = m$df) }))
}
cov_txt <- function(extra = NULL) paste(c("Sex", extra, "Age", if (pool_ok) "Pool"), collapse = " + ")
ANALYSES <- list(
  main        = list(pool = dn$donor_id,                                         f = cov_txt(),                coefs = "SexF",       label = "sesso + eta' + pool (principale)"),
  no_pool     = list(pool = dn$donor_id,                                         f = "Sex + Age",              coefs = "SexF",       label = "sesso + eta'"),
  age_healthy = list(pool = dn$donor_id[dn$age >= AGE_H[1] & dn$age <= AGE_H[2]], f = cov_txt(),                coefs = "SexF",       label = sprintf("eta' dei nostri sani (%d-%d)", AGE_H[1], AGE_H[2])),
  age_perio   = list(pool = dn$donor_id[dn$age >= AGE_P[1] & dn$age <= AGE_P[2]], f = cov_txt(),                coefs = "SexF",       label = sprintf("eta' dei nostri malati (%d-%d)", AGE_P[1], AGE_P[2])),
  int_age10   = list(pool = dn$donor_id,                                         f = paste(c("Sex * Age10", if (pool_ok) "Pool"), collapse = " + "), coefs = c("SexF", "SexF:Age10"), label = "interazione sesso x eta' (per decennio, centrata a 50 anni)"),
  int_over50  = list(pool = dn$donor_id,                                         f = paste(c("Sex * Over50", "Age", if (pool_ok) "Pool"), collapse = " + "), coefs = c("SexF", "SexF:Over50TRUE"), label = "interazione sesso x eta' > 50"))
dn$Age10 <- (dn$age - 50) / 10; dn$Over50 <- dn$age > 50; dn$Age <- dn$age

res <- list(); used <- list(); scores_main <- NULL; ngenes <- list()
for (a in names(ANALYSES)) { A <- ANALYSES[[a]]
  for (ct in names(pb)) { ids <- ids_ct(ct, A$pool); d <- droplevels(dn[ids, ])
    if (length(ids) < 10 || min(table(d$Sex)) < 3) next
    s <- score_sets(pb[[ct]][, ids], d$Sex); if (a == "main") { scores_main[[ct]] <- s$S; ngenes[[ct]] <- data.frame(celltype = ct, set = names(s$n_genes), n_genes_OneK1K = s$n_genes) }
    used[[paste(a, ct)]] <- data.frame(analysis = a, celltype = ct, n_donors = length(ids), n_F = sum(d$Sex == "F"), n_M = sum(d$Sex == "M"),
                                       age_median = median(d$age), n_genes_kept = s$n_kept)
    r <- fit_sex(s$S, d, A$f, A$coefs)
    if (is.null(r) || !nrow(r)) { message(sprintf("   %s / %s: troppo pochi donatori per il modello, saltato", a, ct)); next }
    used[[paste(a, ct)]]$model <- r$model[1]; used[[paste(a, ct)]]$df_resid <- r$df_resid[1]
    res[[paste(a, ct)]] <- cbind(analysis = a, label = A$label, celltype = ct, r) }
  message(sprintf("%-12s fatto", a)) }
res <- bind_rows(res) |> mutate(set_class = set_class[set]) |> group_by(analysis, term, set_class) |> mutate(FDR = p.adjust(P, "BH")) |> ungroup()
write.csv(res, file.path(OUT, "OK1K_contrasts_v8.csv"), row.names = FALSE)
write.csv(bind_rows(used), file.path(OUT, "OK1K_donors_used_v8.csv"), row.names = FALSE)

# ------------------------------ 5. CONFRONTO CON LA NOSTRA COORTE --------------
fm <- res |> filter(term == "SexF") |> select(analysis, celltype, set, set_class, OK_FM = estimate, OK_CI_low = CI_low, OK_CI_high = CI_high, OK_P = P, OK_FDR = FDR)
vs <- fm |> inner_join(ours, by = c("celltype", "set"))
write.csv(vs, file.path(OUT, "OK1K_vs_ours_v8.csv"), row.names = FALSE)
conc_one <- function(x, y) { ok <- is.finite(x) & is.finite(y); x <- x[ok]; y <- y[ok]; same <- sum(sign(x) == sign(y))
  ct <- suppressWarnings(cor.test(x, y, method = "spearman"))
  c(n = length(x), same_sign = same, frac_same_sign = same / length(x), p_binom = binom.test(same, length(x), 0.5)$p.value, rho = unname(ct$estimate), p_rho = ct$p.value) }
conc <- bind_rows(lapply(split(vs, list(vs$analysis, vs$set_class), drop = TRUE), function(v)
  bind_rows(data.frame(analysis = v$analysis[1], set_class = v$set_class[1], ours = "sani (F-M)", t(conc_one(v$ours_FM_Healthy, v$OK_FM))),
            data.frame(analysis = v$analysis[1], set_class = v$set_class[1], ours = "malati (F-M)", t(conc_one(v$ours_FM_Perio, v$OK_FM)))))) |>
  left_join(fm |> group_by(analysis, set_class) |> summarise(OK_n_FgtM = sum(OK_FM > 0), OK_n_FgtM_FDR05 = sum(OK_FM > 0 & OK_FDR < 0.05),
                                                            OK_n_MgtF_FDR05 = sum(OK_FM < 0 & OK_FDR < 0.05), OK_mean_abs_FM = mean(abs(OK_FM)), OK_mean_FM = mean(OK_FM)),
            by = c("analysis", "set_class")) |> arrange(set_class, analysis, ours)
write.csv(conc, file.path(OUT, "OK1K_concordance_v8.csv"), row.names = FALSE)

key <- vs |> filter(set %in% names(KEY), analysis %in% c("main", "age_healthy", "age_perio")) |>
  select(analysis, celltype, set, OK_FM, OK_CI_low, OK_CI_high, OK_FDR, ours_FM_Healthy, ours_P_Healthy, ours_FM_Perio, ours_P_Perio) |>
  pivot_wider(names_from = analysis, values_from = c(OK_FM, OK_CI_low, OK_CI_high, OK_FDR)) |>
  mutate(programme = KEY[set], replicated_F_gt_M = ours_FM_Healthy > 0 & OK_FM_main > 0 & OK_FDR_main < 0.05) |> arrange(set, celltype)
write.csv(key, file.path(OUT, "OK1K_key_programmes_v8.csv"), row.names = FALSE)

# ------------------------------ 6. ETA' E DIMORFISMO --------------------------
# Appiattimento "da eta'" in persone sane: D_eta' = media|F-M| (eta' dei nostri sani) - media|F-M| (eta' dei nostri malati)
D_age_fun <- function(r) { w <- r |> filter(set_class == "infiammatorio/immunitario", term == "SexF", analysis %in% c("age_healthy", "age_perio")) |>
  select(analysis, celltype, set, estimate) |> pivot_wider(names_from = analysis, values_from = estimate) |> filter(is.finite(age_healthy), is.finite(age_perio))
  c(mean_abs_FM_youngmatched = mean(abs(w$age_healthy)), mean_abs_FM_oldmatched = mean(abs(w$age_perio)),
    D_age = mean(abs(w$age_healthy)) - mean(abs(w$age_perio)), mean_FM_youngmatched = mean(w$age_healthy), mean_FM_oldmatched = mean(w$age_perio), n = nrow(w)) }
D_age_obs <- D_age_fun(res)
# Bootstrap dei donatori (punteggi tenuti fissi; solo il modello viene rifatto: veloce)
ols_FM <- function(S, d, form) { des <- model.matrix(form, d); keep <- qr(des)$pivot[seq_len(qr(des)$rank)]; des <- des[, keep, drop = FALSE]
  B <- qr.coef(qr(des), t(S)); B["SexF", ] }
D_fixed <- function(boot) { vh <- vp <- c()
  for (ct in names(scores_main)) { S <- scores_main[[ct]][INF[INF %in% rownames(scores_main[[ct]])], , drop = FALSE]
    for (k in 1:2) { rg <- list(AGE_H, AGE_P)[[k]]; ids <- colnames(S)[dn[colnames(S), "age"] >= rg[1] & dn[colnames(S), "age"] <= rg[2]]
      if (boot) ids <- unlist(lapply(split(ids, dn[ids, "sex"]), function(z) z[sample.int(length(z), length(z), replace = TRUE)]))
      d <- dn[ids, ]; if (min(table(factor(d$sex, c("F", "M")))) < 3) next
      e <- abs(ols_FM(S[, ids, drop = FALSE], d, ~ Sex + Age)); if (k == 1) vh <- c(vh, e) else vp <- c(vp, e) } }
  mean(vh) - mean(vp) }
D_age_fixed <- D_fixed(FALSE)                     # stessa stima del bootstrap senza ricampionare (punteggi di tutti i donatori, senza pool)
boot_D <- replicate(N_BOOT, D_fixed(TRUE))
age_int <- res |> filter(term %in% c("SexF:Age10", "SexF:Over50TRUE"), set_class == "infiammatorio/immunitario") |>
  group_by(term) |> summarise(n = n(), mean_interaction = mean(estimate), n_negative = sum(estimate < 0), n_FDR05 = sum(FDR < 0.05),
                              n_FDR05_negative = sum(FDR < 0.05 & estimate < 0), .groups = "drop") |>
  mutate(meaning = ifelse(term == "SexF:Age10", "variazione di F-M per ogni decennio di eta' (se F > M, negativa = il dimorfismo si riduce con l'eta')",
                          "F-M sopra i 50 anni meno F-M fino a 50 anni (se F > M, negativa = il dimorfismo si riduce dopo i 50)"))
age_sum <- bind_rows(age_int, data.frame(term = "D_age (bootstrap)", n = D_age_obs[["n"]], mean_interaction = D_age_obs[["D_age"]],
  meaning = sprintf("|F-M| eta' sani %.3f - |F-M| eta' malati %.3f; versione a punteggi fissi %.3f, IC95%% bootstrap %.3f / %.3f; nostra D = %.3f",
                    D_age_obs[["mean_abs_FM_youngmatched"]], D_age_obs[["mean_abs_FM_oldmatched"]], D_age_fixed, quantile(boot_D, .025), quantile(boot_D, .975), D_OBS)))
write.csv(age_sum, file.path(OUT, "OK1K_age_interaction_v8.csv"), row.names = FALSE)

# ------------------------------ 7. PSEUDO-COORTI ------------------------------
# 27 sani di OneK1K appaiati per sesso ed eta' ai nostri 27 donatori; analisi identica allo script 14 senza il lotto.
match_draw <- function() { used_ids <- character(0); out <- setNames(character(nrow(od)), od$SampleID)
  for (i in sample(nrow(od))) { for (tol in AGE_TOL) { cand <- dn$donor_id[dn$sex == od$Sex[i] & abs(dn$age - od$Age[i]) <= tol & !dn$donor_id %in% used_ids]
      if (length(cand)) break }
    if (!length(cand)) return(NULL); pick <- cand[sample.int(length(cand), 1)]; used_ids <- c(used_ids, pick); out[od$SampleID[i]] <- pick }
  out }
pseudo_once <- function() { m <- match_draw(); if (is.null(m)) return(NULL)
  pd <- data.frame(id = unname(m), grp = od$grp, Age = dn[unname(m), "age"]); rownames(pd) <- pd$id
  eh <- ep <- c(); key_h <- c()
  for (ct in names(pb)) { ids <- ids_ct(ct, pd$id); d <- pd[ids, ]; if (nlevels(droplevels(d$grp)) < 4 || any(table(d$grp) < 2)) next
    S <- score_sets(pb[[ct]][, ids], d$grp, sets[INF])$S; des <- model.matrix(~ 0 + grp + Age, d); colnames(des) <- sub("^grp", "", colnames(des))
    if (qr(des)$rank < ncol(des)) next
    B <- t(qr.coef(qr(des), t(S))); h <- B[, "H_F"] - B[, "H_M"]; p <- B[, "P_F"] - B[, "P_M"]
    eh <- c(eh, h); ep <- c(ep, p); key_h <- c(key_h, setNames(h[intersect(names(KEY), names(h))], paste(ct, intersect(names(KEY), names(h)), sep = "|"))) }
  list(stats = c(D = mean(abs(eh)) - mean(abs(ep)), mean_abs_H = mean(abs(eh)), mean_abs_P = mean(abs(ep)), mean_signed_H = mean(eh),
                 mean_signed_P = mean(ep), n_FgtM_H = sum(eh > 0), n_FgtM_P = sum(ep > 0), n_scores = length(eh)), key = key_h) }
message("Pseudo-coorti: ", N_PSEUDO, " estrazioni ...")
t0 <- Sys.time(); ps <- vector("list", N_PSEUDO)
for (b in seq_len(N_PSEUDO)) { ps[[b]] <- pseudo_once(); if (b %% 100 == 0) message(sprintf("  %d/%d (%.1f min)", b, N_PSEUDO, as.numeric(difftime(Sys.time(), t0, units = "mins")))) }
ps <- Filter(Negate(is.null), ps)
pst <- as.data.frame(do.call(rbind, lapply(ps, `[[`, "stats"))); pst$draw <- seq_len(nrow(pst))
write.csv(pst, file.path(OUT, "OK1K_pseudocohorts_v8.csv"), row.names = FALSE)
keyd <- bind_rows(lapply(ps, function(x) data.frame(k = names(x$key), FM = unname(x$key)))) |> separate(k, c("celltype", "set"), sep = "\\|") |>
  group_by(celltype, set) |> summarise(frac_draws_FgtM = mean(FM > 0), median_FM = median(FM), .groups = "drop")
obs_main <- our_tests[our_tests$analysis == "main", ]
ptest <- data.frame(
  quantity = c("D (appiattimento)", "D (appiattimento), nostra analisi senza correzione", "|F-M| medio nei 'sani'", "|F-M| medio nei 'malati'", "F-M medio con segno nei 'sani'"),
  ours = c(D_OBS, D_OBS_UNADJ, obs_main$mean_abs_FM_Healthy, obs_main$mean_abs_FM_Perio, obs_main$mean_signed_FM_Healthy),
  pseudo_median = c(median(pst$D), median(pst$D), median(pst$mean_abs_H), median(pst$mean_abs_P), median(pst$mean_signed_H)),
  pseudo_q025 = c(quantile(pst$D, .025), quantile(pst$D, .025), quantile(pst$mean_abs_H, .025), quantile(pst$mean_abs_P, .025), quantile(pst$mean_signed_H, .025)),
  pseudo_q975 = c(quantile(pst$D, .975), quantile(pst$D, .975), quantile(pst$mean_abs_H, .975), quantile(pst$mean_abs_P, .975), quantile(pst$mean_signed_H, .975)),
  p_pseudo_greater = c((1 + sum(pst$D >= D_OBS)) / (nrow(pst) + 1), (1 + sum(pst$D >= D_OBS_UNADJ)) / (nrow(pst) + 1),
                       (1 + sum(pst$mean_abs_H >= obs_main$mean_abs_FM_Healthy)) / (nrow(pst) + 1), (1 + sum(pst$mean_abs_P >= obs_main$mean_abs_FM_Perio)) / (nrow(pst) + 1),
                       (1 + sum(pst$mean_signed_H >= obs_main$mean_signed_FM_Healthy)) / (nrow(pst) + 1)),
  p_pseudo_less = c(NA, NA, NA, (1 + sum(pst$mean_abs_P <= obs_main$mean_abs_FM_Perio)) / (nrow(pst) + 1), NA),
  n_draws = nrow(pst))
write.csv(ptest, file.path(OUT, "OK1K_pseudocohort_test_v8.csv"), row.names = FALSE)
write.csv(keyd, file.path(OUT, "OK1K_pseudocohort_key_programmes_v8.csv"), row.names = FALSE)

# ------------------------------ 8. FIGURE -------------------------------------
lab_set <- function(s) { s <- sub("^HALLMARK_", "H: ", s); gsub("_", " ", s) }
star <- function(q) ifelse(q < 0.001, "***", ifelse(q < 0.01, "**", ifelse(q < 0.05, "*", "")))
h1 <- fm |> filter(analysis %in% c("main", "age_healthy", "age_perio"), set_class == "infiammatorio/immunitario") |>
  mutate(panel = factor(c(main = "Tutti i donatori", age_healthy = "Eta' dei nostri sani", age_perio = "Eta' dei nostri malati")[analysis],
                        c("Tutti i donatori", "Eta' dei nostri sani", "Eta' dei nostri malati")), s = star(OK_FDR))
lim <- max(abs(h1$OK_FM))
p1 <- ggplot(h1, aes(celltype, lab_set(set), fill = OK_FM)) + geom_tile(colour = "white") + geom_text(aes(label = s), size = 3.2) + facet_wrap(~ panel) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", limits = c(-lim, lim), name = "F - M\n(z medio)") +
  labs(x = NULL, y = NULL, title = "OneK1K: differenza donne - uomini nei programmi infiammatori/immunitari",
       subtitle = "Sesso + eta' + pool; asterischi = FDR (* < 0,05, ** < 0,01, *** < 0,001)") +
  theme_minimal(base_size = 10) + theme(axis.text.x = element_text(angle = 40, hjust = 1))
ggsave(file.path(OUT, "OK1K_Fig1_heatmap_FM.pdf"), p1, width = 13, height = 5.5)

sc_d <- vs |> filter(analysis == "main", set_class == "infiammatorio/immunitario") |>
  pivot_longer(c(ours_FM_Healthy, ours_FM_Perio), names_to = "who", values_to = "ours_FM") |>
  mutate(who = factor(ifelse(who == "ours_FM_Healthy", "Nostri sani (4 F, 7 M)", "Nostri malati (5 F, 11 M)"), c("Nostri sani (4 F, 7 M)", "Nostri malati (5 F, 11 M)")),
         key = ifelse(set %in% names(KEY), KEY[set], "altro"))
ann <- conc |> filter(analysis == "main", set_class == "infiammatorio/immunitario") |>
  mutate(who = factor(ifelse(ours == "sani (F-M)", "Nostri sani (4 F, 7 M)", "Nostri malati (5 F, 11 M)"), c("Nostri sani (4 F, 7 M)", "Nostri malati (5 F, 11 M)")),
         txt = sprintf("rho = %.2f (P %s)\nstesso segno %d/%d", rho, ifelse(p_rho < 1e-15, "< 1e-15", paste("=", formatC(p_rho, digits = 2, format = "g"))), same_sign, n))
p2 <- ggplot(sc_d, aes(ours_FM, OK_FM)) + geom_hline(yintercept = 0, colour = "grey60") + geom_vline(xintercept = 0, colour = "grey60") +
  geom_point(aes(colour = key, shape = celltype), size = 2.2, alpha = .85) + geom_smooth(method = "lm", se = FALSE, colour = "black", linewidth = .4, formula = y ~ x) +
  geom_text(data = ann, aes(x = -Inf, y = Inf, label = txt), hjust = -0.05, vjust = 1.2, size = 3.3, inherit.aes = FALSE) + facet_wrap(~ who) +
  scale_colour_manual(values = c("MHC-II" = "#B2182B", "Interferone" = "#E08214", "AP-1 / risposta precoce" = "#542788", altro = "grey55"), name = NULL) +
  scale_shape_manual(values = c(16, 17, 15, 3, 7, 8, 4), name = NULL) +
  labs(x = "F - M nella nostra coorte (z medio)", y = "F - M in OneK1K (z medio)", title = "Le differenze donne-uomini di OneK1K somigliano a quelle dei nostri sani o dei nostri malati?",
       subtitle = "14 programmi infiammatori/immunitari x tipi cellulari") + theme_bw(base_size = 10)
ggsave(file.path(OUT, "OK1K_Fig2_scatter_ours_vs_OneK1K.pdf"), p2, width = 12, height = 5.5)

k3 <- bind_rows(
  fm |> filter(set %in% names(KEY), analysis %in% c("main", "age_healthy", "age_perio")) |>
    transmute(celltype, set, src = c(main = "OneK1K tutti", age_healthy = "OneK1K eta' sani", age_perio = "OneK1K eta' malati")[analysis], est = OK_FM, lo = OK_CI_low, hi = OK_CI_high),
  ours |> filter(set %in% names(KEY)) |> transmute(celltype, set, src = "Nostri sani", est = ours_FM_Healthy, lo = NA, hi = NA),
  ours |> filter(set %in% names(KEY)) |> transmute(celltype, set, src = "Nostri malati", est = ours_FM_Perio, lo = NA, hi = NA)) |>
  mutate(src = factor(src, c("Nostri sani", "Nostri malati", "OneK1K tutti", "OneK1K eta' sani", "OneK1K eta' malati")), programme = KEY[set])
p3 <- ggplot(k3, aes(est, celltype, colour = src)) + geom_vline(xintercept = 0, colour = "grey50") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, orientation = "y", position = position_dodge(width = .7), na.rm = TRUE) +
  geom_point(position = position_dodge(width = .7), size = 2) + facet_wrap(~ programme, nrow = 1) +
  scale_colour_manual(values = c("Nostri sani" = "#1B7837", "Nostri malati" = "#C51B7D", "OneK1K tutti" = "black", "OneK1K eta' sani" = "#4393C3", "OneK1K eta' malati" = "#F4A582"), name = NULL) +
  labs(x = "F - M (z medio; barre = IC 95% per OneK1K)", y = NULL, title = "MHC-II, interferone, AP-1: differenza donne - uomini, tipo cellulare per tipo cellulare") +
  theme_bw(base_size = 10)
ggsave(file.path(OUT, "OK1K_Fig3_key_programmes.pdf"), p3, width = 13, height = 5)

p4 <- ggplot(pst, aes(D)) + geom_histogram(bins = 40, fill = "grey75", colour = "white") +
  geom_vline(xintercept = D_OBS, colour = "#B2182B", linewidth = 1) + geom_vline(xintercept = median(pst$D), colour = "grey30", linetype = 2) +
  annotate("text", x = D_OBS, y = Inf, vjust = 1.5, hjust = -0.05, colour = "#B2182B", size = 3.5,
           label = sprintf("nostra D = %.3f\nP = %.3f", D_OBS, ptest$p_pseudo_greater[1])) +
  labs(x = "D = |F-M| 'sani' - |F-M| 'malati' (pseudo-coorti di soli sani OneK1K)", y = "estrazioni",
       title = "Quanto appiattimento producono da soli il caso e la differenza d'eta'?",
       subtitle = sprintf("%d pseudo-coorti: 27 sani OneK1K con sesso ed eta' (+/- %d anni) dei nostri 27 donatori; modello ~ gruppo + eta'", nrow(pst), AGE_TOL[1])) +
  theme_bw(base_size = 10)
ggsave(file.path(OUT, "OK1K_Fig4_pseudocohorts_D.pdf"), p4, width = 8, height = 4.8)

# ------------------------------ 9. RIASSUNTO ----------------------------------
cm <- conc |> filter(analysis == "main", set_class == "infiammatorio/immunitario")
ca <- conc |> filter(analysis == "age_healthy", set_class == "infiammatorio/immunitario")
fmm <- fm |> filter(analysis == "main", set_class == "infiammatorio/immunitario")
kk <- key |> group_by(programme) |> summarise(n = n(), ours_FgtM = sum(ours_FM_Healthy > 0), OK_FgtM = sum(OK_FM_main > 0),
                                              OK_FgtM_FDR = sum(OK_FM_main > 0 & OK_FDR_main < 0.05), replicated = sum(replicated_F_gt_M), .groups = "drop")
pf <- function(p) ifelse(p < 1e-15, "< 1e-15", formatC(p, digits = 2, format = "g"))
txt <- c(
  "15b REPLICAZIONE ONEK1K - riassunto automatico", format(Sys.time()), "",
  sprintf("OneK1K: %d donatori sani usati (%d F, %d M), eta' %d-%d. Tipi cellulari confrontati: %s.", nrow(dn), sum(dn$sex == "F"), sum(dn$sex == "M"),
          min(dn$age), max(dn$age), paste(names(pb), collapse = ", ")),
  sprintf("Controllo del sesso: %d donatori discordanti esclusi.", sum(!sc$consistent, na.rm = TRUE)), "",
  "1. Il dimorfismo dei sani esiste in OneK1K? (14 programmi infiammatori/immunitari x tipi cellulari; sesso + eta' + pool)",
  sprintf("   Punteggi piu' alti nelle donne: %d/%d (FDR < 0,05: %d piu' alti nelle F, %d piu' alti nei M).",
          sum(fmm$OK_FM > 0), nrow(fmm), sum(fmm$OK_FM > 0 & fmm$OK_FDR < 0.05), sum(fmm$OK_FM < 0 & fmm$OK_FDR < 0.05)),
  sprintf("   Per confronto, nei nostri sani: %d/98 piu' alti nelle donne; nei nostri malati: %d/98.", obs_main$n_higher_in_F_Healthy, obs_main$n_higher_in_F_Perio),
  "", "2. Programmi chiave (quanti tipi cellulari con F > M):",
  sprintf("   %-26s nostri sani %d/%d | OneK1K %d/%d (FDR < 0,05: %d) | replicati (F > M in entrambi, FDR OneK1K < 0,05): %d",
          kk$programme, kk$ours_FgtM, kk$n, kk$OK_FgtM, kk$n, kk$OK_FgtM_FDR, kk$replicated),
  "", "3. Accordo con la nostra coorte (stesso segno di F-M; correlazione di Spearman)",
  sprintf("   OneK1K tutti     vs %-13s stesso segno %d/%d (P binomiale %s), rho %.2f (P %s)", cm$ours, cm$same_sign, cm$n, pf(cm$p_binom), cm$rho, pf(cm$p_rho)),
  sprintf("   OneK1K eta' sani vs %-13s stesso segno %d/%d (P binomiale %s), rho %.2f (P %s)", ca$ours, ca$same_sign, ca$n, pf(ca$p_binom), ca$rho, pf(ca$p_rho)),
  "   Lettura attesa se l'ipotesi regge: accordo alto con i nostri sani, basso con i nostri malati.",
  "", "4. Eta' (in OneK1K il dimorfismo cambia con l'eta'?)",
  sprintf("   %s: media %.3f; negative %s/%d; FDR < 0,05: %s (di cui negative %s)", age_int$term, age_int$mean_interaction, age_int$n_negative, age_int$n,
          age_int$n_FDR05, age_int$n_FDR05_negative),
  sprintf("   D da eta' = |F-M| eta' sani %.3f - |F-M| eta' malati %.3f = %.3f (IC95%% bootstrap %.3f / %.3f). Nostra D = %.3f.",
          D_age_obs[["mean_abs_FM_youngmatched"]], D_age_obs[["mean_abs_FM_oldmatched"]], D_age_obs[["D_age"]], quantile(boot_D, .025), quantile(boot_D, .975), D_OBS),
  sprintf("   (l'intervallo viene dal bootstrap dei donatori a punteggi fissi, la cui stima puntuale e' %.3f)", D_age_fixed),
  "", sprintf("5. Pseudo-coorti di soli sani OneK1K appaiate per sesso ed eta' ai nostri 27 donatori (%d estrazioni)", nrow(pst)),
  sprintf("   %-50s nostra %.3f | pseudo-coorti mediana %.3f (95%%: %.3f / %.3f) | P(pseudo >= nostra) = %.3f",
          ptest$quantity, ptest$ours, ptest$pseudo_median, ptest$pseudo_q025, ptest$pseudo_q975, ptest$p_pseudo_greater),
  "   P piccola per D: l'appiattimento osservato e' piu' grande di quello prodotto da caso + differenza d'eta' in persone sane.",
  "   P grande per D: caso ed eta' bastano a spiegare un appiattimento come il nostro; il risultato va presentato con cautela.",
  "", "Limiti da dichiarare: etichette cellulari diverse (annotazione OneK1K contro SingleR/Monaco nostro); chimica 10x diversa;",
  "OneK1K ha un'unica popolazione (Tasmania, ascendenza nord-europea); i geni di risposta precoce (AP-1) dipendono anche dal",
  "tempo fra prelievo e lavorazione, che in OneK1K e' standardizzato e nella nostra coorte no.")
writeLines(txt, file.path(OUT, "OK1K_SUMMARY_v8.txt")); message(paste(txt, collapse = "\n"))
sink(file.path(OUT, "session_info_OneK1K_v8.txt")); cat("15b OneK1K v8 -", format(Sys.time()), "\nmsigdbr", as.character(packageVersion("msigdbr")), "\n\n"); print(sessionInfo()); sink()
message("\n15b REPLICAZIONE ONEK1K COMPLETATA -> ", OUT)
