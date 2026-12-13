# ==============================================================================
# 16 — CELLCHAT: CIRCLE PLOT DELLE DIFFERENZE DONNE vs UOMINI, NEI SANI E NEI MALATI   v8
# PBMC scRNA-seq: Sexual Dimorphism in Periodontitis
# ==============================================================================
#
# COSA FA (25 nov 2026)
#   Disegna i circle plot di CellChat SOLO per le vie di comunicazione che differiscono in modo
#   significativo fra donne e uomini, separatamente nei sani e nei malati.
#   Il test e' fatto PER DONATORE (il donatore e' l'unita' statistica, come negli script 05, 12 e 14):
#     1. CellChat viene eseguito separatamente per ognuno dei 27 donatori, con gli stessi parametri
#        dello script 12 (banca dati completa, 3 ricampionamenti di max 5000 cellule, media).
#        A differenza dello script 12, per ogni donatore si conserva la matrice mittente -> ricevente
#        di OGNI via (serve per disegnare i cerchi).
#     2. Per ogni via: forza totale della via in ogni donatore (somma su tutte le coppie mittente ->
#        ricevente, come rankNet). limma sul log2: donne vs uomini nei sani, donne vs uomini nei malati
#        (~ 0 + gruppo; versione con il lotto come sensibilita'). FDR di Benjamini-Hochberg sulle vie.
#     3. Per le vie selezionate: test delle singole frecce mittente -> ricevente dentro la via
#        (stesso modello; FDR dentro la via). E' il secondo passo di una procedura a due stadi:
#        prima si chiede SE la via cambia, poi DOVE cambia.
#     4. Stessa cosa per la rete complessiva (tutte le vie insieme).
#
#   SELEZIONE DI COSA DISEGNARE (due cartelle separate):
#     plots_FDR05/          vie con FDR < 0,05 sulla forza totale, OPPURE con almeno una freccia mittente ->
#                           ricevente a FDR < 0,05 calcolato su tutte le frecce di tutte le vie (cambiamento
#                           localizzato a una coppia di cellule, che la forza totale puo' diluire)
#     plots_P05_esplorativo/ vie con P nominale < 0,05 (NON corretto per i test multipli; titolo e
#                            didascalia lo dichiarano). Nello script 12 nessuna via raggiungeva FDR < 0,05:
#                            se resta cosi', la prima cartella sara' vuota e lo script lo dice.
#
#   OGNI FIGURA (una per via e per condizione) ha tre cerchi:
#     Donne (rete media dei donatori)  |  Uomini (rete media)  |  Differenza donne - uomini
#     Nel cerchio della differenza: freccia ROSA = piu' forte nelle donne, AZZURRA = piu' forte negli
#     uomini; spessore = quanto e' grande la differenza; frecce piene con asterisco = differenza
#     significativa (* P < 0,05, ** FDR < 0,05 dentro la via); frecce chiare = non significative.
#     Donne e uomini hanno la stessa scala di spessore, quindi i due cerchi si confrontano a occhio.
#
# INPUT  : 04_Results_v8/PBMC_Annotated_v6.rds (dallo script 04)
# OUTPUT : 04_Results_v8/CellChat_CirclePlots_v8/
#          cache/                          una rete per donatore e ripetizione (riparte da dove era)
#          CCC_pathway_tests_v8.csv        F vs M per via, sani e malati (con e senza lotto)
#          CCC_edges_in_pathway_tests_v8.csv  F vs M per freccia dentro ogni via
#          CCC_global_edge_tests_v8.csv    F vs M per freccia della rete complessiva
#          CCC_selected_for_plots_v8.csv   cosa e' stato disegnato e perche'
#          CCC_SUMMARY_v8.txt              riassunto in italiano
#          plots_FDR05/ e plots_P05_esplorativo/  PDF + TIFF 300 dpi, piu' una tavola riassuntiva
# TEMPO  : parte A (CellChat) circa 35 s per rete: 27 x 3 = 81 reti. Con PBMC_CC_WORKERS=6 (predefinito 4)
#          circa 10-15 minuti; le volte successive solo l'analisi (1-2 minuti).
# Terminale:  Rscript 16_CellChat_CirclePlots_FvsM_v8.R 2>&1 | tee log_16.txt
# ==============================================================================

BASE    <- path.expand(Sys.getenv("PBMC_BASE", "."))
RES     <- file.path(BASE, "04_Results_v8")
OUT_DIR <- file.path(RES, "CellChat_CirclePlots_v8")
CACHE   <- file.path(OUT_DIR, "cache")
IN_RDS  <- c(file.path(RES, "PBMC_Annotated_v6.rds"), file.path(RES, "PBMC_SexDimorphism_Final_v6.rds"))
CC12_FLOW <- file.path(RES, "CellChat_DonorLevel_v8", "CC_pathway_flow_per_donor_v8.csv")   # per il controllo di coerenza

N_SEEDS     <- as.integer(Sys.getenv("PBMC_CC_SEEDS", "3"))      # identico allo script 12
N_WORKERS   <- as.integer(Sys.getenv("PBMC_CC_WORKERS", "4"))
N_MAX_CELLS <- 5000
MIN_CELLS   <- 10
MIN_DONORS  <- 3            # una via (o una freccia) entra nei test se e' presente in almeno 3 donatori
ALPHA       <- 0.05
DM_LABEL    <- "Diabetes"
GLOBAL_SEED <- 2024         # identico allo script 12: stesse cellule ricampionate, stesse reti

dir.create(CACHE, showWarnings = FALSE, recursive = TRUE)
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(limma); library(igraph) })
set.seed(GLOBAL_SEED)

# ==============================================================================
# PARTE A — una rete CellChat per donatore, con le matrici di ogni via
# ==============================================================================
cache_file <- function(d, s) file.path(CACHE, sprintf("%s_s%d.rds", d, s))
donor_file <- file.path(CACHE, "donors.rds")
need_run <- !file.exists(donor_file) || {
  dn <- readRDS(donor_file); !all(file.exists(unlist(lapply(dn$SampleID, function(d) cache_file(d, seq_len(N_SEEDS))))))
}
if (need_run) {
  suppressPackageStartupMessages({ library(Seurat); library(CellChat); library(parallel) })
  in_rds <- IN_RDS[file.exists(IN_RDS)][1]
  if (is.na(in_rds)) stop("Oggetto annotato non trovato in ", RES, " (eseguire prima lo script 04)")
  message("Lettura di ", basename(in_rds), " ...")
  obj <- readRDS(in_rds)
  if (!"celltype" %in% colnames(obj@meta.data)) stop("Colonna celltype assente: l'oggetto non viene dallo script 04")
  obj <- DietSeurat(obj, assays = "RNA", layers = c("counts", "data"), dimreducs = NULL, graphs = NULL)
  md  <- obj@meta.data
  donors <- md |> distinct(SampleID, Sex, Condition, Disease, Batch) |> arrange(Condition, Sex, SampleID)
  if (anyDuplicated(donors$SampleID)) stop("Un donatore ha piu' valori di sesso/condizione/lotto")
  saveRDS(donors, donor_file)
  CellChatDB <- CellChatDB.human

  run_cc <- function(cells, seed) {            # stessi passaggi dello script 12
    set.seed(seed)
    if (length(cells) > N_MAX_CELLS) cells <- sample(cells, N_MAX_CELLS)
    so <- obj[, cells]
    ct <- table(so$celltype); keep_ct <- names(ct)[ct >= MIN_CELLS]
    so <- so[, colnames(so)[so$celltype %in% keep_ct]]
    so$celltype <- droplevels(factor(so$celltype)); Idents(so) <- so$celltype
    cc <- suppressWarnings(createCellChat(object = so, group.by = "celltype"))
    cc@DB <- CellChatDB
    cc <- cc |> subsetData() |> identifyOverExpressedGenes() |> identifyOverExpressedInteractions() |>
      computeCommunProb(seed.use = seed) |> filterCommunication(min.cells = MIN_CELLS) |>
      computeCommunProbPathway() |> aggregateNet()
    P <- cc@netP$prob
    if (length(dim(P)) == 3 && dim(P)[3] > 0) dimnames(P)[[3]] <- cc@netP$pathways
    list(prob = P, weight = cc@net$weight, count = cc@net$count, n_cells = c(table(cc@idents)))
  }
  jobs <- expand.grid(d = donors$SampleID, s = seq_len(N_SEEDS), stringsAsFactors = FALSE)
  jobs <- jobs[!file.exists(cache_file(jobs$d, jobs$s)), ]
  message(sprintf("Reti da calcolare: %d (donatori %d x ripetizioni %d; %d processi in parallelo)",
                  nrow(jobs), nrow(donors), N_SEEDS, N_WORKERS))
  t0 <- Sys.time()
  one_job <- function(i) {
    d <- jobs$d[i]; s <- jobs$s[i]
    res <- tryCatch(run_cc(colnames(obj)[md$SampleID == d], GLOBAL_SEED + s),
                    error = function(e) { message("  ERRORE ", d, " rip. ", s, ": ", conditionMessage(e)); NULL })
    if (!is.null(res)) saveRDS(res, cache_file(d, s))
    message(sprintf("  %s rip.%d  vie: %s  (%.0f min)", d, s, if (is.null(res)) "ERRORE" else dim(res$prob)[3],
                    as.numeric(difftime(Sys.time(), t0, units = "mins"))))
    !is.null(res)
  }
  ok <- if (N_WORKERS > 1 && .Platform$OS.type == "unix") unlist(mclapply(seq_len(nrow(jobs)), one_job, mc.cores = N_WORKERS, mc.preschedule = FALSE))
        else vapply(seq_len(nrow(jobs)), one_job, logical(1))
  if (!all(ok %in% TRUE)) message("ATTENZIONE: ", sum(!(ok %in% TRUE)), " reti non calcolate (rilanciare lo script: riprende da dove era)")
  rm(obj); invisible(gc())
}

# ==============================================================================
# PARTE B — media per donatore, test, selezione
# ==============================================================================
donors <- readRDS(donor_file) |> as.data.frame()
donors$Condition <- factor(donors$Condition, c("Healthy", "Periodontitis"))
donors$Sex   <- factor(donors$Sex, c("F", "M"))
donors$Group <- factor(paste0(substr(donors$Condition, 1, 1), "_", donors$Sex), c("H_F", "H_M", "P_F", "P_M"))
rownames(donors) <- donors$SampleID
runs <- lapply(donors$SampleID, function(d) {
  fs <- cache_file(d, seq_len(N_SEEDS)); fs <- fs[file.exists(fs)]
  if (!length(fs)) stop("Nessuna rete per il donatore ", d, " (rilanciare la parte A)")
  lapply(fs, readRDS) })
names(runs) <- donors$SampleID
if (is.null(runs[[1]][[1]]$prob)) stop("La cache non contiene le matrici per via: e' la cache dello script 12? Usare la cartella ", CACHE)

CT <- sort(unique(unlist(lapply(runs, function(r) unlist(lapply(r, function(x) rownames(x$weight)))))))
PW <- sort(unique(unlist(lapply(runs, function(r) unlist(lapply(r, function(x) dimnames(x$prob)[[3]]))))))
message(sprintf("Tipi cellulari: %s\nVie rilevate in almeno un donatore: %d", paste(CT, collapse = ", "), length(PW)))

# array tipo x tipo x via per donatore, media sulle ripetizioni (via o tipo assente = 0)
A <- lapply(runs, function(r) {
  acc <- array(0, c(length(CT), length(CT), length(PW)), list(CT, CT, PW))
  for (x in r) { P <- x$prob; if (length(dim(P)) == 3 && dim(P)[3] > 0) acc[rownames(P), colnames(P), dimnames(P)[[3]]] <- acc[rownames(P), colnames(P), dimnames(P)[[3]]] + P }
  acc / length(r) })
W <- lapply(runs, function(r) {
  acc <- matrix(0, length(CT), length(CT), dimnames = list(CT, CT))
  for (x in r) acc[rownames(x$weight), colnames(x$weight)] <- acc[rownames(x$weight), colnames(x$weight)] + x$weight
  acc / length(r) })
NC <- sapply(runs, function(r) { v <- setNames(numeric(length(CT)), CT); for (x in r) v[names(x$n_cells)] <- v[names(x$n_cells)] + x$n_cells; v / length(r) })

flow <- sapply(donors$SampleID, function(d) apply(A[[d]], 3, sum)); rownames(flow) <- PW
flow <- flow[, donors$SampleID, drop = FALSE]

# controllo di coerenza con lo script 12 (stessi parametri e semi: le forze delle vie devono coincidere)
coh_txt <- "Script 12 non trovato: controllo di coerenza saltato."
if (file.exists(CC12_FLOW)) {
  f12 <- read.csv(CC12_FLOW); f16 <- as.data.frame(as.table(flow)) |> setNames(c("pathway", "SampleID", "flow16"))
  m <- inner_join(f12, f16, by = c("pathway", "SampleID")) |> filter(flow > 0 | flow16 > 0)
  r <- suppressWarnings(cor(log1p(m$flow * 1e3), log1p(m$flow16 * 1e3)))
  coh_txt <- sprintf("Coerenza con lo script 12: %d valori via x donatore, correlazione %.3f, differenza massima %.2g.",
                     nrow(m), r, max(abs(m$flow - m$flow16)))
}
message(coh_txt)

# ---- test (limma, donatore = unita' statistica) ----
CONTR <- c(Sex_in_Healthy = "H_F - H_M", Sex_in_Periodontitis = "P_F - P_M")
COND_OF <- c(Sex_in_Healthy = "Healthy", Sex_in_Periodontitis = "Periodontitis")
logm <- function(M) { M <- as.matrix(M); log2(M + apply(M, 1, function(v) min(v[v > 0]) / 2)) }
fit_limma <- function(Y, adj_batch) {
  des <- if (adj_batch && length(unique(donors$Batch)) > 1) model.matrix(~ 0 + Group + Batch, donors) else model.matrix(~ 0 + Group, donors)
  colnames(des) <- make.names(sub("^Group", "", colnames(des)))
  cm <- makeContrasts(contrasts = CONTR, levels = des); colnames(cm) <- names(CONTR)
  robust <- nrow(Y) >= 5
  fit <- eBayes(contrasts.fit(lmFit(Y, des), cm), robust = robust)
  bind_rows(lapply(names(CONTR), function(cn) { tt <- topTable(fit, coef = cn, number = Inf, sort.by = "none")
    data.frame(feature = rownames(tt), contrast = cn, batch_adjusted = adj_batch, log2FC_FvsM = tt$logFC, t = tt$t, P = tt$P.Value, FDR = tt$adj.P.Val) }))
}
frac_det <- function(v) sapply(levels(donors$Group), function(g) mean(v[donors$Group == g] > 0))

keep_pw <- rowSums(flow > 0) >= MIN_DONORS
Lpw <- logm(flow[keep_pw, , drop = FALSE])
pw_tests <- bind_rows(fit_limma(Lpw, FALSE), fit_limma(Lpw, TRUE)) |> rename(pathway = feature) |>
  left_join(data.frame(pathway = rownames(flow), n_donors_detected = rowSums(flow > 0), t(apply(flow, 1, frac_det)), check.names = FALSE) |>
              rename_with(~ paste0("frac_detected_", .x), c("H_F", "H_M", "P_F", "P_M")), by = "pathway") |>
  left_join(data.frame(pathway = rownames(flow),
                       mean_flow_H_F = rowMeans(flow[, donors$Group == "H_F", drop = FALSE]), mean_flow_H_M = rowMeans(flow[, donors$Group == "H_M", drop = FALSE]),
                       mean_flow_P_F = rowMeans(flow[, donors$Group == "P_F", drop = FALSE]), mean_flow_P_M = rowMeans(flow[, donors$Group == "P_M", drop = FALSE])), by = "pathway") |>
  arrange(batch_adjusted, contrast, P)
write.csv(pw_tests, file.path(OUT_DIR, "CCC_pathway_tests_v8.csv"), row.names = FALSE)
message(sprintf("Vie testate (presenti in >= %d donatori): %d", MIN_DONORS, sum(keep_pw)))

edge_matrix <- function(get) {   # frecce x donatori
  M <- sapply(donors$SampleID, function(d) as.vector(get(d)))
  rownames(M) <- paste(rep(CT, times = length(CT)), "->", rep(CT, each = length(CT)))   # as.vector va per colonne: riga = mittente
  M }
test_edges <- function(M, label) {
  M <- M[rowSums(M > 0) >= MIN_DONORS, , drop = FALSE]
  if (nrow(M) < 2) return(NULL)
  bind_rows(fit_limma(logm(M), FALSE), fit_limma(logm(M), TRUE)) |> rename(edge = feature) |>
    group_by(contrast, batch_adjusted) |> mutate(FDR_within = p.adjust(P, "BH")) |> ungroup() |> select(-FDR) |>
    mutate(set = label, sender = sub(" -> .*", "", edge), receiver = sub(".* -> ", "", edge))
}
edge_pw <- bind_rows(lapply(rownames(Lpw), function(p) test_edges(edge_matrix(function(d) A[[d]][, , p]), p))) |>
  group_by(contrast, batch_adjusted) |> mutate(FDR_global = p.adjust(P, "BH")) |> ungroup()   # FDR su tutte le frecce di tutte le vie
write.csv(edge_pw, file.path(OUT_DIR, "CCC_edges_in_pathway_tests_v8.csv"), row.names = FALSE)
edge_gl <- test_edges(edge_matrix(function(d) W[[d]]), "RETE COMPLESSIVA")
write.csv(edge_gl, file.path(OUT_DIR, "CCC_global_edge_tests_v8.csv"), row.names = FALSE)

# ==============================================================================
# PARTE C — circle plot
# ==============================================================================
CT_COLS <- setNames(c("#3283FE", "#1C8356", "#16C5A0", "#FEAF16", "#B10DA1", "#F6222E", "#7F6A5A",
                      "#AA0DFE", "#1CBE4F", "#C4451C")[seq_along(CT)], CT)
COL_F <- "#E0435E"; COL_M <- "#2F86D6"           # tonalita' scure dei colori del progetto (F #F88B9D, M #8ECEFD)
short <- function(x) { x <- sub(" cells$", "", x); x <- sub("Dendritic", "DC", x); sub("Monocytes", "Mono", x) }
v_size <- 10 + 18 * sqrt(rowMeans(NC) / max(rowMeans(NC)))
LAY <- layout_in_circle(make_empty_graph(length(CT)))

draw_circle <- function(M, title, emax, col_fun, alpha_fun = function(i) 0.85, lab_fun = function(i) "", sub = NULL) {
  M[!is.finite(M)] <- 0
  idx <- which(abs(M) > 0, arr.ind = TRUE)
  g <- make_empty_graph(length(CT), directed = TRUE)
  par(mar = c(1.5, 0.5, 2.6, 0.5))
  if (nrow(idx)) {
    g <- add_edges(g, as.vector(t(idx[, c("row", "col")])))
    w <- abs(M[idx]); key <- paste(CT[idx[, "row"]], "->", CT[idx[, "col"]])
    cols <- vapply(seq_len(nrow(idx)), function(i) adjustcolor(col_fun(M[idx][i], CT[idx[i, "row"]]), alpha.f = alpha_fun(key[i])), character(1))
    E(g)$width <- 0.4 + 7.5 * w / emax; E(g)$color <- cols; E(g)$label <- vapply(key, lab_fun, character(1))
  }
  plot(g, layout = LAY, vertex.size = v_size, vertex.color = CT_COLS, vertex.frame.color = "grey30",
       vertex.label = short(CT), vertex.label.color = "black", vertex.label.cex = 1.0, vertex.label.dist = 2.6,
       vertex.label.degree = -atan2(LAY[, 2], LAY[, 1]), edge.arrow.size = 0.35, edge.curved = 0.22,
       edge.label.cex = 1.1, edge.label.color = "black", edge.loop.angle = 0, rescale = FALSE, xlim = c(-1.35, 1.35), ylim = c(-1.35, 1.35))
  title(title, cex.main = 1.15, line = 0.8)
  if (!is.null(sub)) mtext(sub, side = 1, line = 0.2, cex = 0.7)
}
grp_mean <- function(get, g) Reduce(`+`, lapply(donors$SampleID[donors$Group == g], get)) / sum(donors$Group == g)
fmt_p <- function(p) ifelse(p < 0.001, formatC(p, format = "e", digits = 1), formatC(p, format = "f", digits = 3))

plot_triplet <- function(get, set_name, contrast, et, stat_line, file_base, exploratory) {
  cond <- COND_OF[[contrast]]; gF <- if (cond == "Healthy") "H_F" else "P_F"; gM <- if (cond == "Healthy") "H_M" else "P_M"
  mF <- grp_mean(get, gF); mM <- grp_mean(get, gM); D <- mF - mM
  et <- et |> filter(contrast == !!contrast, !batch_adjusted)
  sig1 <- et$edge[et$P < ALPHA]; sig2 <- et$edge[et$FDR_within < ALPHA]
  nF <- sum(donors$Group == gF); nM <- sum(donors$Group == gM)
  cond_it <- c(Healthy = "SANI", Periodontitis = "PARODONTITE")[[cond]]
  draw_all <- function() {
    layout(matrix(c(1, 2, 3, 4, 4, 4), 2, byrow = TRUE), heights = c(1, 0.13))
    em <- max(c(mF, mM), na.rm = TRUE); if (em <= 0) em <- 1
    draw_circle(mF, sprintf("Donne (n = %d)", nF), em, function(v, s) CT_COLS[[s]], alpha_fun = function(k) 0.75)
    draw_circle(mM, sprintf("Uomini (n = %d)", nM), em, function(v, s) CT_COLS[[s]], alpha_fun = function(k) 0.75)
    ed <- max(abs(D)); if (ed <= 0) ed <- 1
    draw_circle(D, "Differenza donne - uomini", ed, function(v, s) if (v > 0) COL_F else COL_M,
                alpha_fun = function(k) if (k %in% sig1) 0.95 else 0.18,
                lab_fun = function(k) if (k %in% sig2) "**" else if (k %in% sig1) "*" else "")
    par(mar = c(0, 0, 0, 0)); plot.new()
    text(0.5, 0.78, sprintf("%s - %s%s", set_name, cond_it, if (exploratory) "   [ESPLORATIVO: P nominale, non corretta per test multipli]" else ""), font = 2, cex = 1.05)
    text(0.5, 0.42, stat_line, cex = 0.85)
    text(0.5, 0.12, sprintf("Rosa = piu' forte nelle donne, azzurro = piu' forte negli uomini; * P < 0,05, ** FDR < 0,05 (frecce dentro la rete); frecce chiare = n.s.  Frecce significative: %d (FDR: %d)",
                            length(sig1), length(sig2)), cex = 0.8)
  }
  pdf(paste0(file_base, ".pdf"), width = 15, height = 5.6); draw_all(); dev.off()
  tiff(paste0(file_base, ".tiff"), width = 15, height = 5.6, units = "in", res = 300, compression = "lzw",
       type = if (isTRUE(capabilities("cairo"))) "cairo" else getOption("bitmapType")); draw_all(); dev.off()   # su Mac "quartz" non comprime
  list(D = D, sig1 = sig1, sig2 = sig2, n_sig_edges_P05 = length(sig1), n_sig_edges_FDR05 = length(sig2))
}

MODES <- list(FDR05 = list(dir = "plots_FDR05", col = "FDR", exploratory = FALSE),
              P05_esplorativo = list(dir = "plots_P05_esplorativo", col = "P", exploratory = TRUE))
sel_rows <- list(); overview <- list()
safe <- function(x) gsub("[^A-Za-z0-9]+", "_", x)
for (mode in names(MODES)) { M <- MODES[[mode]]; od <- file.path(OUT_DIR, M$dir)
  unlink(od, recursive = TRUE); dir.create(od, showWarnings = FALSE, recursive = TRUE)
  for (cn in names(CONTR)) {
    by_pw <- pw_tests$pathway[pw_tests$contrast == cn & !pw_tests$batch_adjusted & pw_tests[[M$col]] < ALPHA]
    # cartella FDR: una via entra anche se una sua freccia ha FDR < 0,05 calcolato su TUTTE le frecce di tutte le vie
    # (cambiamento localizzato a una coppia di cellule, che la forza totale della via puo' diluire)
    by_edge <- if (M$col == "FDR") unique(edge_pw$set[edge_pw$contrast == cn & !edge_pw$batch_adjusted & edge_pw$FDR_global < ALPHA]) else character(0)
    pt <- pw_tests |> filter(contrast == cn, !batch_adjusted, pathway %in% union(by_pw, by_edge)) |> arrange(P) |>
      mutate(selected_by = ifelse(pathway %in% by_pw & pathway %in% by_edge, "via + freccia", ifelse(pathway %in% by_pw, "via", "freccia")))
    pt_b <- pw_tests |> filter(contrast == cn, batch_adjusted)
    for (i in seq_len(nrow(pt))) { p <- pt$pathway[i]; pb <- pt_b[pt_b$pathway == p, ]
      ng <- sum(edge_pw$set == p & edge_pw$contrast == cn & !edge_pw$batch_adjusted & edge_pw$FDR_global < ALPHA)
      line <- sprintf("Forza della via, donne vs uomini: log2FC %+.2f, P = %s, FDR = %s (con il lotto: log2FC %+.2f, P = %s). Frecce con FDR globale < 0,05: %d. Via presente in donne %.0f%%, uomini %.0f%% dei donatori.",
                      pt$log2FC_FvsM[i], fmt_p(pt$P[i]), fmt_p(pt$FDR[i]), pb$log2FC_FvsM, fmt_p(pb$P), ng,
                      100 * pt[[if (cn == "Sex_in_Healthy") "frac_detected_H_F" else "frac_detected_P_F"]][i],
                      100 * pt[[if (cn == "Sex_in_Healthy") "frac_detected_H_M" else "frac_detected_P_M"]][i])
      fb <- file.path(od, sprintf("CCC_%s_%s", c(Sex_in_Healthy = "Sani", Sex_in_Periodontitis = "Malati")[[cn]], safe(p)))
      r <- plot_triplet(function(d) A[[d]][, , p], paste("Via", p), cn, edge_pw |> filter(set == p), line, fb, M$exploratory)
      overview[[mode]][[cn]][[p]] <- r
      sel_rows[[length(sel_rows) + 1]] <- data.frame(mode = mode, condition = COND_OF[[cn]], what = p, selected_by = pt$selected_by[i], log2FC_FvsM = pt$log2FC_FvsM[i],
        P = pt$P[i], FDR = pt$FDR[i], log2FC_batch_adj = pb$log2FC_FvsM, P_batch_adj = pb$P,
        n_sig_edges_P05 = r$n_sig_edges_P05, n_sig_edges_FDR05 = r$n_sig_edges_FDR05,
        sig_edges = paste(r$sig1, collapse = "; "), file = basename(fb))
    }
    # rete complessiva: disegnata solo se almeno una freccia e' significativa con la regola di questa cartella
    if (!is.null(edge_gl)) {
      eg <- edge_gl |> filter(contrast == cn, !batch_adjusted)
      stat_col <- if (M$col == "FDR") "FDR_within" else "P"
      if (any(eg[[stat_col]] < ALPHA)) {
        fb <- file.path(od, sprintf("CCC_%s_RETE_COMPLESSIVA", c(Sex_in_Healthy = "Sani", Sex_in_Periodontitis = "Malati")[[cn]]))
        line <- sprintf("Rete complessiva (tutte le vie): %d frecce testate; %d con P < 0,05, %d con FDR < 0,05.", nrow(eg), sum(eg$P < ALPHA), sum(eg$FDR_within < ALPHA))
        r <- plot_triplet(function(d) W[[d]], "Rete complessiva", cn, edge_gl, line, fb, M$exploratory)
        sel_rows[[length(sel_rows) + 1]] <- data.frame(mode = mode, condition = COND_OF[[cn]], what = "RETE COMPLESSIVA", selected_by = "freccia", log2FC_FvsM = NA, P = NA, FDR = NA,
          log2FC_batch_adj = NA, P_batch_adj = NA, n_sig_edges_P05 = r$n_sig_edges_P05, n_sig_edges_FDR05 = r$n_sig_edges_FDR05,
          sig_edges = paste(r$sig1, collapse = "; "), file = basename(fb))
      }
    }
  }
  # tavola riassuntiva: solo i cerchi della differenza, sani a sinistra e malati a destra
  ov <- overview[[mode]]; nH <- length(ov$Sex_in_Healthy); nP <- length(ov$Sex_in_Periodontitis)
  if (nH + nP > 0) {
    nr <- max(nH, nP)
    draw_ov <- function() {
      par(mfrow = c(nr, 2), oma = c(0, 0, 2.5, 0))
      for (k in seq_len(nr)) for (cn in names(CONTR)) { lst <- ov[[cn]]
        if (k <= length(lst)) { r <- lst[[k]]; ed <- max(abs(r$D)); if (ed <= 0) ed <- 1
          draw_circle(r$D, sprintf("%s - %s", names(lst)[k], c(Sex_in_Healthy = "sani", Sex_in_Periodontitis = "malati")[[cn]]), ed,
                      function(v, s) if (v > 0) COL_F else COL_M, alpha_fun = function(e) if (e %in% r$sig1) 0.95 else 0.18,
                      lab_fun = function(e) if (e %in% r$sig2) "**" else if (e %in% r$sig1) "*" else "")
        } else { par(mar = c(0, 0, 0, 0)); plot.new() } }
      mtext(sprintf("Differenze donne - uomini nelle vie con %s < 0,05 (sinistra: sani; destra: malati)%s", M$col,
                    if (M$exploratory) " - ESPLORATIVO" else ""), outer = TRUE, font = 2, line = 0.8)
    }
    pdf(file.path(od, "CCC_TAVOLA_riassuntiva.pdf"), width = 9, height = 4.3 * nr + 0.5); draw_ov(); dev.off()
  } else writeLines(sprintf("Nessuna via con %s < 0,05 fra donne e uomini, ne' nei sani ne' nei malati: nessun cerchio da disegnare.", M$col),
                    file.path(od, "LEGGIMI_nessuna_via_significativa.txt"))
}
sel <- bind_rows(sel_rows)
write.csv(sel, file.path(OUT_DIR, "CCC_selected_for_plots_v8.csv"), row.names = FALSE)

# ---- riassunto ----
cnt <- function(cn, col, adj = FALSE) sum(pw_tests$contrast == cn & pw_tests$batch_adjusted == adj & pw_tests[[col]] < ALPHA)
lst <- function(cn, col) { x <- pw_tests |> filter(contrast == cn, !batch_adjusted, .data[[col]] < ALPHA) |> arrange(P)
  if (!nrow(x)) "nessuna" else paste(sprintf("%s (%s, P %s)", x$pathway, ifelse(x$log2FC_FvsM > 0, "F>M", "M>F"), fmt_p(x$P)), collapse = ", ") }
eg <- function(cn, col) if (is.null(edge_gl)) 0 else sum(edge_gl$contrast == cn & !edge_gl$batch_adjusted & edge_gl[[col]] < ALPHA)
txt <- c("16 CELLCHAT - CIRCLE PLOT DELLE DIFFERENZE DONNE vs UOMINI (per donatore)", format(Sys.time()), "",
  sprintf("Donatori: %d (sani %d F / %d M; malati %d F / %d M). Reti: %d per donatore (media). %s", nrow(donors),
          sum(donors$Group == "H_F"), sum(donors$Group == "H_M"), sum(donors$Group == "P_F"), sum(donors$Group == "P_M"), N_SEEDS, coh_txt),
  sprintf("Vie testate (presenti in >= %d donatori): %d. Modello principale ~ 0 + gruppo (senza lotto), come gli script 08 e 12.", MIN_DONORS, nrow(Lpw)), "",
  "VIE DIVERSE FRA DONNE E UOMINI (forza totale della via)",
  sprintf("  SANI      FDR < 0,05: %d | P < 0,05: %d -> %s", cnt("Sex_in_Healthy", "FDR"), cnt("Sex_in_Healthy", "P"), lst("Sex_in_Healthy", "P")),
  sprintf("  MALATI    FDR < 0,05: %d | P < 0,05: %d -> %s", cnt("Sex_in_Periodontitis", "FDR"), cnt("Sex_in_Periodontitis", "P"), lst("Sex_in_Periodontitis", "P")),
  sprintf("  Vie con almeno una freccia a FDR globale < 0,05 (tutte le frecce di tutte le vie): sani %d, malati %d.",
          length(unique(edge_pw$set[edge_pw$contrast == "Sex_in_Healthy" & !edge_pw$batch_adjusted & edge_pw$FDR_global < ALPHA])),
          length(unique(edge_pw$set[edge_pw$contrast == "Sex_in_Periodontitis" & !edge_pw$batch_adjusted & edge_pw$FDR_global < ALPHA]))),
  sprintf("  Con il lotto nel modello: sani FDR %d / P %d; malati FDR %d / P %d.", cnt("Sex_in_Healthy", "FDR", TRUE), cnt("Sex_in_Healthy", "P", TRUE),
          cnt("Sex_in_Periodontitis", "FDR", TRUE), cnt("Sex_in_Periodontitis", "P", TRUE)), "",
  "RETE COMPLESSIVA (frecce mittente -> ricevente, tutte le vie insieme)",
  sprintf("  SANI   frecce con FDR < 0,05: %d | P < 0,05: %d", eg("Sex_in_Healthy", "FDR_within"), eg("Sex_in_Healthy", "P")),
  sprintf("  MALATI frecce con FDR < 0,05: %d | P < 0,05: %d", eg("Sex_in_Periodontitis", "FDR_within"), eg("Sex_in_Periodontitis", "P")), "",
  sprintf("FIGURE: plots_FDR05/ %d | plots_P05_esplorativo/ %d (dettagli in CCC_selected_for_plots_v8.csv)",
          sum(sel$mode == "FDR05"), sum(sel$mode == "P05_esplorativo")),
  "Le figure della cartella esplorativa NON sono risultati confermati: con decine di vie testate, alcune P < 0,05 sono attese per caso.",
  "Per il manoscritto: figura principale solo da plots_FDR05; quelle esplorative, se usate, in supplementare e dichiarate come tali.")
writeLines(txt, file.path(OUT_DIR, "CCC_SUMMARY_v8.txt")); message(paste(txt, collapse = "\n"))
sink(file.path(OUT_DIR, "session_info_CirclePlots_v8.txt")); print(sessionInfo()); sink()
message("\n16 CIRCLE PLOT COMPLETATO -> ", OUT_DIR)
