# ==============================================================================
# STEP 9 — FIGURA 2: DE A LIVELLO DI DONATORE (PSEUDOBULK) + PANNELLO 2B CORRETTO   v8
# PBMC scRNA-seq: Sexual Dimorphism in Periodontitis | Target: Cell Reports Medicine
# ==============================================================================
#
# PERCHE' ESISTE QUESTO SCRIPT
#   Nel pannello 2B (bubble plot) di Step8 v7 i "top-15" geni erano scelti con
#       arrange(min FDR) |> slice_head(n = 15)
#   ma 135 geni hanno FDR == 0 (underflow dei p-value di MAST con ~330.000 cellule):
#   a parita' di FDR restava l'ordine alfabetico creato da group_by(gene). I 15 geni
#   mostrati (ACSL1 ... CEBPD) erano quindi i primi 15 in ordine alfabetico.
#   Inoltre la selezione era fatta sul confronto Perio-vs-Healthy a sessi riuniti,
#   mentre la legenda dichiara "within-sex".
#
# COSA FA
#   1. Aggrega i conteggi grezzi per DONATORE x TIPO CELLULARE (pseudobulk).
#   2. edgeR quasi-likelihood, con Batch come covariata, per tre famiglie di contrasti:
#        A. WITHIN-SEX  : Periodontitis vs Healthy, separatamente in F e in M   (pannello 2B)
#        B. SEX         : F vs M, separatamente in Healthy e in Periodontitis   (titolo Fig. 2)
#        C. SEX pooled  : F vs M su tutti i donatori (~ Batch + Condition + Sex)
#      ognuna ripetuta su tre insiemi di donatori (analisi di sensibilita'):
#        Full | NoDM (senza diabetici) | SingleBatch (solo il lotto di allineamento con piu'
#        donatori: niente effetto di lotto).
#   3. Verifica a livello di donatore le tre affermazioni del titolo di Fig. 2
#      (autosomici / piu' marcati in salute / comparto linfoide) e confronta con MAST.
#   4. Ridisegna il pannello 2B con una selezione dei geni SENZA PAREGGI e within-sex,
#      il pannello 2A (stesso difetto di selezione) e un bar plot divergente candidato
#      a sostituire il Venn (pannello 2C).
#
# UNITA' STATISTICA: il donatore (n = 25), non la cellula. E' il motivo per cui i numeri
#   di DEG saranno molto piu' bassi di quelli MAST: e' atteso, ed e' il dato difendibile.
#
# INPUT  : 04_Results_v8/PBMC_SexDimorphism_Final_v6.rds  (o PBMC_Annotated_v6.rds)
#          colonne richieste nei metadati: Sex, Condition, Batch, SampleID, celltype
# OUTPUT : 04_Results_v8/Step9_Pseudobulk_v8/   (tabelle CSV, figure PDF+TIFF, session info)
# AGGIORNAMENTO 15 nov 2026 bis: input e output in 04_Results_v8 (oggetto v8, 25 donatori unici di GSE244515);
#   la covariata tecnica e' il lotto di allineamento "Batch" (prima "Cohort").
# AGGIORNAMENTO 15 nov 2026 (lab meeting del 14/10/2026)
#   - palette unica di progetto: F #F88B9D, M #8ECEFD, Healthy #C7E9B4, Periodontitis #8C5383
#   - 2B: asse Y con titolo esplicito (periodontitis vs healthy); colore = direzione rispetto alla malattia
#   - 2A: percentuale di geni autosomici nel sottotitolo; scala z neutra
#   - nuova figura del RISULTATO PRINCIPALE (oggi in tabella): n. di geni che cambiano con la
#     parodontite entro ciascun sesso, per tipo cellulare (SEZ. 7b)
#   - nuovo candidato al posto del Venn: geni di malattia solo-F / solo-M / condivisi (SEZ. 7c)
#   - controllo dei nomi dei geni: ID Ensembl -> simbolo, alias -> simbolo ufficiale (SEZ. 6c)
# TEMPO  : pochi minuti (il passo lento e' solo la lettura dell'RDS).
# ==============================================================================


# ==============================================================================
# SEZ. 0 — CONFIGURAZIONE (le uniche righe da adattare)
# ==============================================================================
BASE    <- Sys.getenv("PBMC_BASE", ".")
RES_DIR <- file.path(BASE, "04_Results_v8")                 # ex "Results"
OUT_DIR <- file.path(RES_DIR, "Step9_Pseudobulk_v8")
RDS_CANDIDATES <- file.path(RES_DIR, c("PBMC_SexDimorphism_Final_v6.rds", "PBMC_Annotated_v6.rds"))

CELLTYPE_COL  <- "celltype"       # tipi principali (come Fig. 2 attuale)
MIN_CELLS_PB  <- 20               # cellule minime per tenere un campione pseudobulk
MIN_DONORS    <- 3                # donatori minimi per gruppo per fare il test
FDR_CUT       <- 0.05
LFC_CUT       <- 0.25             # stessa soglia del manoscritto (|log2FC| > 0.25)
TOP_N         <- 15               # geni nel pannello 2B
SELECT_MODE   <- "balanced"       # "balanced": i top geni sono presi a turno dall'analisi F e dall'analisi M
                                  # "overall" : primi TOP_N per p-value su tutti gli strati (favorisce il sesso
                                  #             con piu' donatori, cioe' i maschi: 8 vs 14 contro 7 vs 6)
REF_COHORT    <- "auto"           # lotto usato per l'analisi SingleBatch: "auto" = il lotto con piu' donatori
DM_LABEL      <- "Diabetes"       # valore della colonna Disease che identifica i diabetici
# Geni esclusi dalla SOLA selezione del pannello 2B (restano in tutte le tabelle):
EXCLUDE_UNANNOTATED <- TRUE       # ENSG... / LOC... senza simbolo ufficiale
EXCLUDE_RIBO_MITO   <- FALSE      # TRUE per togliere RPS/RPL/MT- dal pannello

suppressPackageStartupMessages({
  library(SeuratObject); library(Matrix); library(edgeR)
  library(dplyr); library(tidyr); library(readr); library(ggplot2)
})
select <- dplyr::select; filter <- dplyr::filter; rename <- dplyr::rename
mutate <- dplyr::mutate; count <- dplyr::count; arrange <- dplyr::arrange; slice <- dplyr::slice
set.seed(2024)
dir.create(path.expand(OUT_DIR), showWarnings = FALSE, recursive = TRUE)
OUT_DIR <- path.expand(OUT_DIR)

# palette unica di progetto (color-blind safe)
SexCols  <- c("F" = "#F88B9D", "M" = "#8ECEFD")
CondCols <- c("Healthy" = "#C7E9B4", "Periodontitis" = "#8C5383")
SexColsText <- c("F" = "#C2456A", "M" = "#2F7FBF")   # stesse tinte, piu' scure: solo per il TESTO (i pastello non si leggono)
DIS_LOW <- "#4D9A4A"; DIS_HIGH <- CondCols[["Periodontitis"]]   # gradiente di malattia: verde (piu' alto nei sani) -> prugna
ZLOW <- "#01665E"; ZHIGH <- "#8C510A"                # z-score: scala neutra, diversa da sesso e malattia
MyTheme <- theme(
  panel.background = element_rect(fill = "white", colour = NA),
  panel.border     = element_rect(colour = "black", fill = NA, linewidth = 0.5),
  axis.text = element_text(colour = "black", size = 10),
  axis.title = element_text(colour = "black", face = "bold"),
  panel.grid = element_blank(), legend.key = element_blank(), legend.background = element_blank(),
  strip.background = element_rect(fill = "grey95", colour = "black", linewidth = 0.4),
  strip.text = element_text(face = "bold", size = 11))
save_fig <- function(p, filename, w = 12, h = 8, dpi = 300) {
  ggsave(file.path(OUT_DIR, paste0(filename, ".pdf")), p, width = w, height = h, device = "pdf")
  ggsave(file.path(OUT_DIR, paste0(filename, ".tiff")), p, width = w, height = h, dpi = dpi,
         device = "tiff", compression = "lzw")
  message("  salvata: ", filename)
}


# ==============================================================================
# SEZ. 1 — CARICAMENTO: conteggi grezzi + metadati
# ==============================================================================
if (!exists("PB_INPUT")) {          # PB_INPUT puo' essere pre-caricato (usato nei test)
  RDS_PATH <- RDS_CANDIDATES[file.exists(path.expand(RDS_CANDIDATES))][1]
  if (is.na(RDS_PATH)) stop("Nessun RDS di input trovato in: ", RES_DIR)
  message("Lettura: ", RDS_PATH)
  PB_INPUT <- readRDS(path.expand(RDS_PATH))
}
meta <- PB_INPUT[[]]
need <- c("Sex", "Condition", "Batch", "SampleID", CELLTYPE_COL)
if (!all(need %in% colnames(meta))) stop("Colonne mancanti nei metadati: ",
                                         paste(setdiff(need, colnames(meta)), collapse = ", "))
get_counts <- function(obj) {
  obj <- tryCatch(JoinLayers(obj), error = function(e) obj)
  m <- tryCatch(LayerData(obj, assay = "RNA", layer = "counts"),
                error = function(e) GetAssayData(obj, assay = "RNA", slot = "counts"))
  if (is.null(m) || ncol(m) == 0) stop("Layer 'counts' non trovato nell'assay RNA")
  m
}
counts <- get_counts(PB_INPUT)
stopifnot(identical(colnames(counts), rownames(meta)))
# i conteggi devono essere interi grezzi: se non lo sono, lo script si ferma
chk <- counts@x[seq_len(min(length(counts@x), 2e5))]
if (any(abs(chk - round(chk)) > 1e-6)) stop("Il layer 'counts' non contiene conteggi interi grezzi")
rm(PB_INPUT); invisible(gc())
meta$celltype_pb <- as.character(meta[[CELLTYPE_COL]])
if (!"Disease" %in% colnames(meta)) meta$Disease <- "None"
message("Cellule: ", ncol(counts), " | geni: ", nrow(counts), " | donatori: ", length(unique(meta$SampleID)))

donors <- meta |> distinct(SampleID, Sex, Condition, Batch, Disease) |> as.data.frame()
if (anyDuplicated(donors$SampleID)) stop("Un SampleID ha metadati non univoci (Sex/Condition/Batch/Disease)")
rownames(donors) <- donors$SampleID
print(with(donors, table(Condition, Sex, Batch)))
message("Colonna Disease (i diabetici devono valere \"", DM_LABEL, "\"):"); print(table(donors$Disease, useNA = "ifany"))


# ==============================================================================
# SEZ. 2 — PSEUDOBULK: somma dei conteggi per donatore x tipo cellulare
# ==============================================================================
ct_levels <- sort(unique(meta$celltype_pb[!is.na(meta$celltype_pb)]))
pb <- list(); pb_ncells <- list()
for (ct in ct_levels) {
  idx <- which(meta$celltype_pb == ct)
  smp <- factor(meta$SampleID[idx])
  n_c <- table(smp)
  # fac2sparse: matrice (donatori x cellule) di appartenenza -> somma per donatore
  agg <- as.matrix(counts[, idx, drop = FALSE] %*% Matrix::t(Matrix::fac2sparse(smp)))
  colnames(agg) <- levels(smp)
  keep <- names(n_c)[n_c >= MIN_CELLS_PB]
  pb[[ct]] <- agg[, keep, drop = FALSE]
  pb_ncells[[ct]] <- data.frame(celltype = ct, SampleID = names(n_c), n_cells = as.integer(n_c),
                                kept = names(n_c) %in% keep)
}
pb_ncells <- bind_rows(pb_ncells) |> left_join(donors, by = "SampleID")
write_csv(pb_ncells, file.path(OUT_DIR, "PB_cells_per_donor_celltype.csv"))
saveRDS(list(counts = pb, donors = donors), file.path(OUT_DIR, "Pseudobulk_counts_byCelltype_v8.rds"))
rm(counts); invisible(gc())
message("Pseudobulk creato per: ", paste(ct_levels, collapse = ", "))


# ==============================================================================
# SEZ. 3 — edgeR quasi-likelihood a livello di donatore
# ==============================================================================
# test_var : variabile testata ("Condition" o "Sex"); covars: covariate candidate.
# Una covariata viene tolta (e segnalata) se ha un solo livello o rende il disegno non stimabile.
run_edger <- function(mat, dmeta, test_var, test_levels, covars) {
  dmeta <- dmeta[colnames(mat), , drop = FALSE]
  dmeta[[test_var]] <- factor(dmeta[[test_var]], levels = test_levels)
  n_grp <- table(dmeta[[test_var]])
  if (length(n_grp) < 2 || any(n_grp < MIN_DONORS)) return(NULL)
  used <- character(0)
  for (cv in covars) {
    if (length(unique(dmeta[[cv]])) < 2) next
    f <- as.formula(paste("~", paste(c(used, cv, test_var), collapse = " + ")))
    X <- model.matrix(f, dmeta)
    if (qr(X)$rank == ncol(X) && nrow(X) - ncol(X) >= 2) used <- c(used, cv)
  }
  design <- model.matrix(as.formula(paste("~", paste(c(used, test_var), collapse = " + "))), dmeta)
  y <- DGEList(counts = mat)
  keep <- filterByExpr(y, design = design)
  if (sum(keep) < 50) return(NULL)
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- if (exists("normLibSizes", envir = asNamespace("edgeR"))) edgeR::normLibSizes(y) else calcNormFactors(y)   # TMM
  y <- estimateDisp(y, design, robust = TRUE)
  fit <- glmQLFit(y, design, robust = TRUE)
  res <- glmQLFTest(fit, coef = ncol(design))        # ultimo coefficiente = variabile testata
  tt <- topTags(res, n = Inf, sort.by = "none")$table
  tibble(gene = rownames(tt), log2FC = tt$logFC, logCPM = tt$logCPM, Fstat = tt$F,
         p_val = tt$PValue, FDR = p.adjust(tt$PValue, method = "BH"),
         n_ref = as.integer(n_grp[1]), n_test = as.integer(n_grp[2]),
         batch_adjusted = "Batch" %in% used, covariates = paste(used, collapse = "+"))
}

donor_sets <- list(
  Full         = donors$SampleID,
  NoDM         = donors$SampleID[donors$Disease != DM_LABEL],
  SingleBatch = donors$SampleID[donors$Batch == (if (REF_COHORT == "auto") names(which.max(table(donors$Batch))) else REF_COHORT)])

run_family <- function(test_var, test_levels, strat_var, covars) {
  out <- list()
  for (set_nm in names(donor_sets)) for (ct in names(pb)) {
    strata <- if (is.null(strat_var)) "All" else sort(unique(donors[[strat_var]]))
    for (st in strata) {
      ids <- intersect(colnames(pb[[ct]]), donor_sets[[set_nm]])
      if (!is.null(strat_var)) ids <- ids[donors[ids, strat_var] == st]
      if (length(ids) < 2 * MIN_DONORS) next
      r <- tryCatch(run_edger(pb[[ct]][, ids, drop = FALSE], donors, test_var, test_levels, covars),
                    error = function(e) { message("  [skip] ", set_nm, " | ", ct, " | ", st, ": ", conditionMessage(e)); NULL })
      if (!is.null(r)) out[[paste(set_nm, ct, st)]] <- r |> mutate(donor_set = set_nm, celltype = ct, stratum = st)
    }
  }
  bind_rows(out)
}

message("[A] Within-sex: Periodontitis vs Healthy (log2FC > 0 = piu' alto in Periodontitis)")
de_within <- run_family("Condition", c("Healthy", "Periodontitis"), "Sex", "Batch") |> rename(Sex = stratum)
message("[B] F vs M entro condizione (log2FC > 0 = piu' alto in F)")
de_sex <- run_family("Sex", c("M", "F"), "Condition", "Batch") |> rename(Condition = stratum)
message("[C] F vs M su tutti i donatori, aggiustato per Batch + Condition")
de_sex_pool <- run_family("Sex", c("M", "F"), NULL, c("Batch", "Condition")) |> select(-stratum)
if (nrow(de_within) == 0 || nrow(de_sex) == 0) stop("Nessun contrasto stimabile: controllare metadati e MIN_CELLS_PB")


# ==============================================================================
# SEZ. 3b — Due analisi aggiunte il 15 nov 2026 dopo la prima esecuzione sui dati corretti
#   [D] INTERAZIONE sesso x condizione per tipo cellulare (~ Batch + Sex * Condition): e' il test
#       formale di "la risposta alla parodontite e' diversa nei due sessi". Geni diversi nelle due
#       analisi within-sex NON lo dimostrano, perche' con pochi donatori la mancata sovrapposizione
#       e' attesa anche senza alcuna differenza reale.
#   [E] PARODONTITE SEPARATA DAL DIABETE: tre gruppi (Healthy / PD senza diabete / PD con diabete),
#       entro ciascun sesso, usando tutti i donatori di quel sesso (~ Batch + gruppo). Serve perche'
#       6 dei 14 donatori con parodontite sono diabetici e senza di loro il segnale maschile sparisce.
#       ATTENZIONE: nelle femmine i gruppi PD e PD+diabete hanno 2 donatori ciascuno (colonna n_min).
# ==============================================================================
run_edger_contrasts <- function(mat, dmeta, rhs_terms, tests) {
  dmeta <- dmeta[colnames(mat), , drop = FALSE]
  des <- NULL
  for (use_batch in c(TRUE, FALSE)) {                       # Batch entra se il disegno resta stimabile
    if (use_batch && length(unique(dmeta$Batch)) < 2) next
    f <- as.formula(paste("~", paste(c(if (use_batch) "Batch", rhs_terms), collapse = " + ")))
    X <- model.matrix(f, dmeta)
    if (qr(X)$rank == ncol(X) && nrow(X) - ncol(X) >= 2) { des <- X; batch_used <- use_batch; break }
  }
  if (is.null(des)) return(NULL)
  y <- DGEList(counts = mat); keep <- filterByExpr(y, design = des)
  if (sum(keep) < 50) return(NULL)
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- if (exists("normLibSizes", envir = asNamespace("edgeR"))) edgeR::normLibSizes(y) else calcNormFactors(y)
  y <- estimateDisp(y, des, robust = TRUE); fit <- glmQLFit(y, des, robust = TRUE)
  bind_rows(lapply(names(tests), function(nm) {
    cv <- tests[[nm]](colnames(des)); if (is.null(cv)) return(NULL)
    tt <- topTags(glmQLFTest(fit, contrast = cv), n = Inf, sort.by = "none")$table
    tibble(contrast = nm, gene = rownames(tt), log2FC = tt$logFC, logCPM = tt$logCPM, p_val = tt$PValue,
           FDR = p.adjust(tt$PValue, method = "BH"), batch_adjusted = batch_used)
  }))
}
unit_vec <- function(cn, plus, minus = NULL) {
  if (!all(c(plus, minus) %in% cn)) return(NULL)
  v <- setNames(numeric(length(cn)), cn); v[plus] <- 1; if (!is.null(minus)) v[minus] <- -1; unname(v)
}

message("[D] Interazione sesso x condizione per tipo cellulare (log2FC > 0 = effetto della parodontite piu' positivo nelle F)")
donors$SexF  <- factor(donors$Sex, levels = c("M", "F"))
donors$CondF <- factor(donors$Condition, levels = c("Healthy", "Periodontitis"))
de_inter <- bind_rows(lapply(names(pb), function(ct) {
  ids <- colnames(pb[[ct]]); tab <- table(donors[ids, "SexF"], donors[ids, "CondF"])
  if (any(tab < 2)) return(NULL)
  r <- tryCatch(run_edger_contrasts(pb[[ct]], donors, "SexF * CondF",
                                    list(Interaction = function(cn) unit_vec(cn, "SexFF:CondFPeriodontitis"))),
                error = function(e) { message("  [skip] interazione | ", ct, ": ", conditionMessage(e)); NULL })
  if (is.null(r)) return(NULL)
  r |> mutate(celltype = ct, n_F_Healthy = tab["F", "Healthy"], n_F_Perio = tab["F", "Periodontitis"],
              n_M_Healthy = tab["M", "Healthy"], n_M_Perio = tab["M", "Periodontitis"])
}))

message("[E] Parodontite separata dal diabete, entro ciascun sesso")
donors$Grp3 <- factor(ifelse(donors$Condition == "Healthy", "Healthy", ifelse(donors$Disease == DM_LABEL, "PDDM", "PD")),
                      levels = c("Healthy", "PD", "PDDM"))
de_dm <- bind_rows(lapply(c("F", "M"), function(sx) bind_rows(lapply(names(pb), function(ct) {
  ids <- colnames(pb[[ct]]); ids <- ids[donors[ids, "Sex"] == sx]
  tab <- table(droplevels(donors[ids, "Grp3"]))
  if (length(tab) < 2 || !"Healthy" %in% names(tab) || any(tab < 2)) return(NULL)
  dm <- donors; dm$Grp3 <- factor(as.character(dm$Grp3), levels = names(tab))
  r <- tryCatch(run_edger_contrasts(pb[[ct]][, ids, drop = FALSE], dm, "Grp3",
                  list(PD_vs_Healthy   = function(cn) unit_vec(cn, "Grp3PD"),
                       PDDM_vs_Healthy = function(cn) unit_vec(cn, "Grp3PDDM"),
                       PDDM_vs_PD      = function(cn) unit_vec(cn, "Grp3PDDM", "Grp3PD"))),
                error = function(e) { message("  [skip] diabete | ", sx, " | ", ct, ": ", conditionMessage(e)); NULL })
  if (is.null(r)) return(NULL)
  r |> mutate(Sex = sx, celltype = ct, n_Healthy = unname(tab["Healthy"]),
              n_PD = if ("PD" %in% names(tab)) unname(tab["PD"]) else 0L,
              n_PDDM = if ("PDDM" %in% names(tab)) unname(tab["PDDM"]) else 0L)
}))))


# ==============================================================================
# SEZ. 4 — Annotazione cromosomica (genome-wide, come in v7)
# ==============================================================================
annotate_chr <- function(symbols) {
  u <- unique(symbols)
  if (!requireNamespace("org.Hs.eg.db", quietly = TRUE) || !requireNamespace("AnnotationDbi", quietly = TRUE)) {
    message("  NB: org.Hs.eg.db non installato -> cromosoma non annotato")
    return(setNames(rep(NA_character_, length(u)), u))
  }
  tryCatch(suppressMessages(AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db, keys = u, keytype = "SYMBOL",
                                                  column = "CHR", multiVals = "first")),
           error = function(e) setNames(rep(NA_character_, length(u)), u))
}
chr_map <- if (exists("CHR_MAP_TEST")) CHR_MAP_TEST else      # CHR_MAP_TEST: usato solo nei test automatici
  annotate_chr(c(de_within$gene, de_sex$gene, de_sex_pool$gene))
add_chr <- function(df) df |>
  mutate(chromosome = unname(chr_map[gene]),
         gonosome = case_when(is.na(chromosome) ~ "unannotated", chromosome == "X" ~ "chrX",
                              chromosome == "Y" ~ "chrY", TRUE ~ "autosomal"),
         sig = FDR < FDR_CUT & abs(log2FC) > LFC_CUT)
de_within <- add_chr(de_within); de_sex <- add_chr(de_sex); de_sex_pool <- add_chr(de_sex_pool)
write_csv(de_within,   file.path(OUT_DIR, "PB_DE_WithinSex_PerioVsHealthy_v8.csv"))
write_csv(de_sex,      file.path(OUT_DIR, "PB_DE_FvsM_byCondition_v8.csv"))
write_csv(de_sex_pool, file.path(OUT_DIR, "PB_DE_FvsM_pooled_v8.csv"))
sigf <- function(d) d |> mutate(sig = FDR < FDR_CUT & abs(log2FC) > LFC_CUT)
if (nrow(de_inter) > 0) {
  de_inter <- sigf(de_inter)
  write_csv(de_inter, file.path(OUT_DIR, "PB_DE_Interaction_SexByCondition_v8.csv"))
  inter_counts <- de_inter |> group_by(celltype, n_F_Healthy, n_F_Perio, n_M_Healthy, n_M_Perio) |>
    summarise(n_tested = n(), n_FDR05 = sum(FDR < FDR_CUT), n_sig = sum(sig), min_FDR = min(FDR), .groups = "drop")
  write_csv(inter_counts, file.path(OUT_DIR, "Check_Interaction_SexByCondition_counts_PB_v8.csv"))
  message("\n===== [D] INTERAZIONE sesso x condizione, per tipo cellulare ====="); print(as.data.frame(inter_counts))
} else message("  [D] interazione: nessun tipo cellulare stimabile")
if (nrow(de_dm) > 0) {
  de_dm <- sigf(de_dm)
  write_csv(de_dm, file.path(OUT_DIR, "PB_DE_WithinSex_DiabetesSeparated_v8.csv"))
  dm_counts <- de_dm |> group_by(Sex, celltype, contrast, n_Healthy, n_PD, n_PDDM) |>
    summarise(n_tested = n(), up = sum(sig & log2FC > 0), down = sum(sig & log2FC < 0), .groups = "drop") |>
    mutate(n_min = pmin(n_Healthy, ifelse(contrast == "PDDM_vs_Healthy", n_PDDM, n_PD), ifelse(contrast == "PD_vs_Healthy", n_PD, n_PDDM)))
  write_csv(dm_counts, file.path(OUT_DIR, "Check_WithinSex_DiabetesSeparated_counts_PB_v8.csv"))
  message("\n===== [E] PARODONTITE SEPARATA DAL DIABETE (geni con FDR < ", FDR_CUT, " e |log2FC| > ", LFC_CUT, ") =====")
  print(as.data.frame(dm_counts |> mutate(n_sig = up + down) |> select(Sex, celltype, contrast, n_Healthy, n_PD, n_PDDM, n_sig) |>
                        tidyr::pivot_wider(names_from = contrast, values_from = n_sig)))
} else message("  [E] diabete: nessun contrasto stimabile")


# ==============================================================================
# SEZ. 5 — VERIFICA DEL TITOLO DI FIG. 2 a livello di donatore
#   "Sex-biased transcriptional programs are autosomal, are more pronounced in health
#    than in periodontitis in the lymphoid compartments, ..."
# ==============================================================================
# 5a. Numero di geni sex-biased per tipo cellulare x condizione x insieme di donatori
sex_counts <- de_sex |>
  group_by(donor_set, celltype, Condition) |>
  summarise(n_F = first(n_test), n_M = first(n_ref), batch_adjusted = first(batch_adjusted),
            n_tested = n(), n_FDR = sum(FDR < FDR_CUT), n_sig = sum(sig),
            up_in_F = sum(sig & log2FC > 0), up_in_M = sum(sig & log2FC < 0),
            n_sig_autosomal = sum(sig & gonosome == "autosomal"), .groups = "drop")
write_csv(sex_counts, file.path(OUT_DIR, "Check_SexDEG_counts_PB_v8.csv"))

# 5b. I geni sex-biased sono "autosomici" piu' di quanto atteso per caso?
#     (~95% dei geni testati e' comunque autosomico: la frazione grezza non dice nulla,
#      serve il confronto con il background dei geni testati)
chr_in <- de_sex |> filter(gonosome != "unannotated")
if (nrow(chr_in) == 0) message("  NB: nessun gene annotato per cromosoma -> tabella di arricchimento vuota")
chr_enrich <- chr_in |>
  group_by(donor_set, Condition) |>
  group_modify(function(d, k) {
    tab <- table(factor(d$sig, c(FALSE, TRUE)), factor(d$gonosome != "autosomal", c(FALSE, TRUE)))
    ft <- if (all(dim(tab) == 2) && sum(tab[2, ]) > 0) fisher.test(tab) else list(estimate = NA, p.value = NA)
    tibble(n_sig = sum(d$sig), n_sig_chrX = sum(d$sig & d$gonosome == "chrX"), n_sig_chrY = sum(d$sig & d$gonosome == "chrY"),
           pct_autosomal_sig = if (sum(d$sig) > 0) 100 * mean(d$gonosome[d$sig] == "autosomal") else NA_real_,
           pct_autosomal_background = 100 * mean(d$gonosome == "autosomal"),
           OR_sexchr_enrichment = unname(ft$estimate), p_fisher = ft$p.value)
  }) |> ungroup()
write_csv(chr_enrich, file.path(OUT_DIR, "Check_Autosomal_vs_background_PB_v8.csv"))

# 5c. Piu' marcati in salute che in parodontite? Oltre al conteggio (che dipende dalla potenza:
#     7F/8M in salute contro 6F/14M in parodontite) si confronta l'ENTITA' dell'effetto sugli stessi geni.
effect_cmp <- de_sex |>
  select(donor_set, celltype, Condition, gene, log2FC, FDR) |>
  pivot_wider(names_from = Condition, values_from = c(log2FC, FDR)) |>
  filter(!is.na(log2FC_Healthy), !is.na(log2FC_Periodontitis)) |>
  filter(pmin(FDR_Healthy, FDR_Periodontitis) < FDR_CUT) |>
  group_by(donor_set, celltype) |>
  summarise(n_genes = n(),
            median_absLFC_Healthy = median(abs(log2FC_Healthy)),
            median_absLFC_Perio   = median(abs(log2FC_Periodontitis)),
            p_wilcoxon_paired = if (n() >= 6) suppressWarnings(wilcox.test(abs(log2FC_Healthy), abs(log2FC_Periodontitis),
                                                                            paired = TRUE)$p.value) else NA_real_,
            same_direction_pct = 100 * mean(sign(log2FC_Healthy) == sign(log2FC_Periodontitis)),
            .groups = "drop")
write_csv(effect_cmp, file.path(OUT_DIR, "Check_SexEffect_Healthy_vs_Perio_PB_v8.csv"))

# 5d. Concordanza con MAST (quanta parte dei DEG a singola cellula regge a livello di donatore)
concord <- function(mast_file, pb_df, by_cols, lfc_sign = 1) {
  f <- file.path(path.expand(RES_DIR), mast_file)
  if (!file.exists(f)) { message("  (", mast_file, " non trovato: concordanza saltata)"); return(NULL) }
  m <- suppressMessages(read_csv(f, show_col_types = FALSE))
  if (!"FDR" %in% colnames(m)) m <- m |> group_by(across(all_of(by_cols))) |> mutate(FDR = p.adjust(p_val, "BH")) |> ungroup()
  m |> filter(FDR < FDR_CUT, abs(avg_log2FC) > LFC_CUT) |>
    select(all_of(by_cols), gene, mast_lfc = avg_log2FC) |>
    left_join(pb_df |> filter(donor_set == "Full") |> select(all_of(by_cols), gene, log2FC, p_val, FDR),
              by = c(by_cols, "gene")) |>
    group_by(across(all_of(by_cols))) |>
    summarise(n_MAST_sig = n(), n_tested_in_PB = sum(!is.na(log2FC)),
              pct_same_direction = 100 * mean(sign(mast_lfc) == sign(lfc_sign * log2FC), na.rm = TRUE),
              n_PB_nominal_p05 = sum(p_val < 0.05 & sign(mast_lfc) == sign(lfc_sign * log2FC), na.rm = TRUE),
              n_PB_FDR05 = sum(FDR < FDR_CUT & sign(mast_lfc) == sign(lfc_sign * log2FC), na.rm = TRUE),
              .groups = "drop")
}
cc1 <- concord("DE_WithinSex_PeriodontitisVsHealthy_v6.csv", de_within, c("Sex", "celltype"))
cc2 <- concord("DE_CellType_Specific_SexEffect_v6.csv", de_sex, c("Condition", "celltype"))   # MAST F vs M dello script 04
if (!is.null(cc1)) write_csv(cc1, file.path(OUT_DIR, "Check_Concordance_MAST_vs_PB_WithinSex_v8.csv"))
if (!is.null(cc2)) write_csv(cc2, file.path(OUT_DIR, "Check_Concordance_MAST_vs_PB_FvsM_v8.csv"))

message("\n===== VERIFICA TITOLO FIG. 2 (pseudobulk, insieme Full) =====")
print(as.data.frame(sex_counts |> filter(donor_set == "Full") |>
                      select(celltype, Condition, n_F, n_M, n_tested, n_sig, up_in_F, up_in_M)))
print(as.data.frame(chr_enrich)); print(as.data.frame(effect_cmp |> filter(donor_set == "Full")))


# ==============================================================================
# SEZ. 6 — PANNELLO 2B CORRETTO (within-sex, selezione senza pareggi)
# ==============================================================================
# Regola di selezione (da riportare in legenda):
#   entro ciascun sesso, ogni gene e' rappresentato dal suo p-value pseudobulk piu' piccolo fra i
#   tipi cellulari (insieme Full); i geni sono ordinati per p-value crescente e, a parita', per
#   |log2FC| decrescente e poi per nome. Con SELECT_MODE = "balanced" i TOP_N geni sono presi a
#   turno dalle due graduatorie (F, M, F, M, ...), cosi' il sesso con piu' donatori non domina.
# ID Ensembl rimasti come nome del gene: si cerca il simbolo ufficiale. Se esiste, il gene resta
# candidato e in figura compare con il simbolo; se non esiste, resta escluso (EXCLUDE_UNANNOTATED).
all_genes <- unique(c(de_within$gene, de_sex$gene, de_sex_pool$gene))
ens_ids   <- grep("^ENSG[0-9]", all_genes, value = TRUE)
ens_map <- if (exists("ENS_MAP_TEST")) ENS_MAP_TEST else if (length(ens_ids) &&
    requireNamespace("org.Hs.eg.db", quietly = TRUE) && requireNamespace("AnnotationDbi", quietly = TRUE)) {
  k <- sub("\\..*$", "", ens_ids)
  m <- tryCatch(suppressMessages(AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db, keys = unique(k), keytype = "ENSEMBL",
                                                       column = "SYMBOL", multiVals = "first")), error = function(e) NULL)
  if (is.null(m)) setNames(rep(NA_character_, length(ens_ids)), ens_ids) else setNames(unname(m[k]), ens_ids)
} else setNames(rep(NA_character_, length(ens_ids)), ens_ids)
ens_map <- ens_map[!is.na(ens_map) & !(ens_map %in% all_genes)]          # no doppioni con simboli gia' presenti
disp <- function(g) { g <- as.character(g); i <- g %in% names(ens_map); g[i] <- unname(ens_map[g[i]]); g }
write_csv(tibble::tibble(ensembl_id = ens_ids, symbol = unname(ens_map[ens_ids])),
          file.path(OUT_DIR, "Check_EnsemblIDs_to_Symbol_v8.csv"))
message("ID Ensembl usati come nome del gene: ", length(ens_ids), " | con simbolo ufficiale: ", length(ens_map))

excl <- character(0)
if (EXCLUDE_UNANNOTATED) excl <- c(excl, "^ENSG[0-9]", "^LOC[0-9]")
if (EXCLUDE_RIBO_MITO)   excl <- c(excl, "^RP[SL][0-9]", "^MT-", "^MRP[SL]")
is_excl <- function(g) {
  g2 <- disp(g)                                                            # dopo la traduzione Ensembl -> simbolo
  if (length(excl)) grepl(paste(excl, collapse = "|"), g2) else rep(FALSE, length(g))
}

w_full <- de_within |> filter(donor_set == "Full")
# graduatoria per sesso: miglior p-value del gene fra i tipi cellulari di quel sesso
rank_by_sex <- w_full |> filter(!is_excl(gene)) |>
  group_by(Sex, gene) |>
  arrange(p_val, desc(abs(log2FC)), .by_group = TRUE) |> slice(1) |>
  group_by(Sex) |>
  arrange(p_val, desc(abs(log2FC)), gene, .by_group = TRUE) |>
  mutate(rank_in_sex = row_number()) |> ungroup() |>
  select(Sex, rank_in_sex, gene, best_celltype = celltype, log2FC, p_val, FDR, chromosome, gonosome)
if (SELECT_MODE == "balanced") {
  # a turno: 1o di F, 1o di M, 2o di F, 2o di M, ... saltando i geni gia' presi
  ord <- rank_by_sex |> arrange(rank_in_sex, Sex)
  sel <- ord[!duplicated(ord$gene), ] |> head(TOP_N)
  sel <- sel |> arrange(Sex, rank_in_sex)                      # in figura: prima i geni scelti da F, poi da M
} else {
  sel <- rank_by_sex |> arrange(p_val, desc(abs(log2FC)), gene)
  sel <- sel[!duplicated(sel$gene), ] |> head(TOP_N)
}
sel <- sel |> rename(selected_from_sex = Sex)
top_2b <- sel$gene
stopifnot(!anyDuplicated(top_2b))
write_csv(sel, file.path(OUT_DIR, "Fig2B_selected_genes_v8.csv"))
write_csv(rank_by_sex |> filter(rank_in_sex <= 200), file.path(OUT_DIR, "Fig2B_gene_ranking_top200_bySex_v8.csv"))
n_sig_top <- sum(sel$FDR < FDR_CUT)
message("\nPannello 2B (", SELECT_MODE, "): ", paste0(sel$gene, "[", sel$selected_from_sex, "]", collapse = ", "))
message("  di cui con FDR < ", FDR_CUT, " a livello di donatore: ", n_sig_top, " / ", length(top_2b))
if (n_sig_top == 0) message("  ATTENZIONE: nessun gene supera FDR<0.05 nel pseudobulk. Il pannello mostra i geni\n",
                            "  con evidenza nominale piu' forte; va dichiarato in legenda e nel testo.")

# Tabella supplementare: top 15 per sesso x tipo cellulare (lettura "per cell type" della legenda)
top_per_stratum <- w_full |> filter(!is_excl(gene)) |> group_by(Sex, celltype) |>
  arrange(p_val, desc(abs(log2FC)), gene, .by_group = TRUE) |> slice_head(n = TOP_N) |>
  mutate(rank = row_number()) |> ungroup()
write_csv(top_per_stratum, file.path(OUT_DIR, "Fig2B_top15_per_Sex_Celltype_v8.csv"))

bub <- w_full |> filter(gene %in% top_2b) |>
  left_join(de_sex_pool |> filter(donor_set == "Full") |> select(gene, celltype, lfc_FM = log2FC),
            by = c("gene", "celltype")) |>
  mutate(gene = factor(gene, levels = rev(top_2b)),
         Sex = factor(Sex, levels = c("F", "M"), labels = c("Females", "Males")),
         celltype = factor(celltype, levels = ct_levels),
         sig_lab = factor(if_else(FDR < FDR_CUT, "FDR < 0.05", "n.s."), levels = c("FDR < 0.05", "n.s.")),
         absFC = abs(log2FC))
lim <- max(1, quantile(abs(bub$log2FC), 0.98, na.rm = TRUE))
Y_2B <- paste0("Top ", TOP_N, " genes, periodontitis vs healthy (within sex)")

p2b_dir <- ggplot(bub, aes(celltype, gene, size = absFC, fill = pmax(pmin(log2FC, lim), -lim), colour = sig_lab)) +
  geom_point(shape = 21, stroke = 1) + facet_grid(. ~ Sex, drop = FALSE) +
  scale_x_discrete(drop = FALSE) + scale_y_discrete(labels = disp) +
  scale_fill_gradient2(low = DIS_LOW, mid = "white", high = DIS_HIGH, midpoint = 0, limits = c(-lim, lim),
                       name = "log2FC\n(periodontitis vs healthy)") +
  scale_colour_manual(values = c("FDR < 0.05" = "black", "n.s." = "grey70"), drop = FALSE, name = "Donor-level test") +
  scale_size(range = c(1, 9), name = "|log2FC|") +
  labs(title = "Figure 2B - Top disease-associated genes, within-sex (donor-level pseudobulk)",
       subtitle = paste0("Top ", TOP_N, " genes by donor-level P (edgeR QL, batch-adjusted), drawn alternately from the female and male analyses"),
       x = NULL, y = Y_2B) +
  MyTheme + theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 9)) +
  guides(colour = guide_legend(override.aes = list(size = 5, fill = "white")))
save_fig(p2b_dir, "Fig2B_v8_WithinSex_PB_fill-DiseaseDirection", 12, 7.5)

# Variante fedele alla legenda attuale: fill = direzione del dimorfismo di sesso (F vs M)
p2b_sex <- ggplot(bub, aes(celltype, gene, size = absFC, fill = lfc_FM, colour = sig_lab)) +
  geom_point(shape = 21, stroke = 1) + facet_grid(. ~ Sex, drop = FALSE) +
  scale_x_discrete(drop = FALSE) + scale_y_discrete(labels = disp) +
  scale_fill_gradient2(low = SexCols[["M"]], mid = "white", high = SexCols[["F"]], midpoint = 0,
                       na.value = "grey90", name = "log2FC (F vs M)") +
  scale_colour_manual(values = c("FDR < 0.05" = "black", "n.s." = "grey70"), drop = FALSE, name = "Disease effect") +
  scale_size(range = c(1, 9), name = "|log2FC|\n(Perio vs Healthy)") +
  labs(title = "Figure 2B - Top disease-associated genes, within-sex (donor-level pseudobulk)",
       subtitle = "Size: disease effect within each sex | Fill: sex bias of the gene in that cell type (blue = higher in males, pink = higher in females)",
       x = NULL, y = Y_2B) +
  MyTheme + theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 9)) +
  guides(colour = guide_legend(override.aes = list(size = 5, fill = "white")))
save_fig(p2b_sex, "Fig2B_v8_WithinSex_PB_fill-SexBias", 12, 7.5)

# Variante di confronto: stessa figura ma con selezione dai risultati MAST gia' esistenti,
# ordinati per FDR e, a parita', per |log2FC| (corregge il bug alfabetico senza cambiare metodo).
mast_f <- file.path(path.expand(RES_DIR), "DE_WithinSex_PeriodontitisVsHealthy_v6.csv")
if (file.exists(mast_f)) {
  mast <- suppressMessages(read_csv(mast_f, show_col_types = FALSE))
  if (!"FDR" %in% colnames(mast)) mast <- mast |> group_by(Sex, celltype) |> mutate(FDR = p.adjust(p_val, "BH")) |> ungroup()
  mast_rank <- mast |> filter(!is_excl(gene), pmax(pct.1, pct.2) >= 0.10, FDR < FDR_CUT) |>
    group_by(gene) |> arrange(FDR, desc(abs(avg_log2FC)), .by_group = TRUE) |> slice(1) |> ungroup() |>
    arrange(FDR, desc(abs(avg_log2FC)), gene)
  top_mast <- head(mast_rank$gene, TOP_N)
  write_csv(head(mast_rank, 200), file.path(OUT_DIR, "Fig2B_gene_ranking_MAST_top200_v8.csv"))
  message("Top ", TOP_N, " con MAST (FDR, poi |log2FC|): ", paste(top_mast, collapse = ", "))
  message("  in comune con la selezione pseudobulk: ", length(intersect(top_mast, top_2b)), " / ", TOP_N)
  bm <- mast |> filter(gene %in% top_mast) |>
    mutate(gene = factor(gene, levels = rev(top_mast)),
           Sex = factor(Sex, levels = c("F", "M"), labels = c("Females", "Males")),
           sig_lab = factor(if_else(FDR < FDR_CUT, "FDR < 0.05", "n.s."), levels = c("FDR < 0.05", "n.s.")))
  limm <- max(1, quantile(abs(bm$avg_log2FC), 0.98, na.rm = TRUE))
  p2b_m <- ggplot(bm, aes(celltype, gene, size = abs(avg_log2FC), fill = pmax(pmin(avg_log2FC, limm), -limm), colour = sig_lab)) +
    geom_point(shape = 21, stroke = 1) + facet_grid(. ~ Sex) + scale_y_discrete(labels = disp) +
    scale_fill_gradient2(low = DIS_LOW, mid = "white", high = DIS_HIGH, midpoint = 0, limits = c(-limm, limm),
                         name = "log2FC\n(periodontitis vs healthy)") +
    scale_colour_manual(values = c("FDR < 0.05" = "black", "n.s." = "grey70"), drop = FALSE, name = "MAST (cell-level)") +
    scale_size(range = c(1, 9), name = "|log2FC|") +
    labs(title = "Figure 2B (confronto) - selezione MAST within-sex, ordinata per FDR e |log2FC|",
         subtitle = "Solo per confronto: test a singola cellula (pseudoreplicazione), non a livello di donatore", x = NULL, y = Y_2B) +
    MyTheme + theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 9)) +
    guides(colour = guide_legend(override.aes = list(size = 5, fill = "white")))
  save_fig(p2b_m, "Fig2B_v8_WithinSex_MAST_confronto", 12, 7.5)
}


# ==============================================================================
# SEZ. 6b — PANNELLO 2A: heatmap dei top geni sex-biased (stesso difetto di selezione in v7)
#   In v7 top15F/top15M erano scelti con arrange(min FDR) |> slice_head(15): con molti FDR == 0
#   anche qui decideva l'ordine alfabetico. Qui: F vs M pooled (~ Batch + Condition + Sex),
#   ordinati per p-value e poi |log2FC|. Due versioni:
#     - tutti i geni      (attesi in testa i geni dei cromosomi sessuali: XIST, RPS4Y1, DDX3Y, ...)
#     - solo autosomici   (se si vuole mostrare il programma autosomico: va dichiarato in legenda)
# ==============================================================================
logcpm_long <- bind_rows(lapply(names(pb), function(ct) {
  y <- edgeR::cpm(DGEList(pb[[ct]]), log = TRUE, prior.count = 1)
  as.data.frame(as.table(y), stringsAsFactors = FALSE) |>
    setNames(c("gene", "SampleID", "logcpm")) |> mutate(celltype = ct)
}))
make_2a <- function(autosomal_only) {
  sp <- de_sex_pool |> filter(donor_set == "Full", !is_excl(gene), FDR < FDR_CUT)
  if (autosomal_only) sp <- sp |> filter(gonosome == "autosomal")
  rk <- sp |> group_by(gene) |> arrange(p_val, desc(abs(log2FC)), .by_group = TRUE) |> slice(1) |> ungroup() |>
    arrange(p_val, desc(abs(log2FC)), gene)
  topF <- head(rk$gene[rk$log2FC > 0], TOP_N); topM <- head(rk$gene[rk$log2FC < 0], TOP_N)
  g <- c(topF, topM)
  tag <- if (autosomal_only) "AutosomalOnly" else "AllGenes"
  if (length(g) < 2) { message("  2A (", tag, "): meno di 2 geni significativi, figura saltata"); return(invisible(NULL)) }
  write_csv(rk |> filter(gene %in% g) |> mutate(signature = if_else(log2FC > 0, "F", "M")) |>
              select(signature, gene, best_celltype = celltype, log2FC, p_val, FDR, chromosome, gonosome),
            file.path(OUT_DIR, paste0("Fig2A_selected_genes_", tag, "_v8.csv")))
  d <- logcpm_long |> filter(gene %in% g) |> left_join(donors, by = "SampleID") |>
    group_by(gene, celltype, Sex, Condition, Batch) |> summarise(e = mean(logcpm), .groups = "drop") |>
    group_by(gene, celltype, Sex, Condition) |> summarise(e = mean(e), .groups = "drop") |>      # cohort-balanced
    group_by(gene) |> mutate(z = as.numeric(scale(e))) |> ungroup() |>
    mutate(gene = factor(gene, levels = rev(g)), celltype = factor(celltype, levels = ct_levels),
           Sex = factor(Sex, levels = c("F", "M"), labels = c("Females", "Males")))
  gon <- setNames(rk$gonosome, rk$gene)[rev(g)]
  lab_col <- unname(c(autosomal = "black", chrX = SexColsText[["F"]], chrY = SexColsText[["M"]], unannotated = "grey50")[gon])
  n_auto <- sum(gon == "autosomal"); pct_auto <- round(100 * n_auto / length(g))
  p <- ggplot(d, aes(celltype, gene, fill = z)) + geom_tile(colour = "white", linewidth = 0.3) +
    facet_grid(Sex ~ Condition) +
    scale_fill_gradient2(low = ZLOW, mid = "white", high = ZHIGH, name = "Expr (z)") + scale_y_discrete(labels = disp) +
    labs(title = paste0("Figure 2A - Top ", length(topF), " female-biased + top ", length(topM), " male-biased genes (donor-level, ", tag, ")"),
         subtitle = paste0("Gene labels: black = autosomal, pink = X-linked, blue = Y-linked | autosomal: ", n_auto, "/", length(g), " (", pct_auto, "%)"),
         x = NULL, y = NULL) +
    MyTheme + theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
                    axis.text.y = suppressWarnings(element_text(size = 7, colour = lab_col)))
  suppressWarnings(save_fig(p, paste0("Fig2A_v8_Heatmap_TopSexGenes_", tag), 11, 9))
  message("  2A (", tag, "): autosomici ", n_auto, "/", length(g), " (", pct_auto, "%)")
  invisible(g)
}
genes_2a_all <- make_2a(FALSE); genes_2a_auto <- make_2a(TRUE)

# ==============================================================================
# SEZ. 6c — Controllo dei nomi dei geni mostrati nei pannelli (simboli ufficiali HGNC)
#   Per ogni gene di 2A e 2B: simbolo usato nei dati, simbolo ufficiale corrente (gli alias e i
#   vecchi nomi vengono ricondotti al simbolo ufficiale), cromosoma. Da leggere prima di citarli.
# ==============================================================================
chk_genes <- unique(c(top_2b, genes_2a_all, genes_2a_auto))
official <- if (requireNamespace("limma", quietly = TRUE) && requireNamespace("org.Hs.eg.db", quietly = TRUE))
  tryCatch(limma::alias2SymbolTable(disp(chk_genes), species = "Hs"), error = function(e) rep(NA_character_, length(chk_genes))) else
  rep(NA_character_, length(chk_genes))
sym_chk <- tibble::tibble(gene_in_data = chk_genes, label_in_figure = disp(chk_genes), official_symbol = official,
                          chromosome = unname(chr_map[chk_genes]),
                          panel = paste0(if_else(chk_genes %in% top_2b, "2B ", ""),
                                         if_else(chk_genes %in% c(genes_2a_all, genes_2a_auto), "2A", "")),
                          to_check = is.na(official) | official != disp(chk_genes))
write_csv(sym_chk, file.path(OUT_DIR, "Check_GeneSymbols_HGNC_v8.csv"))
message("Controllo simboli: ", sum(sym_chk$to_check), " / ", nrow(sym_chk), " geni da verificare (vedi Check_GeneSymbols_HGNC_v8.csv)")
rm(logcpm_long); invisible(gc())


# ==============================================================================
# SEZ. 7 — PANNELLO 2C candidato: bar plot divergente (al posto del Venn)
#   n. di geni sex-biased per tipo cellulare, verso F (destra) e verso M (sinistra),
#   in salute e in parodontite. Mostra insieme numerosita' e direzione.
# ==============================================================================
bar <- sex_counts |> filter(donor_set == "Full") |>
  select(celltype, Condition, up_in_F, up_in_M) |>
  pivot_longer(c(up_in_F, up_in_M), names_to = "dir", values_to = "n") |>
  mutate(n_signed = if_else(dir == "up_in_M", -n, n),
         dir = factor(dir, levels = c("up_in_F", "up_in_M"), labels = c("Higher in females", "Higher in males")),
         celltype = factor(celltype, levels = rev(ct_levels)))
p2c <- ggplot(bar, aes(n_signed, celltype, fill = dir)) +
  geom_col(width = 0.7, colour = "grey25", linewidth = 0.25) + geom_vline(xintercept = 0, linewidth = 0.4) +
  facet_grid(. ~ Condition) +
  scale_fill_manual(values = c("Higher in females" = SexCols[["F"]], "Higher in males" = SexCols[["M"]]), name = NULL) +
  scale_x_continuous(labels = function(x) abs(x)) +
  labs(title = "Figure 2C (candidate) - Sex-biased genes per cell type, donor-level pseudobulk",
       subtitle = paste0("Genes with FDR < ", FDR_CUT, " and |log2FC| > ", LFC_CUT, " (F vs M, batch-adjusted)"),
       x = "Number of sex-biased genes", y = NULL) +
  MyTheme + theme(legend.position = "bottom")
save_fig(p2c, "Fig2C_v8_DivergingBar_SexDEG_PB", 10, 5)


# ==============================================================================
# SEZ. 7b — FIGURA DEL RISULTATO PRINCIPALE (oggi riportato in tabella)
#   Quanti geni cambiano con la parodontite ENTRO ciascun sesso, per tipo cellulare:
#   a destra i geni piu' espressi nei malati, a sinistra quelli piu' espressi nei sani.
#   Due versioni: donatore (pseudobulk, quella difendibile) e MAST (i numeri oggi nel testo).
# SEZ. 7c — AL POSTO DEL VENN: i geni di malattia sono condivisi fra i sessi?
#   Per tipo cellulare: geni significativi solo nelle F, solo nei M, in entrambi (stesso verso / verso opposto).
# ==============================================================================
count_within <- function(df) df |> group_by(Sex, celltype) |>
  summarise(n_tested = n(), up_in_perio = sum(sig & lfc > 0, na.rm = TRUE),
            down_in_perio = sum(sig & lfc < 0, na.rm = TRUE), .groups = "drop")
overlap_within <- function(df) {
  w <- df |> filter(sig) |> mutate(dirn = sign(lfc)) |> select(gene, celltype, Sex, dirn) |>
    pivot_wider(names_from = Sex, values_from = dirn, names_prefix = "d_", values_fn = dplyr::first)
  for (cc in c("d_F", "d_M")) if (!cc %in% colnames(w)) w[[cc]] <- NA_real_
  w |> mutate(class = case_when(!is.na(d_F) & !is.na(d_M) & d_F == d_M ~ "Shared, same direction",
                                !is.na(d_F) & !is.na(d_M) ~ "Shared, opposite direction",
                                !is.na(d_F) ~ "Female-only", TRUE ~ "Male-only")) |>
    count(celltype, class, name = "n")
}
OV_LEV <- c("Female-only", "Shared, same direction", "Shared, opposite direction", "Male-only")
OV_COL <- c("Female-only" = SexCols[["F"]], "Shared, same direction" = "grey60",
            "Shared, opposite direction" = "grey25", "Male-only" = SexCols[["M"]])
plot_main <- function(cnt, ttl, sub, lev) {
  d <- cnt |> pivot_longer(c(up_in_perio, down_in_perio), names_to = "dir", values_to = "n") |>
    mutate(n_signed = if_else(dir == "down_in_perio", -n, n),
           hj = if_else(dir == "down_in_perio", 1.2, -0.2),
           dir = factor(dir, levels = c("down_in_perio", "up_in_perio"),
                        labels = c("Higher in healthy", "Higher in periodontitis")),
           celltype = factor(celltype, levels = rev(lev)),
           Sex = factor(Sex, levels = c("F", "M"), labels = c("Females", "Males")))
  ggplot(d, aes(n_signed, celltype, fill = dir)) +
    geom_col(width = 0.7, colour = "grey25", linewidth = 0.25) + geom_vline(xintercept = 0, linewidth = 0.4) +
    geom_text(aes(label = n, hjust = hj), size = 3) +
    facet_grid(. ~ Sex, drop = FALSE) + scale_y_discrete(drop = FALSE) +
    scale_fill_manual(values = c("Higher in healthy" = CondCols[["Healthy"]],
                                 "Higher in periodontitis" = CondCols[["Periodontitis"]]), name = NULL, drop = FALSE) +
    scale_x_continuous(labels = function(x) abs(x), expand = expansion(mult = 0.18)) +
    labs(title = ttl, subtitle = sub, x = "Number of differentially expressed genes (periodontitis vs healthy)", y = NULL) +
    MyTheme + theme(legend.position = "bottom")
}
plot_overlap <- function(ov, ttl, sub, lev) {
  ov <- ov |> mutate(class = factor(class, levels = OV_LEV), celltype = factor(celltype, levels = rev(lev)))
  ggplot(ov, aes(n, celltype, fill = class)) +
    geom_col(width = 0.7, colour = "grey25", linewidth = 0.25, position = position_stack(reverse = TRUE)) +
    scale_fill_manual(values = OV_COL, name = NULL, drop = FALSE) + scale_y_discrete(drop = FALSE) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
    labs(title = ttl, subtitle = sub, x = "Disease-associated genes (n)", y = NULL) +
    MyTheme + theme(legend.position = "bottom") + guides(fill = guide_legend(nrow = 2))
}
thr_lab <- paste0("FDR < ", FDR_CUT, " and |log2FC| > ", LFC_CUT)

pb_w   <- de_within |> filter(donor_set == "Full") |> mutate(lfc = log2FC)
cnt_pb <- count_within(pb_w); ov_pb <- overlap_within(pb_w)
write_csv(bind_rows(lapply(split(de_within, de_within$donor_set), function(x)
  count_within(x |> mutate(lfc = log2FC)) |> mutate(donor_set = x$donor_set[1], method = "pseudobulk edgeR (donor-level)"))),
  file.path(OUT_DIR, "MainResult_WithinSex_DEGcounts_PB_v8.csv"))
write_csv(ov_pb |> mutate(method = "pseudobulk edgeR (donor-level)"), file.path(OUT_DIR, "MainResult_WithinSex_Overlap_FvsM_PB_v8.csv"))
save_fig(plot_main(cnt_pb, "Main result - Genes changing with periodontitis within each sex (donor-level pseudobulk)",
                   paste0(thr_lab, "; edgeR quasi-likelihood, batch-adjusted; unit of analysis = donor"), ct_levels),
         "FigMain_v8_WithinSex_DEGcounts_PB", 11, 5.5)
if (nrow(ov_pb) > 0) save_fig(plot_overlap(ov_pb, "Figure 2C (candidate) - Are disease-associated genes shared between sexes? (donor-level)",
                                           paste0(thr_lab, ", periodontitis vs healthy within sex"), ct_levels),
                              "Fig2C_v8_Overlap_WithinSex_PB", 9, 5.5) else
  message("  Overlap F/M (pseudobulk): nessun gene significativo, figura saltata")

if (file.exists(mast_f)) {
  mast_w <- mast |> mutate(lfc = avg_log2FC, sig = FDR < FDR_CUT & abs(avg_log2FC) > LFC_CUT)
  lev_m  <- union(ct_levels, sort(unique(mast_w$celltype)))
  cnt_m  <- count_within(mast_w); ov_m <- overlap_within(mast_w)
  write_csv(cnt_m |> mutate(method = "MAST (cell-level)"), file.path(OUT_DIR, "MainResult_WithinSex_DEGcounts_MAST_v8.csv"))
  write_csv(ov_m |> mutate(method = "MAST (cell-level)"), file.path(OUT_DIR, "MainResult_WithinSex_Overlap_FvsM_MAST_v8.csv"))
  save_fig(plot_main(cnt_m, "Main result - Genes changing with periodontitis within each sex (MAST, cell-level)",
                     paste0(thr_lab, "; cells as replicates (pseudoreplication): counts are inflated, for comparison only"), lev_m),
           "FigMain_v8_WithinSex_DEGcounts_MAST", 11, 5.5)
  if (nrow(ov_m) > 0) save_fig(plot_overlap(ov_m, "Figure 2C (candidate) - Are disease-associated genes shared between sexes? (MAST, cell-level)",
                                            paste0(thr_lab, ", periodontitis vs healthy within sex"), lev_m),
                               "Fig2C_v8_Overlap_WithinSex_MAST", 9, 5.5)
}


# ==============================================================================
# SEZ. 8 — Chiusura
# ==============================================================================
sink(file.path(OUT_DIR, "session_info_Step9_v8.txt")); print(sessionInfo()); sink()
message("\nSTEP 9 v8 COMPLETATO - output in: ", OUT_DIR)
