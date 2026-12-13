# [2026-11-15] Percorsi aggiornati alla nuova struttura delle cartelle (vedi 00_LEGGIMI). Nessun'altra modifica.
# ==============================================================================
# STEP 8c  —  RIEPILOGO COMPATTO PER LA STESURA DEL MANOSCRITTO
# ------------------------------------------------------------------------------
# Genera un SINGOLO file Excel LEGGERO (solo tabelle-riepilogo, niente matrici
# per-gene enormi, niente immagini) a partire dai CSV gia' prodotti da Step4 v7
# e STEP_8 v7. Pensato per scrivere/aggiornare i Results (e per essere caricato
# facilmente altrove).
#
# USO:  impostare OUT_DIR sul percorso "04_Results_v8" usato da Step4/STEP_8, poi
#       source("Step8c_Manuscript_Summary_Excel.R")
#       (se lo lanci nella stessa sessione dopo STEP_8, OUT_DIR e' gia' definito)
#
# Requisiti: install.packages(c("openxlsx","tidyverse"))
# ==============================================================================

suppressPackageStartupMessages({ library(openxlsx); library(tidyverse) })

## --- percorso output --------------------------------------------------------
if (!exists("OUT_DIR")) OUT_DIR <- "./04_Results_v8"   # <-- MODIFICA se necessario
stopifnot("OUT_DIR non esiste" = dir.exists(OUT_DIR))
XLSX_OUT <- file.path(OUT_DIR, "Manuscript_Results_Summary_v8.xlsx")   # [V8-8] prima "_v7"

## --- helper -----------------------------------------------------------------
rd <- function(name) {                       # legge un CSV se presente, else NULL
  f <- file.path(OUT_DIR, name)
  if (file.exists(f)) {
    out <- tryCatch(readr::read_csv(f, show_col_types = FALSE),
                    error = function(e) { message("  ! errore su ", name, ": ", e$message); NULL })
    if (!is.null(out)) message("  letto: ", name, "  (", nrow(out), " righe)")
    out
  } else { message("  assente (salto): ", name); NULL }
}
num <- function(x) suppressWarnings(as.numeric(x))

sheets <- list()   # nome_foglio -> data.frame
add    <- function(nm, df) if (!is.null(df) && nrow(df) > 0) sheets[[nm]] <<- df

## ============================================================================
## 1. Lettura dei riepiloghi
## ============================================================================
message("\n[1/3] Lettura CSV riepilogo...")
imbalance   <- rd("QC_CohortImbalance_per_StatusSex.csv")
composition <- rd("Composition_per_patient.csv")

prop_h      <- rd("Propeller_Sex_Healthy.csv")
prop_p      <- rd("Propeller_Sex_Periodontitis_Full.csv")
prop_pnd    <- rd("Propeller_Sex_Periodontitis_NoDM.csv")
prop_hca    <- rd("Propeller_Sex_Healthy_CohortAdj_v7.csv")
prop_pca    <- rd("Propeller_Sex_Periodontitis_CohortAdj_v7.csv")

cover       <- rd("DE_Coverage_Report_v6.csv")                # F-vs-M: n_genes / n_sig
degcounts   <- rd("DEG_Counts_FvsM_byCelltype_v7.csv")        # da STEP_8 (FDR-based)
autosom     <- rd("Autosomal_Fraction_SexDEG_v7.csv")
inter_sum   <- rd("Pseudobulk_Interaction_Summary_v7.csv")
within_sum  <- rd("DE_WithinSex_Summary_v7.csv")              # se generato dallo snippet
within_full <- rd("DE_WithinSex_PeriodontitisVsHealthy_v6.csv")
sex_de_full <- rd("DE_CellType_Specific_SexEffect_v6.csv")    # per-gene F-vs-M
cc_stab     <- rd("CellChat_Exclusivity_Stability_v7.csv")
sen_lme     <- rd("Immunosenescence_LME_v6.csv")
transage    <- rd("TransAge_surrogate_donor_level.csv")

# [V8-8] Risultati a livello di DONATORE (script 05 e 08) e controlli di qualita' v8: sono i numeri da usare nei
#        Results. Le tabelle MAST qui sopra trattano le cellule come repliche e restano solo come confronto.
qc_dup   <- rd("Step0_QC_v8/Step0_DuplicateSamples_v8.csv")
qc_sex   <- rd("Step0_QC_v8/Step0_SexCheck_perSample_v8.csv")
d_fvsm   <- rd("Step9_Pseudobulk_v8/Check_SexDEG_counts_PB_v8.csv")
d_chr    <- rd("Step9_Pseudobulk_v8/Check_Autosomal_vs_background_PB_v8.csv")
d_within <- rd("Step9_Pseudobulk_v8/MainResult_WithinSex_DEGcounts_PB_v8.csv")
d_inter  <- rd("Step9_Pseudobulk_v8/Check_Interaction_SexByCondition_counts_PB_v8.csv")
d_dm     <- rd("Step9_Pseudobulk_v8/Check_WithinSex_DiabetesSeparated_counts_PB_v8.csv")
d_pca    <- rd("Step10_PCA_v8/PCA_centroid_distance_tests_v8.csv")
# [V8-9] quadro d'insieme (script 07): fattori che fanno variare i dati, composizione ed espressione con l'eta' nel modello
o_don    <- rd("Overview_DonorLevel_v8/A_Donor_table_v8.csv")
o_drv    <- rd("Overview_DonorLevel_v8/B_Variance_drivers_v8.csv")
o_comp   <- rd("Overview_DonorLevel_v8/C_Composition_models_v8.csv")
o_rob    <- rd("Overview_DonorLevel_v8/D_DE_robustness_counts_v8.csv")
o_sexg   <- rd("Overview_DonorLevel_v8/D_DE_sex_genes_AgeAdjusted_v8.csv")
o_sets   <- rd("Overview_DonorLevel_v8/E_GeneSets_inflammation_v8.csv")

## ============================================================================
## 2. Derivazioni compatte
## ============================================================================
message("[2/3] Costruzione fogli compatti...")

# --- Abbondanza differenziale: propeller base + cohort-adjusted, un unico foglio
prop_all <- dplyr::bind_rows(
  if (!is.null(prop_h))   dplyr::mutate(prop_h,   analysis = "Healthy (F vs M)"),
  if (!is.null(prop_p))   dplyr::mutate(prop_p,   analysis = "Periodontitis (F vs M)"),
  if (!is.null(prop_pnd)) dplyr::mutate(prop_pnd, analysis = "Periodontitis noDM (F vs M)"),
  if (!is.null(prop_hca)) dplyr::mutate(prop_hca, analysis = "Healthy cohort-adj (F vs M)"),
  if (!is.null(prop_pca)) dplyr::mutate(prop_pca, analysis = "Periodontitis cohort-adj (F vs M)")
)
if (!is.null(prop_all) && nrow(prop_all) > 0)
  prop_all <- dplyr::relocate(prop_all, analysis)

# --- Within-sex: se manca il riepilogo, calcolalo al volo dal per-gene
if (is.null(within_sum) && !is.null(within_full) &&
    all(c("FDR","avg_log2FC","Sex","celltype") %in% names(within_full))) {
  within_sum <- within_full |>
    dplyr::group_by(Sex, celltype) |>
    dplyr::summarise(n_tested       = dplyr::n(),
                     n_sig_FDR       = sum(FDR < 0.05, na.rm = TRUE),
                     n_sig_FDR_LFC   = sum(FDR < 0.05 & abs(avg_log2FC) > 0.25, na.rm = TRUE),
                     up_perio        = sum(FDR < 0.05 & avg_log2FC >  0.25, na.rm = TRUE),
                     down_perio      = sum(FDR < 0.05 & avg_log2FC < -0.25, na.rm = TRUE),
                     .groups = "drop")
}

# --- Top geni sesso-biased (compatto: max ~40 per condizione x direzione)
top_sex <- NULL
if (!is.null(sex_de_full) &&
    all(c("gene","FDR","avg_log2FC","celltype","Condition") %in% names(sex_de_full))) {
  gono <- if ("gonosome" %in% names(sex_de_full)) "gonosome" else NULL
  top_sex <- sex_de_full |>
    dplyr::filter(FDR < 0.05, abs(avg_log2FC) > 0.25) |>
    dplyr::mutate(direction = ifelse(avg_log2FC > 0, "F>M", "M>F")) |>
    dplyr::group_by(Condition, direction) |>
    dplyr::arrange(FDR, .by_group = TRUE) |>
    dplyr::slice_head(n = 40) |>
    dplyr::ungroup() |>
    dplyr::select(dplyr::any_of(c("gene","celltype","Condition","direction",
                                  "avg_log2FC","p_val","FDR","gonosome","chromosome")))
}

# --- CellChat: vie stabilmente sesso-esclusive (freq == 1 su tutti i seed)
cc_excl <- NULL
if (!is.null(cc_stab)) {
  fcols <- intersect(c("freq_F_only","freq_M_only"), names(cc_stab))
  if (length(fcols) > 0)
    cc_excl <- cc_stab |>
      dplyr::filter(dplyr::if_any(dplyr::all_of(fcols), ~ .x >= 0.8)) |>
      dplyr::arrange(dplyr::desc(dplyr::coalesce(.data[[fcols[1]]], 0)))
}

## --- KEY NUMBERS (foglio di testa): metriche headline per i Results ----------
kv <- tibble::tibble(metric = character(), value = character())
push <- function(m, v) kv <<- dplyr::add_row(kv, metric = m, value = as.character(v))

# [V8-8] prima i numeri a livello di donatore
if (!is.null(transage)) push("Donatori analizzati", nrow(transage))
if (!is.null(qc_dup))   push("Coppie di campioni identici fra GSE174609 e GSE244515 (stesso campione depositato due volte)", nrow(qc_dup))
if (!is.null(d_fvsm) && all(c("donor_set","Condition","n_sig") %in% names(d_fvsm))) {
  x <- d_fvsm[d_fvsm$donor_set == "Full", ]
  for (cn in unique(x$Condition))
    push(paste0("DONATORE - geni F vs M, somma sui tipi cellulari - ", cn), sum(num(x$n_sig[x$Condition == cn]), na.rm = TRUE))
}
if (!is.null(d_chr) && all(c("donor_set","Condition","pct_autosomal_sig","pct_autosomal_background") %in% names(d_chr))) {
  x <- d_chr[d_chr$donor_set == "Full", ]
  for (i in seq_len(nrow(x)))
    push(paste0("DONATORE - quota autosomica dei geni F vs M - ", x$Condition[i], " (% | atteso %)"),
         paste0(round(num(x$pct_autosomal_sig[i]), 1), " | ", round(num(x$pct_autosomal_background[i]), 1)))
}
if (!is.null(d_inter) && "n_sig" %in% names(d_inter))
  push("DONATORE - interazione sesso x condizione, geni significativi (somma sui tipi cellulari)", sum(num(d_inter$n_sig), na.rm = TRUE))
if (!is.null(d_within) && all(c("Sex","donor_set","up_in_perio","down_in_perio") %in% names(d_within))) {
  for (ds in unique(d_within$donor_set)) for (sx in unique(d_within$Sex)) {
    x <- d_within[d_within$donor_set == ds & d_within$Sex == sx, ]
    if (nrow(x)) push(paste0("DONATORE - geni parodontite vs sani entro sesso, somma sui tipi cellulari - ", sx, " (", ds, ")"),
                      if (all(is.na(num(x$up_in_perio)))) "non stimabile" else sum(num(x$up_in_perio), num(x$down_in_perio), na.rm = TRUE))
  }
}
if (!is.null(d_pca) && all(c("profile","donor_set","dist_FM_Healthy","dist_FM_Perio","p_delta_two_sided") %in% names(d_pca))) {
  for (i in seq_len(nrow(d_pca)))
    push(paste0("DONATORE - PCA, distanza F-M sani | parodontite | p della differenza - ", d_pca$profile[i], " - ", d_pca$donor_set[i]),
         paste0(round(num(d_pca$dist_FM_Healthy[i]), 1), " | ", round(num(d_pca$dist_FM_Perio[i]), 1), " | ", signif(num(d_pca$p_delta_two_sided[i]), 2)))
}
if (!is.null(prop_hca) && "FDR" %in% names(prop_hca))
  push("Abbondanza aggiustata per lotto: min FDR (F vs M, sani)", signif(min(num(prop_hca$FDR), na.rm = TRUE), 3))
if (!is.null(prop_pca) && "FDR" %in% names(prop_pca))
  push("Abbondanza aggiustata per lotto: min FDR (F vs M, parodontite)", signif(min(num(prop_pca$FDR), na.rm = TRUE), 3))
if (!is.null(o_drv) && all(c("fattore","quota_PC1_5") %in% names(o_drv))) {
  x <- o_drv |> dplyr::group_by(fattore) |> dplyr::summarise(m = mean(quota_PC1_5), .groups = "drop") |> dplyr::arrange(dplyr::desc(m))
  for (i in seq_len(nrow(x))) push(paste0("QUADRO - quota di variabilita' fra donatori associata a: ", x$fattore[i], " (%, media sui tipi cellulari)"), round(100 * x$m[i], 1))
}
if (!is.null(o_rob) && all(c("contrasto","modello","n_sig") %in% names(o_rob))) {
  x <- o_rob |> dplyr::group_by(contrasto, modello) |> dplyr::summarise(n = sum(n_sig), .groups = "drop") |>
    tidyr::pivot_wider(names_from = modello, values_from = n)
  for (i in seq_len(nrow(x))) push(paste0("DONATORE - geni significativi: ", x$contrasto[i], "  [solo lotto | + eta' | + eta' e stato tecnico]"),
                                   paste(unlist(x[i, -1]), collapse = " | "))
}
if (!is.null(o_comp) && all(c("modello","test","p","celltype") %in% names(o_comp))) {
  x <- o_comp[o_comp$modello == "lotto_eta" & o_comp$p < 0.05, ]
  for (i in seq_len(nrow(x))) push(paste0("COMPOSIZIONE (lotto + eta') - ", x$celltype[i], " - ", x$test[i], "  [p | FDR]"), paste0(signif(x$p[i], 2), " | ", signif(x$FDR[i], 2)))
}
push("--- da qui: MAST, cellule come repliche. NON citare come risultati ---", "")
if (!is.null(cover)) {
  tot_sig <- sum(num(cover$n_sig), na.rm = TRUE)
  push("MAST (livello cellula) - Sex DEG (F vs M) totali [FDR<0.05 & |LFC|>0.25]", tot_sig)
}
if (!is.null(autosom) && all(c("gonosome","pct") %in% names(autosom))) {
  for (g in autosom$gonosome)
    push(paste0("MAST (livello cellula) - frazione DEG F vs M - ", g, " (%)"),
         round(num(autosom$pct[autosom$gonosome == g]), 2))
}
if (!is.null(inter_sum) && all(c("model","n_sig_FDR05") %in% names(inter_sum))) {
  for (i in seq_len(nrow(inter_sum)))
    push(paste0("Interazione sesso x condizione — ", inter_sum$model[i],
                " (geni FDR<0.05 / testati)"),
         paste0(inter_sum$n_sig_FDR05[i], " / ", inter_sum$n_genes_tested[i]))
}
if (!is.null(cc_excl)) push("Vie CellChat sesso-esclusive stabili (>=80% dei seed)", nrow(cc_excl))
if (!is.null(prop_p) && "FDR" %in% names(prop_p))
  push("Abbondanza NON aggiustata per lotto: min FDR (F vs M, parodontite)", signif(min(num(prop_p$FDR), na.rm = TRUE), 3))
push("File generato", format(Sys.time(), "%Y-%m-%d %H:%M"))
key_numbers <- kv

## --- README foglio -----------------------------------------------------------
readme <- tibble::tribble(
  ~foglio,                    ~contenuto,
  "00_KEY_NUMBERS",           "Metriche headline per i Results (auto-estratte)",
  "D1_QC_duplicates",         "Campioni identici fra GSE174609 e GSE244515",
  "D2_QC_sex_check",          "Sesso dichiarato contro XIST e geni Y, per campione",
  "D3_Donor_FvsM_counts",     "DONATORE: geni F vs M per tipo cellulare e condizione",
  "D4_Donor_FvsM_chrom",      "DONATORE: quota autosomica / X / Y dei geni F vs M",
  "D5_Donor_WithinSex",       "DONATORE: geni parodontite vs sani entro sesso",
  "D6_Donor_Interaction",     "DONATORE: interazione sesso x condizione per tipo cellulare",
  "D7_Donor_Diabetes",        "DONATORE: parodontite senza diabete e con diabete, contro i sani",
  "D8_Donor_PCA_tests",       "DONATORE: PCA, distanza F-M e test per permutazione",
  "O1-O6",                    "QUADRO D'INSIEME (script 07): donatori, fattori di variabilita', composizione ed espressione con l'eta' nel modello, gruppi di geni",
  "(fogli 04-08)",            "MAST, cellule come repliche: solo per confronto, NON citare come risultati",
  "01_Cohort_Imbalance",      "Sbilanciamento coorte x stato x sesso (confounding)",
  "02_Composition",           "Proporzioni per paziente (donor-level)",
  "03_Abundance_propeller",   "Abbondanza differenziale F vs M (base + noDM + cohort-adjusted)",
  "04_SexDEG_counts",         "Conteggi DEG F vs M per cell type x condizione (stratificato)",
  "05_Autosomal_fraction",    "Ripartizione cromosomica dei DEG sesso-specifici (genome-wide)",
  "06_WithinSex_summary",     "Conteggi DEG Perio vs Healthy, per sesso (stratificato)",
  "07_Interaction_summary",   "Test formale sesso x condizione (pseudobulk): under-power",
  "08_Top_sexDEG",            "Top geni sesso-biased (max 40 per condizione x direzione)",
  "09_CellChat_stability",    "Stabilita' vie sesso-esclusive su piu' seed",
  "10_Senescence_LME",        "Modello misto immunosenescenza/eta' trascrittomica",
  "11_TransAge_donor",        "Surrogato di eta' trascrittomica a livello di donatore"
)

## ============================================================================
## 3. Scrittura workbook
## ============================================================================
message("[3/3] Scrittura workbook...")
add("00_KEY_NUMBERS",         key_numbers)
add("00_README",              readme)
add("D1_QC_duplicates",       qc_dup)
add("D2_QC_sex_check",        qc_sex)
add("D3_Donor_FvsM_counts",   d_fvsm)
add("D4_Donor_FvsM_chrom",    d_chr)
add("D5_Donor_WithinSex",     d_within)
add("D6_Donor_Interaction",   d_inter)
add("D7_Donor_Diabetes",      d_dm)
add("D8_Donor_PCA_tests",     d_pca)
add("O1_Donor_table",         o_don)
add("O2_Variance_drivers",    o_drv)
add("O3_Composition_models",  o_comp)
add("O4_DE_with_age",         o_rob)
add("O5_Sex_genes_ageAdj",    o_sexg)
add("O6_GeneSets",            if (!is.null(o_sets) && nrow(o_sets) > 5000) o_sets[o_sets$p < 0.05, ] else o_sets)
add("01_Cohort_Imbalance",    imbalance)
add("02_Composition",         composition)
add("03_Abundance_propeller", prop_all)
add("04_SexDEG_counts",       if (!is.null(cover)) cover else degcounts)
add("05_Autosomal_fraction",  autosom)
add("06_WithinSex_summary",   within_sum)
add("07_Interaction_summary", inter_sum)
add("08_Top_sexDEG",          top_sex)
add("09_CellChat_stability",  cc_stab)
add("10_Senescence_LME",      sen_lme)
add("11_TransAge_donor",      transage)

wb  <- createWorkbook()
hs  <- createStyle(textDecoration = "bold", fgFill = "#1F4E79",
                   fontColour = "#FFFFFF", halign = "center", border = "TopBottomLeftRight")
# ordine: KEY e README per primi
ordered <- c("00_KEY_NUMBERS","00_README",
             setdiff(names(sheets), c("00_KEY_NUMBERS","00_README")))
for (nm in ordered) {
  df <- sheets[[nm]]; if (is.null(df)) next
  addWorksheet(wb, nm)
  writeData(wb, nm, df, headerStyle = hs, withFilter = TRUE)
  freezePane(wb, nm, firstRow = TRUE)
  setColWidths(wb, nm, cols = seq_len(ncol(df)), widths = "auto")
}
saveWorkbook(wb, XLSX_OUT, overwrite = TRUE)

sz <- round(file.info(XLSX_OUT)$size / 1024, 1)
message("\n============================================================")
message("OK  ->  ", XLSX_OUT)
message("Fogli: ", length(ordered), "  |  dimensione: ", sz, " KB")
message("============================================================")
print(as.data.frame(key_numbers))