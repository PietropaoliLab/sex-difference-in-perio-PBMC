# [2026-11-15] Percorsi aggiornati alla nuova struttura delle cartelle (vedi 00_LEGGIMI). Nessun'altra modifica.
# ==============================================================================
# MASTER CONSOLIDATOR — TUTTI I RISULTATI DEL PROGETTO in un unico Excel
# PBMC scRNA-seq — Sexual Dimorphism in Periodontitis   (Step 4 -> Step 8)
#
# Raccoglie in un solo .xlsx tutti gli output CSV/TXT prodotti da:
#   - Step4 (DE cell-type, DE within-sex, pseudobulk INTERACTION sesso x condizione,
#            Propeller, composizione, LME immunosenescenza, coverage, QC coorte)
#   - Step6 (Propeller all contrasts)
#   - Step7 (liste DisGeNET)
#   - Step8 (DE F-vs-M, DE H-vs-P, TransAge, Venn, Fig1F p, Fig2A/2B geni,
#            CellChat pathway sesso-esclusivi, Propeller subcluster)
#
# In testa produce un foglio OVERVIEW AUTO-CALCOLATO con i numeri chiave gia' pronti
# per la stesura rigorosa dei Results. Robusto ai file mancanti.
#
# Requisiti: install.packages(c("openxlsx","tidyverse"))
# ==============================================================================

suppressPackageStartupMessages({ library(openxlsx); library(tidyverse) })
select <- dplyr::select; filter <- dplyr::filter; rename <- dplyr::rename

# ---- percorsi (coerenti con l'intero progetto) ----
BASE     <- "./"
OUT_DIR  <- path.expand(file.path(BASE, "04_Results_v8"))
SFIG_DIR <- file.path(OUT_DIR, "Figures_Sara", "Supplementary")
FIGS_DIR <- file.path(OUT_DIR, "Figures_Sara")
XLSX_OUT <- file.path(OUT_DIR, "PBMC_SexDimorphism_MASTER_Consolidated.xlsx")
FDR_THR  <- 0.05

# ---- rilevamento automatico colonne (le tabelle vengono da tool diversi) ----
FDR_CANDS <- c("FDR","p_val_adj","padj","p.adjust","adj.P.Val","q.value","qvalue","q_value")  # [R2] preferisci FDR BH
PVAL_CANDS<- c("p_val","PValue","P.Value","p.value","pvalue","Pr(>F)")
LFC_CANDS <- c("avg_log2FC","logFC","log2FoldChange","log2FC","NES")
pick <- function(df, cands) { hit <- intersect(cands, names(df)); if (length(hit)) hit[1] else NA_character_ }

safe_csv   <- function(f, dir=OUT_DIR){ p<-file.path(dir,f); if(!file.exists(p)){message("  (assente) ",f);return(NULL)}; message("  ok  ",f); suppressMessages(readr::read_csv(p,show_col_types=FALSE)) }
safe_lines <- function(f, dir=OUT_DIR){ p<-file.path(dir,f); if(!file.exists(p))return(NULL); readLines(p,warn=FALSE) }
n_sig <- function(df, thr=FDR_THR){ if(is.null(df))return(NA_integer_); fc<-pick(df,FDR_CANDS); if(is.na(fc))return(NA_integer_); sum(df[[fc]]<thr, na.rm=TRUE) }

# ==============================================================================
# 1) MANIFEST — file da caricare (gruppo, foglio, descrizione)
# ==============================================================================
manifest <- tribble(
  ~file,                                          ~sheet,                   ~group,        ~descr,
  # --- coorte / QC ---
  "QC_CohortImbalance_per_StatusSex.csv",         "QC_Cohort_Imbalance",    "Batch/QC",   "Sbilanciamento coorte x StatusSex (confounding).",
  "Composition_per_patient.csv",                  "Composition_perPatient", "Batch/QC",   "Composizione cellulare per paziente.",
  "TransAge_surrogate_donor_level.csv",           "Donors_TransAge",        "Batch/QC",   "Metadati donatori + surrogato eta' trascrittomica (Step8).",
  "DE_Coverage_Report_v6.csv",                    "DE_Coverage_Report",     "Batch/QC",   "Copertura/QC dei test di DE (Step4).",
  # --- abbondanza differenziale ---
  "Propeller_Sex_Healthy.csv",                    "Prop_Sex_Healthy",       "Abundance",   "Propeller F vs M, Healthy (Step4).",
  "Propeller_Sex_Periodontitis_Full.csv",         "Prop_Sex_Perio_Full",    "Abundance",   "Propeller F vs M, Periodontitis full (Step4).",
  "Propeller_Sex_Periodontitis_NoDM.csv",         "Prop_Sex_Perio_NoDM",    "Abundance",   "Propeller F vs M, Perio senza diabetici (Step4).",
  "Propeller_All_Contrasts_v6.csv",               "Prop_All_Contrasts",     "Abundance",   "Propeller tutti i contrasti (Step6).",
  # --- interazione formale sesso x condizione (pseudobulk edgeR) ---
  "Pseudobulk_Interaction_Full.csv",              "PB_Interaction_Full",    "Interaction", "Pseudobulk interazione Sesso x Condizione, modello completo (Step4).",
  "Pseudobulk_Interaction_NoDM.csv",              "PB_Interaction_NoDM",    "Interaction", "Pseudobulk interazione, senza diabetici (Step4).",
  "Pseudobulk_Interaction_CohortA_Age.csv",       "PB_Interaction_CohortA", "Interaction", "Pseudobulk interazione, solo Coorte A con eta' (Step4).",
  # --- DE ---
  "DE_CellType_Specific_SexEffect_v6.csv",        "DE_SexEffect_MAST",      "DE",          "DE F vs M per tipo cellulare, MAST cohort-corrected (Step4).",
  "DE_WithinSex_PeriodontitisVsHealthy_v6.csv",   "DE_WithinSex_PDvsH",     "DE",          "DE Periodontitis vs Healthy per sesso x celltype (Step4).",
  "DE_FvsM_byCelltype_Group.csv",                 "DE_FvsM_CT_Group",       "DE",          "DE F vs M per celltype x condizione (Step8).",
  "DE_FvsM_pooled_byCelltype.csv",                "DE_FvsM_pooled",         "DE",          "DE F vs M pooled H+P per celltype (Step8, se salvato).",
  "DE_PeriodontitisVsHealthy_byCelltype.csv",     "DE_HvsP_CT",             "DE",          "DE Periodontitis vs Healthy per celltype (Step8).",
  # --- immunosenescenza ---
  "Immunosenescence_LME_v6.csv",                  "Immunosenescence_LME",   "Senescence",  "Modelli misti (LME) sui module score di senescenza (Step4).",
  # --- figure-derived (Step8) ---
  "Fig1F_globalP_bySubtype.csv",                  "Fig1F_globalP",          "Figures",     "p globali traiettorie immuno-aging per subtype (Step8).",
  "Fig2A_geni_firma_sesso.csv",                   "Fig2A_sex_signature",    "Figures",     "Geni firma sesso Fig2A (se esportato).",
  "Fig2B_geni_HvsP.csv",                          "Fig2B_disease_genes",    "Figures",     "Geni Fig2B (se esportato)."
)

# ==============================================================================
# 2) LETTURA
# ==============================================================================
message("== Lettura output progetto ==")
loaded <- list()
for (i in seq_len(nrow(manifest))) {
  df <- safe_csv(manifest$file[i])
  # [V8-7] una tabella con la sola intestazione (es. il modello con l'eta', disattivato nella v8) viene letta con
  #        colonne di tipo testo e faceva fallire l'unione con le altre: le tabelle vuote non vengono caricate
  if (!is.null(df) && nrow(df) == 0) { message("      (vuoto: non caricato) ", manifest$file[i]); df <- NULL }
  if (!is.null(df)) loaded[[manifest$sheet[i]]] <- df
}

# [V8-7] Risultati a livello di DONATORE (script 05 e 09), test di abbondanza aggiustati per lotto, controlli di
#        qualita' della v8. Sono i risultati di riferimento: i fogli MAST trattano le cellule come repliche.
donor_manifest <- tribble(
  ~file,                                                                   ~sheet,                    ~descr,
  "Step0_QC_v8/Step0_DuplicateSamples_v8.csv",                             "QC_Duplicate_samples",    "Campioni identici fra GSE174609 e GSE244515 (stessi codici a barre e conteggi).",
  "Step0_QC_v8/Step0_SexCheck_perSample_v8.csv",                           "QC_Sex_check",            "Sesso dichiarato contro XIST e geni Y, per campione.",
  "Step0_QC_v8/Step0_QC_perSample_v8.csv",                                 "QC_per_sample",           "Cellule prima/dopo il QC, geni, UMI e % mitocondriale per campione.",
  "Propeller_Sex_Healthy_CohortAdj_v7.csv",                                "Prop_Healthy_BatchAdj",   "Abbondanza F vs M nei sani, aggiustata per lotto.",
  "Propeller_Sex_Periodontitis_CohortAdj_v7.csv",                          "Prop_Perio_BatchAdj",     "Abbondanza F vs M nella parodontite, aggiustata per lotto.",
  "Step9_Pseudobulk_v8/Check_SexDEG_counts_PB_v8.csv",                     "DON_FvsM_counts",         "Donatore: n. geni F vs M per tipo cellulare e condizione.",
  "Step9_Pseudobulk_v8/Check_Autosomal_vs_background_PB_v8.csv",           "DON_FvsM_chromosomes",    "Donatore: quota autosomica / X / Y dei geni F vs M, contro l'atteso.",
  "Step9_Pseudobulk_v8/MainResult_WithinSex_DEGcounts_PB_v8.csv",          "DON_WithinSex_counts",    "Donatore: n. geni parodontite vs sani entro sesso (tutti, senza diabetici, un lotto).",
  "Step9_Pseudobulk_v8/Check_Interaction_SexByCondition_counts_PB_v8.csv", "DON_Interaction_counts",  "Donatore: interazione sesso x condizione per tipo cellulare.",
  "Step9_Pseudobulk_v8/Check_WithinSex_DiabetesSeparated_counts_PB_v8.csv","DON_Diabetes_counts",     "Donatore: sani vs parodontite senza diabete e con diabete, entro sesso.",
  "Step9_Pseudobulk_v8/Check_Concordance_MAST_vs_PB_WithinSex_v8.csv",     "DON_Concord_WithinSex",   "Concordanza MAST vs donatore (entro sesso).",
  "Step9_Pseudobulk_v8/Check_Concordance_MAST_vs_PB_FvsM_v8.csv",          "DON_Concord_FvsM",        "Concordanza MAST vs donatore (F vs M).",
  "Step10_PCA_v8/PCA_centroid_distance_tests_v8.csv",                      "DON_PCA_tests",           "PCA per donatore: distanza F-M nei sani e nella parodontite, test per permutazione.",
  "CellChat_Exclusivity_Stability_v7.csv",                                 "CellChat_stability",      "Stabilita' delle vie CellChat 'esclusive' di un sesso (10 ripetizioni).",
  "Overview_DonorLevel_v8/A_Donor_table_v8.csv",                           "OVW_Donor_table",         "Quadro: una riga per donatore (eta', lotto, punteggio tecnico, emoglobina).",
  "Overview_DonorLevel_v8/B_Variance_drivers_v8.csv",                      "OVW_Variance_drivers",    "Quadro: quota di variabilita' associata a lotto, stato tecnico, eta', sesso, condizione, diabete.",
  "Overview_DonorLevel_v8/C_Composition_models_v8.csv",                    "OVW_Composition_models",  "Quadro: proporzioni cellulari, test su sesso, condizione, interazione, eta' (3 modelli).",
  "Overview_DonorLevel_v8/D_DE_robustness_counts_v8.csv",                  "OVW_DE_with_age",         "Quadro: n. geni per contrasto con e senza eta' e stato tecnico nel modello.",
  "Overview_DonorLevel_v8/D_DE_sex_genes_AgeAdjusted_v8.csv",              "OVW_Sex_genes_ageAdj",    "Quadro: geni F vs M con il cromosoma (modello lotto + eta').",
  "Overview_DonorLevel_v8/E_GeneSets_inflammation_v8.csv",                 "OVW_GeneSets",            "Quadro: gruppi di geni infiammatori (e Hallmark se disponibile)."
)
donor_loaded <- list()
for (i in seq_len(nrow(donor_manifest))) {
  df <- safe_csv(donor_manifest$file[i])
  if (!is.null(df) && nrow(df) > 0) donor_loaded[[donor_manifest$sheet[i]]] <- df
}
# tabelle DE complete a livello di donatore (tutti i file PB_DE_*.csv prodotti dallo script 05)
pb_de_files <- list.files(file.path(OUT_DIR, "Step9_Pseudobulk_v8"), pattern = "^PB_DE_.*\\.csv$", full.names = TRUE)
pb_de <- list()
for (f in pb_de_files) {
  d <- tryCatch(suppressMessages(readr::read_csv(f, show_col_types = FALSE)), error = function(e) NULL)
  if (is.null(d) || nrow(d) == 0) next
  nm <- substr(gsub("_v8$", "", gsub("^PB_DE_", "DON_DE_", tools::file_path_sans_ext(basename(f)))), 1, 31)
  pb_de[[make.unique(c(names(pb_de), nm), sep = "")[length(pb_de) + 1]]] <- d
  message("  ok  ", basename(f))
}

# Propeller subcluster (Step8: pattern Propeller_*_Sex / _Perio_Sex) uniti
prop_sub_files <- list.files(c(OUT_DIR, SFIG_DIR), pattern="^Propeller_(CD4|CD8|NK|Mono|B|DC)_.*\\.csv$", full.names=TRUE)
prop_sub <- if (length(prop_sub_files)) map_dfr(prop_sub_files, function(f){
  d<-suppressMessages(read_csv(f,show_col_types=FALSE)); d$Source<-gsub("\\.csv$","",basename(f)); d }) else NULL

# Venn (Step8) -> long
venn_files <- list.files(OUT_DIR, pattern="^Venn_.*_top15\\.txt$", full.names=TRUE)
venn_long <- if (length(venn_files)) map_dfr(venn_files, function(f){
  set<-gsub("^Venn_|_top15\\.txt$","",basename(f)); g<-readLines(f,warn=FALSE); g<-g[nzchar(g)]
  if(length(g)) tibble(Set=set, Gene=g) else NULL }) else NULL

# CellChat pathway esclusivi (Step8) -> tidy
excl_lines <- safe_lines("Fig4_SexExclusive_Pathways.txt")
cellchat_excl <- if (!is.null(excl_lines)) {
  cur<-NA; rows<-list()
  for (ln in excl_lines) { h<-str_match(ln,"^==\\s*(.+?)\\s*==$")[,2]
  if(!is.na(h)){cur<-h;next}
  if(nzchar(ln)&&!is.na(cur)) rows[[length(rows)+1]]<-tibble(
    Condition=if(grepl("Healthy",cur))"Healthy" else "Periodontitis",
    Exclusivity=if(grepl("solo F",cur))"F-exclusive" else "M-exclusive", Pathway=ln) }
  if(length(rows)) bind_rows(rows) else NULL } else NULL

# DisGeNET (Step7) -> long
dis_files <- list.files(OUT_DIR, pattern="^DisGeNET_GeneList_.*\\.txt$", full.names=TRUE)
disgenet <- if (length(dis_files)) map_dfr(dis_files, function(f){
  grp<-gsub("^DisGeNET_GeneList_|\\.txt$","",basename(f)); g<-readLines(f,warn=FALSE); g<-g[nzchar(g)]
  if(length(g)) tibble(Group=grp, Gene=g) else NULL }) else NULL

# ==============================================================================
# 3) SINTESI DERIVATE (auto-calcolate)
# ==============================================================================
# 3.1 DE counts per celltype (per ogni tabella DE presente)
de_count_tbl <- function(df, label, by=NULL) {
  if (is.null(df)) return(NULL); fc<-pick(df,FDR_CANDS); if(is.na(fc)||!"gene"%in%names(df)) return(NULL)
  grp <- intersect(c("celltype","Condition","Sex", by), names(df))
  s <- df |> filter(.data[[fc]] < FDR_THR)
  if (length(grp)==0) return(tibble(Table=label, group="(all)", N_DEG=n_distinct(s$gene)))
  s |> group_by(across(all_of(grp))) |> summarise(N_DEG=n_distinct(gene), .groups="drop") |> mutate(Table=label) |>
    relocate(Table)
}
de_counts <- bind_rows(
  de_count_tbl(loaded$DE_SexEffect_MAST,  "DE_F-vs-M (Step4 MAST)"),
  de_count_tbl(loaded$DE_FvsM_CT_Group,   "DE_F-vs-M x cond (Step8)"),
  de_count_tbl(loaded$DE_HvsP_CT,         "DE_Perio-vs-Healthy (Step8)"),
  de_count_tbl(loaded$DE_WithinSex_PDvsH, "DE_within-sex Perio-vs-H (Step4)")
)

# 3.2 Interazione pseudobulk: geni significativi (FDR<0.05) nei 3 modelli
inter_sig <- function(df, model){ if(is.null(df))return(NULL); fc<-pick(df,FDR_CANDS); if(is.na(fc))return(NULL)
df |> filter(.data[[fc]]<FDR_THR) |> mutate(Model=model) |> relocate(Model) }
interaction_sig <- bind_rows(
  inter_sig(loaded$PB_Interaction_Full,   "Full"),
  inter_sig(loaded$PB_Interaction_NoDM,   "NoDM"),
  inter_sig(loaded$PB_Interaction_CohortA,"CohortA_Age"))

# 3.3 Propeller significativi (tutti i contrasti + subcluster)
prop_all <- bind_rows(loaded$Prop_Sex_Healthy, loaded$Prop_Sex_Perio_Full, loaded$Prop_Sex_Perio_NoDM,
                      loaded$Prop_All_Contrasts, prop_sub)
prop_sig <- if (!is.null(prop_all) && nrow(prop_all)) { fc<-pick(prop_all,c("FDR",PVAL_CANDS))
if(!is.na(fc)) prop_all |> filter(.data[[fc]]<FDR_THR) else NULL } else NULL

# 3.4 LME significativi
lme_sig <- if (!is.null(loaded$Immunosenescence_LME)) { d<-loaded$Immunosenescence_LME; fc<-pick(d,c(PVAL_CANDS,FDR_CANDS))
if(!is.na(fc)) d |> filter(.data[[fc]]<FDR_THR) else NULL } else NULL

# 3.5 OVERVIEW auto-calcolato -------------------------------------------------
donors <- loaded$Donors_TransAge
ov <- list()
add_ov <- function(k,v) ov[[length(ov)+1]] <<- tibble(Metric=k, Value=as.character(v))
if (!is.null(donors) && all(c("Condition","Sex") %in% names(donors))) {
  tab <- donors |> count(Condition, Sex)
  add_ov("Donatori totali", nrow(donors))
  for (r in seq_len(nrow(tab))) add_ov(paste0("Donatori ", tab$Condition[r], " ", tab$Sex[r]), tab$n[r])
}
add_ov("DEG F-vs-M (MAST, livello cellula: NON citare; vedi fogli DON_)", n_sig(loaded$DE_SexEffect_MAST))
add_ov("DEG Perio-vs-Healthy (MAST, livello cellula: NON citare)", n_sig(loaded$DE_HvsP_CT))
if (!is.null(loaded$DE_WithinSex_PDvsH)) { d<-loaded$DE_WithinSex_PDvsH; fc<-pick(d,FDR_CANDS)
if(!is.na(fc)&&"Sex"%in%names(d)) for (sx in unique(d$Sex))
  add_ov(paste0("DEG within-sex Perio-vs-H, MAST livello cellula (",sx,")"), d|>filter(Sex==sx, .data[[fc]]<FDR_THR)|>summarise(n=n_distinct(gene))|>pull(n)) }
add_ov("Geni interazione SexxCond FDR<0.05 (Full)",    n_sig(loaded$PB_Interaction_Full))
add_ov("Geni interazione SexxCond FDR<0.05 (NoDM)",    n_sig(loaded$PB_Interaction_NoDM))
add_ov("Geni interazione SexxCond FDR<0.05 (CohortA)", n_sig(loaded$PB_Interaction_CohortA))
add_ov("Subtype con abbondanza sesso-diff. FDR<0.05 (Propeller)", if(!is.null(prop_sig)) nrow(prop_sig) else 0)
add_ov("Firme immunosenescenza significative (LME)", if(!is.null(lme_sig)) nrow(lme_sig) else 0)
if (!is.null(cellchat_excl)) { t<-cellchat_excl |> count(Condition, Exclusivity)
for (r in seq_len(nrow(t))) add_ov(paste0("CellChat pathway esclusivi ",t$Condition[r]," ",t$Exclusivity[r]), t$n[r]) }
overview <- bind_rows(ov)

# ==============================================================================
# 4) WORKBOOK
# ==============================================================================
message("== Costruzione Excel ==")
wb <- createWorkbook()
hdr <- createStyle(textDecoration="bold", fgFill="#2D6A4F", fontColour="white", halign="center",
                   border="TopBottomLeftRight", borderColour="#1B4332")
idxh<- createStyle(textDecoration="bold", fgFill="#1F78B4", fontColour="white", halign="left")
wrp <- createStyle(wrapText=TRUE, valign="top")
index_rows <- tibble(Foglio=character(), Gruppo=character(), Contenuto=character(), N_righe=integer())

add_sheet <- function(name, df, group, descr) {
  if (is.null(df) || nrow(df)==0) { index_rows <<- add_row(index_rows, Foglio=name, Gruppo=group,
                                                           Contenuto=paste0("(assente/vuoto) ",descr), N_righe=0L); return(invisible()) }
  df <- as.data.frame(df)
  num <- names(df)[sapply(df,is.numeric)]
  for (cc in num) if (!grepl("p_val|pval|FDR|padj|adjust|q\\.val|P\\.Value|Pr", cc, ignore.case=TRUE)) df[[cc]] <- round(df[[cc]],4)
  addWorksheet(wb, name); writeData(wb, name, df, headerStyle=hdr, withFilter=TRUE)
  freezePane(wb, name, firstActiveRow=2); setColWidths(wb, name, seq_len(ncol(df)), "auto")
  lc<-pick(df,LFC_CANDS); if(!is.na(lc)) conditionalFormatting(wb,name,cols=which(names(df)==lc),rows=2:(nrow(df)+1),
                                                               style=c("#3B4CC0","#FFFFFF","#B40426"), type="colourScale")
  fc<-pick(df,FDR_CANDS); if(!is.na(fc)) conditionalFormatting(wb,name,cols=which(names(df)==fc),rows=2:(nrow(df)+1),
                                                               rule="<0.05", style=createStyle(bgFill="#C7EAD4"))
  index_rows <<- add_row(index_rows, Foglio=name, Gruppo=group, Contenuto=descr, N_righe=nrow(df))
}

# --- fogli derivati (in alto) ---
add_sheet("DE_counts_summary", de_counts, "Summary", "Conteggio DEG (FDR<0.05) per tabella x celltype/condizione/sesso.")
add_sheet("Interaction_significant", interaction_sig, "Summary", "Geni con interazione Sesso x Condizione FDR<0.05 (3 modelli pseudobulk).")
add_sheet("Propeller_significant", prop_sig, "Summary", "Contrasti di abbondanza significativi (FDR<0.05), tutti i test.")
add_sheet("LME_significant", lme_sig, "Summary", "Firme di immunosenescenza significative (LME).")
add_sheet("CellChat_exclusive", cellchat_excl, "Summary", "Pathway CellChat presenti in un solo sesso, per condizione.")
add_sheet("Venn_genes_long", venn_long, "Summary", "Geni top-15 dei Venn (F/M x H/P), formato lungo.")
add_sheet("DisGeNET_genes", disgenet, "Summary", "Liste geni DisGeNET (Step7), per gruppo.")

# --- [V8-7] fogli a livello di donatore e controlli di qualita' v8 ---
for (i in seq_len(nrow(donor_manifest))) if (!is.null(donor_loaded[[donor_manifest$sheet[i]]]))
  add_sheet(donor_manifest$sheet[i], donor_loaded[[donor_manifest$sheet[i]]], "Donor-level", donor_manifest$descr[i])
for (nm in names(pb_de)) add_sheet(nm, pb_de[[nm]], "Donor-level", "Tabella DE completa a livello di donatore (script 05).")

# --- fogli grezzi (dal manifest) ---
for (i in seq_len(nrow(manifest))) if (!is.null(loaded[[manifest$sheet[i]]]))
  add_sheet(manifest$sheet[i], loaded[[manifest$sheet[i]]], manifest$group[i], manifest$descr[i])
if (!is.null(prop_sub)) add_sheet("Propeller_subclusters", prop_sub, "Abundance", "Propeller sui subcluster (Step8).")

# --- INDICE + OVERVIEW (in testa) ---
addWorksheet(wb, "OVERVIEW")
writeData(wb, "OVERVIEW", tibble(` `=c("PBMC — Sexual Dimorphism in Periodontitis",
                                       paste0("Consolidamento MASTER (Step4-8) — ", format(Sys.Date())),
                                       "Confronti chiave: Healthy vs Periodontitis  E  F vs M",
                                       "Segno log2FC: 'F vs M'>0 = up in F ; 'Perio vs H'>0 = up in periodontite","")),
          startRow=1, colNames=FALSE)
addStyle(wb, "OVERVIEW", createStyle(textDecoration="bold", fontSize=13), rows=1, cols=1)
writeData(wb, "OVERVIEW", overview, startRow=7, headerStyle=idxh)
setColWidths(wb, "OVERVIEW", 1:2, c(56,18)); freezePane(wb, "OVERVIEW", firstActiveRow=8)

addWorksheet(wb, "INDICE")
writeData(wb, "INDICE", index_rows, headerStyle=idxh)
setColWidths(wb, "INDICE", 1:4, c(26,14,90,10))
addStyle(wb, "INDICE", wrp, rows=2:(nrow(index_rows)+1), cols=3, gridExpand=TRUE)
freezePane(wb, "INDICE", firstActiveRow=2)

# ordina: OVERVIEW, INDICE, poi il resto
ns <- names(wb); front <- c(which(ns=="OVERVIEW"), which(ns=="INDICE"))
worksheetOrder(wb) <- c(front, setdiff(seq_along(ns), front))

saveWorkbook(wb, XLSX_OUT, overwrite=TRUE)
message("\nSalvato:\n  ", XLSX_OUT)
message("Fogli: ", paste(names(wb), collapse=", "))
message("\nNOTA: GSEA (Hallmarks/GO) di Step4 NON e' salvata su CSV -> non inclusa.")
message("      Per includerla, aggiungi in Step4 dopo la Sez.8/10:")
message('        write_csv(df_gsea, file.path(OUT_DIR,"GSEA_Hallmarks_Interaction.csv"))')
message('        write_csv(bind_rows(lapply(gsea_ct, as.data.frame)), file.path(OUT_DIR,"GSEA_byCelltype.csv"))')
message("      e rilancia questo consolidator (le riga corrispondenti sono gia' predisposte sotto).")

# Predisposizione (commentata) per GSEA quando la esporterai da Step4:
# add_sheet("GSEA_Hallmarks_Interaction", safe_csv("GSEA_Hallmarks_Interaction.csv"), "Enrichment", "GSEA Hallmarks interazione (Step4).")
# add_sheet("GSEA_byCelltype",           safe_csv("GSEA_byCelltype.csv"),           "Enrichment", "GSEA GO per tipo cellulare (Step4).")