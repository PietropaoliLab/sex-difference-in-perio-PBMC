# ==============================================================================
# STEP 0 — IMPORT GEO, NOMI DEI GENI UNIFICATI, MERGE, QC, EXPORT PER scVI      v8
# PBMC scRNA-seq: Sexual Dimorphism in Periodontitis
# ==============================================================================
#
# PERCHE' ESISTE LA v8 (15 nov 2026)
#   Nella versione precedente i geni delle due coorti avevano nomi diversi:
#     - PRJNA1023400 (file matrix/features/barcodes): la riga
#           rownames(mat) <- make.unique(features[, 1])
#       usava la PRIMA colonna di features.tsv, che contiene gli ID Ensembl;
#     - PRJNA730788 (file count_matrix.csv): simboli genici (annotazione piu' vecchia).
#   Dopo il merge le due coorti non avevano geni in comune. Step4 convertiva poi gli ID
#   Ensembl in simboli e, per i nomi duplicati, teneva solo la riga con il totale piu' alto:
#   i conteggi di PRJNA730788 venivano scartati per tutti i geni condivisi. scVI era stato
#   eseguito prima, su due coorti senza geni in comune.
#
# COSA FA
#   1. Legge ogni campione usando i SIMBOLI genici (per i file features.tsv: la colonna dei
#      simboli; se il file contiene solo ID Ensembl li converte).
#   2. Riporta i simboli vecchi al simbolo ufficiale corrente (es. H3F3A -> H3-3A,
#      SEPT7 -> SEPTIN7), con la stessa regola per le due coorti, e SOMMA le righe che
#      finiscono sullo stesso simbolo (prima si teneva una riga sola).
#   3. Controlla il sesso di ogni campione dall'espressione (XIST e geni del cromosoma Y)
#      e lo confronta con il sesso riportato nei metadati.
#   4. Tiene i geni presenti in tutti i campioni e rilevati in ENTRAMBI i lotti tecnici, unisce i
#      campioni, applica il QC (stesse soglie di prima) e si ferma se i geni attesi non ci sono.
#   5. Salva l'oggetto e scrive i file di input per scVI (ex Step1).
#
# AGGIORNAMENTO (15 nov 2026, dopo la prima esecuzione sui dati reali)
#   a) Gli 8 campioni di GSE174609 / PRJNA730788 (GSM5320459-466) NON sono donatori diversi: sono gli
#      stessi campioni depositati di nuovo in GSE244515 / PRJNA1023400 (stesso numero di cellule, stessi
#      valori di XIST e dei geni Y, stesso sesso nei metadati):
#        Ctrl1-4 = GSM7818495-498 ; Pre1 = GSM7818506 ; Pre2 = GSM7818508 ; Pre3 = GSM7818507 ; Pre4 = GSM7818509
#      I donatori unici sono quindi 27, non 35. Lo script confronta i codici a barre delle cellule di tutti
#      i campioni e si FERMA se trova due campioni identici entrambi inclusi.
#   b) Dentro GSE244515 i campioni sono stati allineati con due annotazioni diverse (circa 33.500 e
#      36.600 geni). Questo definisce due lotti tecnici (colonna "Batch"), che sostituiscono la coorte
#      come covariata tecnica in scVI e nei modelli. Restano solo i geni presenti in TUTTI i campioni.
#
# NON FA PIU': Harmony (era l'alternativa a scVI; resta disponibile in Step3b).
#
# INPUT  : cartella con le matrici GEO (DATA_DIR) + 01_Metadata/sample_sheet.xlsx
# OUTPUT : 03_Data_objects/1_merge_QC/PBMC_cleaned_v8.rds
#          03_Data_objects/3_scVI/scVI_input_v8/ (matrix.mtx, features.csv, barcodes.csv, metadata.csv)
#          04_Results_v8/Step0_QC_v8/ (tabelle di controllo)
# DOPO   : Step2_scVI_integration_v8.py (Terminale, ambiente env_scvi)
# ==============================================================================

# ------------------------------- CONFIGURAZIONE -------------------------------
BASE      <- Sys.getenv("PBMC_BASE", ".")
DATA_DIR  <- Sys.getenv("PBMC_DATA_DIR", "data/GSE244515_RAW/")
META_PATH <- file.path(BASE, "01_Metadata", "sample_sheet.xlsx")
OBJ_DIR   <- file.path(BASE, "03_Data_objects", "1_merge_QC")
SCVI_DIR  <- file.path(BASE, "03_Data_objects", "3_scVI", "scVI_input_v8")
QC_DIR    <- file.path(BASE, "04_Results_v8", "Step0_QC_v8")

# Campioni esclusi. Nell'analisi del 15/11 questi due campioni di PRJNA1023400 avevano un sesso
# da espressione incoerente con i metadati:
#   GSM7818507  etichettato M: nessun gene Y, XIST alto (profilo femminile)
#   GSM7818508  etichettato F: geni Y e XIST entrambi alti in tutti i tipi cellulari
# Su GEO entrambi sono "patient with PD without DM": la diagnosi e' coerente con i metadati; il
# problema riguarda SOLO il sesso. Scelta per questi due campioni (SEX_POLICY, oppure da Terminale
# con la variabile PBMC_SEX_POLICY):
#   "507F_508M"    -> [default, 17/11/2026] ENTRAMBI inclusi: GSM7818507 = F (XIST alto, Y assente),
#                     GSM7818508 = M (geni Y presenti). CONFERMATO da H. Lee il 17/11/2026: PD2 e' femmina e PD3
#                     maschio, le etichette su GEO erano sbagliate. Parodontite 5F/11M, 27 donatori
#   "507_F"        -> GSM7818507 incluso come F, GSM7818508 escluso
#   "escludi_both" -> entrambi esclusi (analisi del 16/11: parodontite 4F/10M)
# In piu' sono esclusi gli 8 campioni di GSE174609, che sono copie di campioni di GSE244515 (vedi sopra).
SEX_POLICY <- Sys.getenv("PBMC_SEX_POLICY", "507F_508M")
if (!SEX_POLICY %in% c("507F_508M", "507_F", "escludi_both")) stop("PBMC_SEX_POLICY non valido: ", SEX_POLICY)
SEX_OVERRIDE <- switch(SEX_POLICY, "507F_508M" = c(GSM7818507 = "F", GSM7818508 = "M"),
                       "507_F" = c(GSM7818507 = "F"), "escludi_both" = character(0))
EXCLUDE_SAMPLES <- c(switch(SEX_POLICY, "507F_508M" = character(0), "507_F" = "GSM7818508",
                            "escludi_both" = c("GSM7818507", "GSM7818508")),
                     paste0("GSM53204", 59:66))
message("Scelta sui campioni con sesso incoerente: ", SEX_POLICY)
if (exists("EXCLUDE_SAMPLES_TEST")) EXCLUDE_SAMPLES <- EXCLUDE_SAMPLES_TEST     # solo nei test automatici

MIN_CELLS_PER_BATCH <- 10       # un gene resta se e' rilevato in almeno 10 cellule di OGNI lotto tecnico
QC_MIN_FEATURES <- 200          # soglie QC: identiche alla versione precedente
QC_MAX_FEATURES <- 4000
QC_MAX_MT       <- 15
MIN_SHARED_GENES <- 10000       # lo script si ferma se i lotti condividono meno geni di cosi'
GLOBAL_SEED <- 2024

suppressPackageStartupMessages({
  if (requireNamespace("Seurat", quietly = TRUE)) library(Seurat) else library(SeuratObject)
  library(Matrix); library(dplyr); library(readxl)
})
set.seed(GLOBAL_SEED)
for (d in c(OBJ_DIR, SCVI_DIR, QC_DIR)) dir.create(path.expand(d), showWarnings = FALSE, recursive = TRUE)
OBJ_DIR <- path.expand(OBJ_DIR); SCVI_DIR <- path.expand(SCVI_DIR); QC_DIR <- path.expand(QC_DIR)
if (!dir.exists(DATA_DIR)) stop("Cartella delle matrici GEO non trovata: ", DATA_DIR,
                                "\n  Impostare DATA_DIR (o la variabile d'ambiente PBMC_DATA_DIR) sulla cartella giusta.")

Y_GENES <- c("RPS4Y1", "DDX3Y", "UTY", "KDM5D", "EIF1AY", "ZFY", "USP9Y", "TMSB4Y")
ANCHOR_GENES <- c("MALAT1", "B2M", "ACTB", "PTPRC", "CD3E", "LYZ", "MT-CO1")   # devono esserci in entrambe le coorti

# ------------------------------- 1. METADATI ----------------------------------
metadata <- read_excel(path.expand(META_PATH)) |> as.data.frame()
need <- c("Geo_accession", "Sex", "Condition", "BioProject")
if (!all(need %in% colnames(metadata))) stop("Colonne mancanti nei metadati: ", paste(setdiff(need, colnames(metadata)), collapse = ", "))
if (!"Disease" %in% colnames(metadata)) metadata$Disease <- NA_character_
metadata <- metadata |>
  mutate(Condition = gsub("healthy", "Healthy", Condition),
         Disease   = ifelse(is.na(Disease) | Disease == "", "None", Disease),
         Cohort    = BioProject)
if (anyDuplicated(metadata$Geo_accession)) stop("Geo_accession duplicati nei metadati")
# [V8-9] eta' dei donatori da Metadata_campioni_v8.csv (file clinico di Lee), se presente
META_V8 <- file.path(dirname(path.expand(META_PATH)), "Metadata_campioni_v8.csv")
metadata$Age <- NA_real_
if (file.exists(META_V8)) { m8 <- read.csv(META_V8); metadata$Age <- m8$Age[match(metadata$Geo_accession, m8$Geo_accession)]
  message("Eta' letta da Metadata_campioni_v8.csv per ", sum(!is.na(metadata$Age)), " campioni")
} else message("ATTENZIONE: Metadata_campioni_v8.csv non trovato: la colonna Age restera' vuota")
excl_found <- intersect(EXCLUDE_SAMPLES, metadata$Geo_accession)
if (length(excl_found)) message("Campioni ESCLUSI (vedi EXCLUDE_SAMPLES): ", paste(excl_found, collapse = ", "))
message("Campioni nei metadati: ", nrow(metadata), " | coorti: ", paste(unique(metadata$Cohort), collapse = ", "))

# ------------------- 2. NOMI DEI GENI: simbolo ufficiale corrente -------------
# Regola unica per le due coorti: se il nome e' gia' un simbolo ufficiale resta com'e'; se e' un
# nome precedente o un alias di un gene, prende il simbolo ufficiale; altrimenti resta com'e'
# (e verra' tenuto solo se presente in entrambe le coorti).
.official_cache <- character(0)                                           # ogni nome viene cercato una volta sola
to_official <- function(x) {
  u <- setdiff(unique(x), names(.official_cache))
  if (length(u)) {
    off <- if (exists("ALIAS_FUN_TEST")) ALIAS_FUN_TEST(u) else {        # ALIAS_FUN_TEST: solo nei test automatici
      if (!requireNamespace("limma", quietly = TRUE) || !requireNamespace("org.Hs.eg.db", quietly = TRUE))
        stop("Servono i pacchetti limma e org.Hs.eg.db per unificare i nomi dei geni")
      limma::alias2SymbolTable(u, species = "Hs")
    }
    off[is.na(off)] <- u[is.na(off)]
    .official_cache <<- c(.official_cache, setNames(off, u))
  }
  .official_cache[unique(x)]
}
ens_to_symbol <- function(ids) {
  k <- sub("\\..*$", "", ids)
  m <- suppressMessages(AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db, keys = unique(k), keytype = "ENSEMBL",
                                              column = "SYMBOL", multiVals = "first"))
  s <- unname(m[k]); s[is.na(s)] <- ids[is.na(s)]; s
}
# somma le righe con lo stesso nome (non ne scarta nessuna)
collapse_rows <- function(mat, new_names) {
  if (!anyDuplicated(new_names)) { rownames(mat) <- new_names; return(mat) }
  f <- factor(new_names, levels = unique(new_names))
  out <- Matrix::fac2sparse(f) %*% mat
  rownames(out) <- levels(f); colnames(out) <- colnames(mat)
  as(out, "CsparseMatrix")
}

# ------------------------------- 3. LETTURA -----------------------------------
find1 <- function(gsm, suffix) list.files(DATA_DIR, pattern = paste0("^", gsm, ".*", suffix, "$"), full.names = TRUE)
rename_log <- list()
read_geo_sample <- function(i) {
  gsm <- metadata$Geo_accession[i]
  mtx_file <- find1(gsm, "matrix.mtx.gz"); bar_file <- find1(gsm, "barcodes.tsv.gz")
  feat_file <- c(find1(gsm, "features.tsv.gz"), find1(gsm, "genes.tsv.gz"))
  if (length(mtx_file) == 1 && length(bar_file) == 1 && length(feat_file) == 1) {
    mat      <- readMM(gzfile(mtx_file))
    barcodes <- read.delim(gzfile(bar_file),  header = FALSE, stringsAsFactors = FALSE)
    features <- read.delim(gzfile(feat_file), header = FALSE, stringsAsFactors = FALSE)
    if (nrow(features) != nrow(mat)) stop(gsm, ": features e matrice hanno un numero di righe diverso")
    # colonna dei simboli = la prima colonna che NON e' fatta di ID Ensembl
    is_ens  <- vapply(features, function(col) mean(grepl("^ENSG[0-9]", col)) > 0.5, logical(1))
    sym_col <- which(!is_ens & vapply(features, is.character, logical(1)))[1]
    raw_names <- if (!is.na(sym_col)) features[[sym_col]] else ens_to_symbol(features[[1]])
    fmt <- if (!is.na(sym_col)) "mtx (simboli da features.tsv)" else "mtx (solo ID Ensembl, convertiti)"
    colnames(mat) <- barcodes[[1]]
    mat <- as(mat, "CsparseMatrix")
  } else {
    csv_file <- find1(gsm, "count_matrix.csv.gz")
    if (length(csv_file) != 1) stop("Nessun file valido per ", gsm, " in ", DATA_DIR)
    df  <- read.csv(gzfile(csv_file), row.names = 1, check.names = FALSE)
    mat <- as(as.matrix(df), "CsparseMatrix"); rm(df)
    raw_names <- rownames(mat); fmt <- "csv (simboli)"
    # simboli ripetuti resi unici con un suffisso (es. "TBCE" e "TBCE.1"): tornano al nome base, cosi' le
    # due righe vengono sommate come nell'altra coorte. Vale solo se il nome base esiste nello stesso file.
    base_nm <- sub("\\.[0-9]+$", "", raw_names)
    sfx <- raw_names != base_nm & base_nm %in% raw_names
    raw_names[sfx] <- base_nm[sfx]
  }
  if (any(mat@x != round(mat@x))) stop(gsm, ": la matrice non contiene conteggi interi")
  map <- to_official(raw_names)
  new_names <- unname(map[raw_names])
  rename_log[[gsm]] <<- data.frame(SampleID = gsm, n_genes_in_file = length(raw_names),
                                   n_ensembl_like = sum(grepl("^ENSG[0-9]", new_names)),
                                   n_renamed_to_official = sum(new_names != raw_names),
                                   n_rows_summed = sum(duplicated(new_names)), format = fmt)
  ren <- unique(data.frame(name_in_file = raw_names, official_symbol = new_names)[new_names != raw_names, ])
  mat <- Matrix::drop0(collapse_rows(mat, new_names))
  bc  <- colnames(mat)
  colnames(mat) <- paste0(gsm, "_", bc)
  message(sprintf("  %-12s %-34s cellule %6d | geni %5d | rinominati %4d | righe sommate %4d",
                  gsm, fmt, ncol(mat), nrow(mat), nrow(ren), sum(duplicated(new_names))))
  list(mat = mat, renamed = ren, barcodes = bc, n_genes_file = length(raw_names), total_counts = sum(mat))
}
keep_idx <- which(!metadata$Geo_accession %in% EXCLUDE_SAMPLES)
all_idx  <- seq_len(nrow(metadata))
message("\nLettura dei campioni (anche quelli esclusi vengono letti, solo per il controllo del sesso):")
read_warn <- character(0)
samples <- withCallingHandlers(lapply(all_idx, read_geo_sample),
                               warning = function(w) { read_warn <<- c(read_warn, conditionMessage(w)); invokeRestart("muffleWarning") })
names(samples) <- metadata$Geo_accession
if (length(read_warn)) { message("Avvisi durante la lettura (", length(read_warn), "), messaggi distinti:")
  for (w in unique(read_warn)) message("  - ", substr(w, 1, 200)) }

# ---------------- 3b. CAMPIONI DUPLICATI (stesse cellule in due campioni) -----
bc_key <- vapply(samples, function(z) paste(length(z$barcodes), paste(head(sort(z$barcodes), 50), collapse = ""),
                                            paste(tail(sort(z$barcodes), 50), collapse = "")), "")
dup_tbl <- bind_rows(lapply(split(names(samples), bc_key), function(ids) {
  if (length(ids) < 2) return(NULL)
  cmb <- t(combn(ids, 2))
  bind_rows(lapply(seq_len(nrow(cmb)), function(r) { a <- cmb[r, 1]; b <- cmb[r, 2]
    data.frame(sample_1 = a, sample_2 = b, n_cells = length(samples[[a]]$barcodes),
               identical_barcodes = setequal(samples[[a]]$barcodes, samples[[b]]$barcodes),
               total_counts_1 = samples[[a]]$total_counts, total_counts_2 = samples[[b]]$total_counts,
               excluded_1 = a %in% EXCLUDE_SAMPLES, excluded_2 = b %in% EXCLUDE_SAMPLES) }))
}))
if (!is.null(dup_tbl) && nrow(dup_tbl)) dup_tbl <- dup_tbl |> filter(identical_barcodes) else dup_tbl <- data.frame()
write.csv(dup_tbl, file.path(QC_DIR, "Step0_DuplicateSamples_v8.csv"), row.names = FALSE)
if (nrow(dup_tbl)) {
  message("\nCampioni con le STESSE cellule (stessi codici a barre): ", nrow(dup_tbl), " coppie")
  print(dup_tbl, row.names = FALSE)
  both_in <- dup_tbl |> filter(!excluded_1 & !excluded_2)
  if (nrow(both_in)) stop("Campioni duplicati entrambi inclusi: ", paste(both_in$sample_1, "=", both_in$sample_2, collapse = "; "),
                          "\n  Aggiungerne uno per coppia a EXCLUDE_SAMPLES. STOP.")
} else message("\nNessun campione duplicato.")
write.csv(bind_rows(rename_log), file.path(QC_DIR, "Step0_GeneNames_perSample_v8.csv"), row.names = FALSE)
write.csv(unique(bind_rows(lapply(samples, `[[`, "renamed"))), file.path(QC_DIR, "Step0_GeneNames_renamed_v8.csv"), row.names = FALSE)

# ---------------- 4. CONTROLLO DEL SESSO DALL'ESPRESSIONE ---------------------
sex_tbl <- bind_rows(lapply(all_idx, function(i) {
  m <- samples[[i]]$mat; lib <- sum(m)
  cpm <- function(g) { g <- intersect(g, rownames(m)); if (length(g)) sum(m[g, , drop = FALSE]) / lib * 1e6 else NA_real_ }
  data.frame(SampleID = metadata$Geo_accession[i], Cohort = metadata$Cohort[i], Condition = metadata$Condition[i],
             Sex_metadata = metadata$Sex[i], n_cells = ncol(m), XIST_cpm = round(cpm("XIST"), 1), Y_cpm = round(cpm(Y_GENES), 1))
})) |>
  mutate(Sex_expression = case_when(is.na(XIST_cpm) | is.na(Y_cpm) ~ "non valutabile",
                                    Y_cpm >= 50 & XIST_cpm >= 50 ~ "XIST e Y entrambi presenti",
                                    Y_cpm >= 50 ~ "M", XIST_cpm >= 50 ~ "F", TRUE ~ "non valutabile"),
         Coerente = Sex_expression == Sex_metadata,
         Escluso  = SampleID %in% EXCLUDE_SAMPLES)
write.csv(sex_tbl, file.path(QC_DIR, "Step0_SexCheck_perSample_v8.csv"), row.names = FALSE)
bad <- sex_tbl |> filter(!Coerente)
message("\nControllo del sesso: ", sum(sex_tbl$Coerente), " / ", nrow(sex_tbl), " campioni coerenti con i metadati")
if (nrow(bad)) { message("  NON coerenti:"); print(bad |> select(SampleID, Cohort, Condition, Sex_metadata, XIST_cpm, Y_cpm, Sex_expression, Escluso), row.names = FALSE) }
bad_kept <- bad |> filter(!Escluso)
if (nrow(bad_kept)) message("  ATTENZIONE: ", nrow(bad_kept), " campioni non coerenti NON sono in EXCLUDE_SAMPLES: ",
                            paste(bad_kept$SampleID, collapse = ", "), "\n  Verificarli prima di proseguire con scVI.")

# sesso corretto dove deciso in SEX_POLICY (la tabella sopra mostra le etichette originali).
# Controllo di sicurezza: F solo se Y assente e XIST presente; M solo se i geni Y sono presenti.
metadata$Sex_source <- "metadati"
for (g in names(SEX_OVERRIDE)) if (g %in% metadata$Geo_accession) {
  r <- sex_tbl[sex_tbl$SampleID == g, ]; new_sex <- SEX_OVERRIDE[[g]]
  ok <- if (new_sex == "F") r$Y_cpm < 50 & r$XIST_cpm >= 50 else r$Y_cpm >= 50
  if (!isTRUE(ok)) stop(g, ": il sesso ", new_sex, " non e' compatibile con l'espressione (XIST ", r$XIST_cpm, ", Y ", r$Y_cpm, "). STOP.")
  message("  ", g, ": sesso ", metadata$Sex[metadata$Geo_accession == g], " -> ", new_sex,
          " (XIST ", r$XIST_cpm, " CPM, Y ", r$Y_cpm, " CPM)")
  metadata$Sex[metadata$Geo_accession == g] <- new_sex; metadata$Sex_source[metadata$Geo_accession == g] <- "corretto (SEX_POLICY)"
}

# ---------------- 5. LOTTI TECNICI, GENI COMUNI, MERGE ------------------------
samples <- samples[metadata$Geo_accession[keep_idx]]
meta_k  <- metadata[keep_idx, , drop = FALSE]
# lotto tecnico = annotazione usata per l'allineamento, riconosciuta dal numero di geni nel file
ngf <- vapply(samples, function(z) z$n_genes_file, 1L)
ref_sizes <- sort(unique(ngf))
meta_k$Batch <- paste0("Batch", match(ngf, ref_sizes))
meta_k$RefGenes <- ngf
batches <- sort(unique(meta_k$Batch))
message("\nLotti tecnici (annotazione di allineamento):")
print(as.data.frame(meta_k |> group_by(Batch, RefGenes, Condition, Sex) |> summarise(donors = n(), .groups = "drop")), row.names = FALSE)
write.csv(meta_k[, intersect(c("Geo_accession", "Cohort", "Batch", "RefGenes", "Sex", "Sex_source", "Condition", "Disease"), colnames(meta_k))],
          file.path(QC_DIR, "Step0_Batch_perSample_v8.csv"), row.names = FALSE)

genes_all <- Reduce(intersect, lapply(samples, function(z) rownames(z$mat)))     # presenti in TUTTI i campioni
det <- lapply(batches, function(b) {                       # n. di cellule in cui ogni gene e' rilevato, per lotto
  acc <- setNames(numeric(length(genes_all)), genes_all)
  for (s in meta_k$Geo_accession[meta_k$Batch == b]) {
    m <- samples[[s]]$mat
    v <- setNames(tabulate(m@i + 1L, nbins = nrow(m)), rownames(m))              # cellule con conteggio > 0
    acc <- acc + v[genes_all]
  }
  acc
}); names(det) <- batches
genes_ok <- sort(Reduce(intersect, lapply(det, function(v) names(v)[v >= MIN_CELLS_PER_BATCH])))
gene_summary <- data.frame(Batch = batches, samples = as.integer(table(meta_k$Batch)[batches]),
                           genes_in_all_samples = length(genes_all),
                           genes_detected = vapply(det, function(v) sum(v >= MIN_CELLS_PER_BATCH), 1),
                           genes_shared_kept = length(genes_ok))
write.csv(gene_summary, file.path(QC_DIR, "Step0_GeneOverlap_byBatch_v8.csv"), row.names = FALSE)
message("\nGeni per lotto:"); print(gene_summary, row.names = FALSE)
if (length(genes_ok) < MIN_SHARED_GENES)
  stop("Geni comuni: solo ", length(genes_ok), " (attesi > ", MIN_SHARED_GENES, "): i nomi dei geni non sono allineati. STOP.")
miss_anchor <- setdiff(ANCHOR_GENES, genes_ok)
if (length(miss_anchor)) stop("Geni di controllo assenti dall'insieme comune: ", paste(miss_anchor, collapse = ", "), ". STOP.")

counts <- do.call(cbind, lapply(names(samples), function(s) samples[[s]]$mat[genes_ok, , drop = FALSE]))
n_cells_s <- vapply(samples, function(z) ncol(z$mat), 1L)
cell_meta <- data.frame(SampleID = rep(names(samples), n_cells_s), row.names = colnames(counts), stringsAsFactors = FALSE)
mi <- match(cell_meta$SampleID, meta_k$Geo_accession)
cell_meta$Sex <- meta_k$Sex[mi]; cell_meta$Condition <- meta_k$Condition[mi]
cell_meta$Cohort <- meta_k$Cohort[mi]; cell_meta$Batch <- meta_k$Batch[mi]; cell_meta$Disease <- meta_k$Disease[mi]
if ("Run" %in% colnames(meta_k)) cell_meta$Run <- meta_k$Run[mi]
cell_meta$Age <- meta_k$Age[mi]
rm(samples); invisible(gc())
if (anyDuplicated(colnames(counts))) stop("Nomi di cellula duplicati dopo il merge")
message("Merge: ", ncol(counts), " cellule x ", nrow(counts), " geni comuni")

# ------------------------------- 6. QC ----------------------------------------
cell_meta$nCount_RNA   <- Matrix::colSums(counts)
cell_meta$nFeature_RNA <- diff(counts@p)                       # geni con conteggio > 0 per cellula
mt <- grepl("^MT-", rownames(counts))
cell_meta$percent.mt <- Matrix::colSums(counts[mt, , drop = FALSE]) / pmax(cell_meta$nCount_RNA, 1) * 100
keep_c <- cell_meta$nFeature_RNA > QC_MIN_FEATURES & cell_meta$nFeature_RNA < QC_MAX_FEATURES & cell_meta$percent.mt < QC_MAX_MT
qc_tbl <- cell_meta |> mutate(pass = keep_c) |> group_by(Batch, SampleID, Sex, Condition, Disease) |>
  summarise(cells_before = n(), cells_after = sum(pass), pct_kept = round(100 * mean(pass), 1),
            median_genes = median(nFeature_RNA[pass]), median_UMI = median(nCount_RNA[pass]),
            median_pct_mt = round(median(percent.mt[pass]), 2), .groups = "drop")
write.csv(qc_tbl, file.path(QC_DIR, "Step0_QC_perSample_v8.csv"), row.names = FALSE)
message("\nQC per lotto (cellule prima -> dopo; mediana geni; mediana % MT):")
print(as.data.frame(qc_tbl |> group_by(Batch) |>
  summarise(donors = n(), cells_before = sum(cells_before), cells_after = sum(cells_after),
            median_genes = median(median_genes), median_pct_mt = median(median_pct_mt), .groups = "drop")), row.names = FALSE)
low <- qc_tbl |> filter(cells_after < 200)
if (nrow(low)) message("  ATTENZIONE: campioni con meno di 200 cellule dopo il QC: ", paste(low$SampleID, collapse = ", "))

counts <- counts[, keep_c, drop = FALSE]; cell_meta <- cell_meta[keep_c, , drop = FALSE]
pbmc <- CreateSeuratObject(counts = counts, project = "PBMC_Periodontitis",
                           meta.data = cell_meta[, setdiff(colnames(cell_meta), c("nCount_RNA", "nFeature_RNA")), drop = FALSE])
stopifnot(identical(colnames(pbmc), rownames(cell_meta)))
message(sprintf("\nPost-QC: %d cellule, %d geni, %d donatori", ncol(pbmc), nrow(pbmc), length(unique(pbmc$SampleID))))
print(as.data.frame(distinct(cell_meta, SampleID, Sex, Condition, Disease, Batch) |> count(Batch, Condition, Disease, Sex, name = "donors")), row.names = FALSE)
saveRDS(pbmc, file.path(OBJ_DIR, "PBMC_cleaned_v8.rds"))
message("Salvato: ", file.path(OBJ_DIR, "PBMC_cleaned_v8.rds"))

# ------------------------- 7. EXPORT PER scVI (ex Step1) ----------------------
message("\nScrittura dei file per scVI (puo' richiedere alcuni minuti)...")
writeMM(counts, file.path(SCVI_DIR, "matrix.mtx"))
write.csv(data.frame(gene = rownames(counts)), file.path(SCVI_DIR, "features.csv"), row.names = FALSE, quote = FALSE)
write.csv(data.frame(barcode = colnames(counts)), file.path(SCVI_DIR, "barcodes.csv"), row.names = FALSE, quote = FALSE)
write.csv(data.frame(barcode = rownames(cell_meta), cell_meta[, c("SampleID", "Cohort", "Batch", "Sex", "Condition", "Disease", "percent.mt")]),
          file.path(SCVI_DIR, "metadata.csv"), row.names = FALSE, quote = FALSE)
sink(file.path(QC_DIR, "session_info_Step0_v8.txt")); print(sessionInfo()); sink()
message("\nSTEP 0 v8 COMPLETATO")
message("  Tabelle di controllo: ", QC_DIR)
message("  Prossimo passo (Terminale):  conda activate env_scvi  &&  python 02_scVI_integration_v8.py")
