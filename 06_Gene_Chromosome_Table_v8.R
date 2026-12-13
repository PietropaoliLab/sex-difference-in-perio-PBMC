# ==============================================================================
# 06 — TABELLA GENE -> CROMOSOMA per tutti i geni dell'analisi                                  v8
# ==============================================================================
# Perche' esiste: org.Hs.eg.db non conosce la posizione di circa 3.700 dei 20.760 geni dell'analisi, quasi
# tutti RNA non codificanti con nome di clone (es. AC006157.1). Finora quei geni venivano esclusi dalla PCA
# insieme a X e Y; alcuni sono sul cromosoma Y (AC006157.1, AC010889.1 compaiono fra i geni "diversi fra i
# sessi"), ma la maggior parte e' autosomica e veniva persa senza motivo.
# Questo script assegna il cromosoma a TUTTI i geni partendo dagli ID Ensembl dei file GEO (features.tsv) e
# interrogando Ensembl (REST o BioMart) e, se non risponde, i pacchetti EnsDb.Hsapiens.v86 e org.Hs.eg.db. Gli script 07 e 08 usano la tabella se c'e'.
#
# INPUT : cartella delle matrici GEO (DATA_DIR, come lo script 01); oggetto pseudobulk dello script 05
# OUTPUT: 01_Metadata/Gene_chromosome_v8.csv  (gene, ensembl_id, chromosome, source)
#         e un riassunto in console: quanti geni per cromosoma, quanti restano senza posizione
# TEMPO : 1-3 minuti
# ==============================================================================
BASE     <- Sys.getenv("PBMC_BASE", ".")
DATA_DIR <- Sys.getenv("PBMC_DATA_DIR", "data/GSE244515_RAW/")
PB_RDS   <- path.expand(file.path(BASE, "04_Results_v8", "Step9_Pseudobulk_v8", "Pseudobulk_counts_byCelltype_v8.rds"))
OUT_CSV  <- path.expand(file.path(BASE, "01_Metadata", "Gene_chromosome_v8.csv"))
suppressPackageStartupMessages({ library(dplyr) })
if (!file.exists(PB_RDS)) stop("File non trovato: ", PB_RDS, " (eseguire prima lo script 05)")
genes <- unique(unlist(lapply(readRDS(PB_RDS)$counts, rownames)))
message("Geni dell'analisi: ", length(genes))

# 1. simbolo -> ID Ensembl, dai features.tsv di GEO (prima colonna = Ensembl, seconda = simbolo)
ff <- list.files(path.expand(DATA_DIR), pattern = "features.tsv.gz$", full.names = TRUE)
if (!length(ff)) stop("Nessun features.tsv.gz in ", DATA_DIR)
feat <- unique(bind_rows(lapply(ff, function(f) { d <- read.delim(gzfile(f), header = FALSE, stringsAsFactors = FALSE)
  data.frame(ensembl_id = sub("\\..*$", "", d[[1]]), symbol = d[[2]]) })))
# simboli rinominati nello script 01 (alias -> simbolo ufficiale): si cerca anche il nome originale
ren_f <- path.expand(file.path(BASE, "04_Results_v8", "Step0_QC_v8", "Step0_GeneNames_renamed_v8.csv"))
ren <- if (file.exists(ren_f)) read.csv(ren_f) else data.frame(name_in_file = character(), official_symbol = character())
map_sym <- bind_rows(feat |> transmute(gene = symbol, ensembl_id),
                     feat |> inner_join(ren, by = c("symbol" = "name_in_file")) |> transmute(gene = official_symbol, ensembl_id)) |>
  filter(gene %in% genes) |> distinct()
message("Geni con almeno un ID Ensembl dai file GEO: ", length(unique(map_sym$gene)), " / ", length(genes))

# 2. ID Ensembl -> cromosoma. [17 nov] Quattro fonti in cascata: se una non risponde si passa alla successiva,
#    e ogni fonte cerca solo gli ID non ancora trovati. Nella tabella la colonna "source" dice da dove viene ogni gene.
#      a) Ensembl REST (rest.ensembl.org)               - online, server diverso da biomaRt
#      b) Ensembl BioMart (sito principale e archivio)   - online
#      c) EnsDb.Hsapiens.v86 (pacchetto Bioconductor)    - offline dopo l'installazione (circa 80 MB, una volta sola)
#      d) org.Hs.eg.db                                   - offline (gia' installato); non conosce molti lncRNA
ids <- unique(map_sym$ensembl_id)
CHR_OK <- c(as.character(1:22), "X", "Y", "MT")
src_rest <- function(x) {
  for (p in c("curl", "jsonlite")) if (!requireNamespace(p, quietly = TRUE)) install.packages(p, repos = "https://cloud.r-project.org")
  bind_rows(lapply(split(x, ceiling(seq_along(x) / 1000)), function(ch) {
    h <- curl::new_handle()
    curl::handle_setheaders(h, "Content-Type" = "application/json", "Accept" = "application/json")
    curl::handle_setopt(h, postfields = as.character(jsonlite::toJSON(list(ids = ch))), timeout = 120)
    r <- curl::curl_fetch_memory("https://rest.ensembl.org/lookup/id", handle = h)
    if (r$status_code != 200) stop("HTTP ", r$status_code)
    js <- jsonlite::fromJSON(rawToChar(r$content), simplifyVector = FALSE)
    Sys.sleep(0.3)
    data.frame(ensembl_gene_id = names(js),
               chromosome_name = vapply(js, function(z) if (is.list(z) && !is.null(z$seq_region_name)) as.character(z$seq_region_name) else NA_character_, ""))
  }))
}
src_biomart <- function(x) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager", repos = "https://cloud.r-project.org")
  if (!requireNamespace("biomaRt", quietly = TRUE)) BiocManager::install("biomaRt", update = FALSE, ask = FALSE)
  for (host in c("https://www.ensembl.org", "https://useast.ensembl.org", "https://may2024.archive.ensembl.org", "https://nov2020.archive.ensembl.org")) {
    bm <- tryCatch({ mart <- biomaRt::useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl", host = host)
      biomaRt::getBM(c("ensembl_gene_id", "chromosome_name"), filters = "ensembl_gene_id", values = x, mart = mart) },
      error = function(e) { message("    ", host, ": ", substr(conditionMessage(e), 1, 120)); NULL })
    if (!is.null(bm) && nrow(bm)) return(bm)
  }
  stop("nessun server BioMart raggiungibile")
}
src_ensdb <- function(x) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager", repos = "https://cloud.r-project.org")
  if (!requireNamespace("EnsDb.Hsapiens.v86", quietly = TRUE)) BiocManager::install("EnsDb.Hsapiens.v86", update = FALSE, ask = FALSE)
  g <- ensembldb::genes(EnsDb.Hsapiens.v86::EnsDb.Hsapiens.v86, filter = AnnotationFilter::GeneIdFilter(x),
                        columns = c("gene_id", "seq_name"), return.type = "data.frame")
  data.frame(ensembl_gene_id = g$gene_id, chromosome_name = as.character(g$seq_name))
}
src_orgdb <- function(x) {
  db <- org.Hs.eg.db::org.Hs.eg.db
  x <- intersect(x, AnnotationDbi::keys(db, keytype = "ENSEMBL"))
  if (!length(x)) return(data.frame(ensembl_gene_id = character(), chromosome_name = character()))
  m <- suppressMessages(AnnotationDbi::select(db, keys = x, keytype = "ENSEMBL", columns = "CHR"))
  data.frame(ensembl_gene_id = m$ENSEMBL, chromosome_name = as.character(m$CHR))
}
SOURCES <- list("Ensembl REST" = src_rest, "Ensembl BioMart" = src_biomart, "EnsDb.Hsapiens.v86" = src_ensdb, "org.Hs.eg.db" = src_orgdb)
if (exists("SOURCES_TEST")) SOURCES <- SOURCES_TEST          # solo nei test automatici
bm <- data.frame(ensembl_gene_id = character(), chromosome_name = character(), source_db = character())
for (nm in names(SOURCES)) {
  todo <- setdiff(ids, bm$ensembl_gene_id)
  if (!length(todo)) break
  message(sprintf("  %-20s cerco %5d ID ...", nm, length(todo)))
  got <- tryCatch(SOURCES[[nm]](todo), error = function(e) { message("    non disponibile: ", substr(conditionMessage(e), 1, 150)); NULL })
  if (is.null(got) || !nrow(got)) next
  got <- got |> filter(ensembl_gene_id %in% todo, chromosome_name %in% CHR_OK) |> distinct(ensembl_gene_id, chromosome_name) |>
    mutate(source_db = nm)
  message(sprintf("    trovati %d", length(unique(got$ensembl_gene_id))))
  bm <- bind_rows(bm, got)
}
if (!nrow(bm)) stop("Nessuna fonte ha restituito cromosomi: controllare la connessione e rilanciare")
message(sprintf("ID Ensembl con cromosoma: %d / %d", length(unique(bm$ensembl_gene_id)), length(ids)))

tab <- data.frame(gene = genes) |>
  left_join(map_sym |> inner_join(bm, by = c("ensembl_id" = "ensembl_gene_id")) |>
              group_by(gene) |> summarise(ensembl_id = paste(unique(ensembl_id), collapse = ";"),
                                          chromosome = if (length(unique(chromosome_name)) == 1) chromosome_name[1] else "ambiguo",
                                          source = paste(unique(source_db), collapse = ";"), .groups = "drop"), by = "gene") |>
  mutate(source = ifelse(is.na(chromosome) & grepl("^MT-", gene), "nome MT-", source),
         chromosome = ifelse(is.na(chromosome) & grepl("^MT-", gene), "MT", chromosome),
         source = ifelse(is.na(chromosome), "non trovato", source))
dir.create(dirname(OUT_CSV), showWarnings = FALSE, recursive = TRUE)
write.csv(tab, OUT_CSV, row.names = FALSE)
cls <- with(tab, ifelse(is.na(chromosome), "non trovato", ifelse(chromosome %in% c("X", "Y", "MT", "ambiguo"), chromosome, "autosomico")))
message("\nGeni per classe:"); print(table(cls))
message("Geni per fonte:"); print(table(tab$source))
message("Salvato: ", OUT_CSV)
