# ==============================================================================
# 12 — CELLCHAT PER DONATORE, SENZA SCEGLIERE LE VIE (non supervisionato)        v8
# PBMC scRNA-seq: Sexual Dimorphism in Periodontitis
# ==============================================================================
#
# PERCHE' (17 nov 2026)
#   Lo script 04 fa CellChat mettendo insieme TUTTE le cellule di un gruppo (es. donne sane) e poi
#   disegna alcune vie scelte a priori (MHC, CCL, CXCL...). Cosi' non c'e' una misura di variabilita' fra
#   persone e la scelta delle vie e' nostra. Qui invece:
#     1. CellChat viene eseguito SEPARATAMENTE PER OGNI DONATORE (27 reti), sulla stessa banca dati
#        completa di CellChat, senza scegliere vie, tipi cellulari mittenti o riceventi.
#        Ogni donatore e' ricampionato N_SEEDS volte (max N_MAX_CELLS cellule) e si fa la media.
#     2. Per ogni donatore si misura il "flusso di informazione" di OGNI via rilevata (somma delle
#        probabilita' di comunicazione su tutte le coppie mittente -> ricevente, come in rankNet).
#     3. Analisi non supervisionata: PCA dei donatori e raggruppamento gerarchico (heatmap) sul profilo
#        di tutte le vie. Distanza F-M nei sani e nei malati con test per permutazione (come la PCA dello
#        script 08), senza dire al metodo quali vie guardare.
#     4. Poi, via per via (tutte, con correzione FDR): F vs M nei sani, F vs M nella parodontite,
#        interazione, malati vs sani entro sesso (limma, il donatore e' l'unita' statistica).
#        Stesso confronto per le coppie mittente -> ricevente (rete complessiva).
#   Versione principale: NESSUNA correzione per lotto (come la PCA principale). Versione con il lotto
#   nelle tabelle, come analisi di sensibilita'.
#
# INPUT  : 04_Results_v8/PBMC_Annotated_v6.rds (dallo script 04)
# OUTPUT : 04_Results_v8/CellChat_DonorLevel_v8/
#          cache/ (una rete per donatore e ripetizione: se lo script si interrompe, riparte da dove era)
# TEMPO  : circa 35 secondi per rete -> 27 donatori x 3 ripetizioni = circa 50 minuti la prima volta;
#          le volte successive solo l'analisi (1-2 minuti).
# Terminale:  Rscript 12_CellChat_DonorLevel_Unbiased_v8.R 2>&1 | tee log_12.txt
# ==============================================================================

BASE    <- path.expand(Sys.getenv("PBMC_BASE", "."))
RES     <- file.path(BASE, "04_Results_v8")
OUT_DIR <- file.path(RES, "CellChat_DonorLevel_v8")
CACHE   <- file.path(OUT_DIR, "cache")
IN_RDS  <- c(file.path(RES, "PBMC_Annotated_v6.rds"), file.path(RES, "PBMC_SexDimorphism_Final_v6.rds"))

N_SEEDS      <- as.integer(Sys.getenv("PBMC_CC_SEEDS", "3"))      # ricampionamenti per donatore
N_MAX_CELLS  <- 5000        # cellule per donatore e ripetizione (i donatori con meno cellule le usano tutte)
MIN_CELLS    <- 10          # un tipo cellulare entra nella rete del donatore se ha almeno 10 cellule
MIN_DONORS   <- 3           # una via entra nell'analisi se e' rilevata in almeno 3 donatori
N_PC_TEST    <- 5
N_PERM       <- 9999
FDR_CUT      <- 0.05
DM_LABEL     <- "Diabetes"
GLOBAL_SEED  <- 2024

dir.create(CACHE, showWarnings = FALSE, recursive = TRUE)
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2); library(limma); library(patchwork) })
set.seed(GLOBAL_SEED)

# ==============================================================================
# PARTE A — una rete CellChat per donatore (salvata in cache)
# ==============================================================================
cache_file <- function(d, s) file.path(CACHE, sprintf("%s_s%d.rds", d, s))
donor_file <- file.path(CACHE, "donors.rds")
need_run <- !file.exists(donor_file) || {
  dn <- readRDS(donor_file); !all(file.exists(unlist(lapply(dn$SampleID, function(d) cache_file(d, seq_len(N_SEEDS))))))
}

if (need_run) {
  suppressPackageStartupMessages({ library(Seurat); library(CellChat) })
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
  message(sprintf("Donatori: %d | ripetizioni per donatore: %d | max %d cellule per rete", nrow(donors), N_SEEDS, N_MAX_CELLS))

  run_cc <- function(cells, seed) {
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
    flow <- if (length(dim(P)) == 3 && dim(P)[3] > 0) setNames(apply(P, 3, sum), dimnames(P)[[3]]) else numeric(0)
    list(flow = flow, count = cc@net$count, weight = cc@net$weight, n_cells = c(table(cc@idents)))
  }
  t0 <- Sys.time(); k <- 0; tot <- nrow(donors) * N_SEEDS
  for (d in donors$SampleID) {
    cells_d <- colnames(obj)[md$SampleID == d]
    for (s in seq_len(N_SEEDS)) {
      k <- k + 1; f <- cache_file(d, s)
      if (file.exists(f)) next
      res <- tryCatch(run_cc(cells_d, GLOBAL_SEED + s), error = function(e) { message("  ERRORE ", d, " rip. ", s, ": ", conditionMessage(e)); NULL })
      if (!is.null(res)) saveRDS(res, f)
      el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
      message(sprintf("  rete %d/%d  %s rip.%d  vie: %d  (%.0f min trascorsi)", k, tot, d, s, if (is.null(res)) NA else length(res$flow), el))
    }
  }
  rm(obj); invisible(gc())
}

# ==============================================================================
# PARTE B — analisi (non supervisionata, poi via per via)
# ==============================================================================
donors <- readRDS(donor_file) |> as.data.frame()
donors$Condition <- factor(donors$Condition, c("Healthy", "Periodontitis"))
donors$Sex       <- factor(donors$Sex, c("F", "M"))
donors$Group     <- factor(paste0(substr(donors$Condition, 1, 1), "_", donors$Sex), c("H_F", "H_M", "P_F", "P_M"))
donors$Diabetes  <- donors$Disease == DM_LABEL
rownames(donors) <- donors$SampleID

# media sulle ripetizioni (via assente in una ripetizione = 0)
runs <- lapply(donors$SampleID, function(d) {
  fs <- cache_file(d, seq_len(N_SEEDS)); fs <- fs[file.exists(fs)]
  if (!length(fs)) stop("Nessuna rete per il donatore ", d)
  lapply(fs, readRDS)
}); names(runs) <- donors$SampleID
all_pw <- sort(unique(unlist(lapply(runs, function(r) unlist(lapply(r, function(x) names(x$flow)))))))
flow <- sapply(donors$SampleID, function(d) {
  m <- sapply(runs[[d]], function(x) { v <- setNames(numeric(length(all_pw)), all_pw); v[names(x$flow)] <- x$flow; v })
  rowMeans(matrix(m, nrow = length(all_pw)))
})
rownames(flow) <- all_pw
n_det  <- rowSums(flow > 0)
keep   <- n_det >= MIN_DONORS
message(sprintf("\nVie rilevate in almeno un donatore: %d | in almeno %d donatori (analizzate): %d", length(all_pw), MIN_DONORS, sum(keep)))
flow_k <- flow[keep, , drop = FALSE]
eps    <- apply(flow_k, 1, function(v) min(v[v > 0]) / 2)
L      <- log2(flow_k + eps)

long <- as.data.frame(as.table(flow)) |> setNames(c("pathway", "SampleID", "flow")) |>
  mutate(analysed = pathway %in% rownames(flow_k)) |> left_join(donors[, c("SampleID", "Sex", "Condition", "Disease", "Batch")], by = "SampleID")
write.csv(long, file.path(OUT_DIR, "CC_pathway_flow_per_donor_v8.csv"), row.names = FALSE)

# ---- 1. presenza delle vie per gruppo (quota di donatori in cui la via e' attiva) ----
det_tab <- sapply(levels(donors$Group), function(g) rowMeans(flow[, donors$Group == g, drop = FALSE] > 0))
fisher_p <- function(p, cond) { idx <- donors$Condition == cond
  tab <- table(factor(flow[p, idx] > 0, c(TRUE, FALSE)), droplevels(donors$Sex[idx])); fisher.test(tab)$p.value }
det_df <- data.frame(pathway = rownames(flow), n_donors_detected = n_det, round(det_tab, 2), check.names = FALSE) |>
  mutate(p_presence_FvsM_Healthy = sapply(pathway, fisher_p, cond = "Healthy"),
         p_presence_FvsM_Perio   = sapply(pathway, fisher_p, cond = "Periodontitis"),
         FDR_presence_Healthy = p.adjust(p_presence_FvsM_Healthy, "BH"),
         FDR_presence_Perio   = p.adjust(p_presence_FvsM_Perio, "BH")) |>
  arrange(desc(n_donors_detected))
write.csv(det_df, file.path(OUT_DIR, "CC_pathway_presence_by_group_v8.csv"), row.names = FALSE)

# ---- 2. analisi NON SUPERVISIONATA: PCA dei donatori e distanza F-M -------------------
Z  <- t(scale(t(L)))                                    # ogni via con media 0 e varianza 1 fra i donatori
Z  <- Z[apply(L, 1, var) > 0, , drop = FALSE]
pc <- prcomp(t(Z), center = TRUE, scale. = FALSE)
ve <- 100 * pc$sdev^2 / sum(pc$sdev^2)
k  <- min(N_PC_TEST, ncol(pc$x)); S <- pc$x[, seq_len(k), drop = FALSE]
cdist <- function(sex, idx) { f <- idx & sex == "F"; m <- idx & sex == "M"
  sqrt(sum((colMeans(S[f, , drop = FALSE]) - colMeans(S[m, , drop = FALSE]))^2)) }
perm_test <- function(keep_d, label) {
  isH <- keep_d & donors$Condition == "Healthy"; isP <- keep_d & donors$Condition == "Periodontitis"
  obs <- c(cdist(donors$Sex, isH), cdist(donors$Sex, isP))
  perm <- t(replicate(N_PERM, { s <- donors$Sex; s[isH] <- sample(s[isH]); s[isP] <- sample(s[isP]); c(cdist(s, isH), cdist(s, isP)) }))
  pd <- perm[, 1] - perm[, 2]; od <- obs[1] - obs[2]
  data.frame(donor_set = label, n_pathways = nrow(Z), n_PCs = k,
             n_F_Healthy = sum(isH & donors$Sex == "F"), n_M_Healthy = sum(isH & donors$Sex == "M"),
             n_F_Perio = sum(isP & donors$Sex == "F"), n_M_Perio = sum(isP & donors$Sex == "M"),
             dist_FM_Healthy = obs[1], p_Healthy = (1 + sum(perm[, 1] >= obs[1])) / (N_PERM + 1),
             dist_FM_Perio = obs[2], p_Perio = (1 + sum(perm[, 2] >= obs[2])) / (N_PERM + 1),
             delta_Healthy_minus_Perio = od,
             p_delta_one_sided = (1 + sum(pd >= od)) / (N_PERM + 1),
             p_delta_two_sided = (1 + sum(abs(pd) >= abs(od))) / (N_PERM + 1))
}
set.seed(GLOBAL_SEED)
pca_tests <- bind_rows(perm_test(rep(TRUE, nrow(donors)), "All donors"),
                       if (sum(!donors$Diabetes & donors$Group == "P_F") >= 2) perm_test(!donors$Diabetes, "Without diabetics"))
write.csv(pca_tests, file.path(OUT_DIR, "CC_PCA_FM_distance_tests_v8.csv"), row.names = FALSE)
write.csv(data.frame(donors[, c("SampleID", "Sex", "Condition", "Disease", "Batch")], pc$x[, seq_len(min(5, ncol(pc$x)))]),
          file.path(OUT_DIR, "CC_PCA_coordinates_v8.csv"), row.names = FALSE)
load_df <- data.frame(pathway = rownames(pc$rotation), PC1 = pc$rotation[, 1], PC2 = pc$rotation[, 2]) |> arrange(desc(abs(PC1)))
write.csv(load_df, file.path(OUT_DIR, "CC_PCA_loadings_v8.csv"), row.names = FALSE)

# ---- 3. via per via: limma sui log2 del flusso (donatore = unita' statistica) -------------
contr_txt <- c(Sex_in_Healthy = "H_F - H_M", Sex_in_Periodontitis = "P_F - P_M",
               Interaction = "(P_F - P_M) - (H_F - H_M)",
               Perio_vs_Healthy_in_F = "P_F - H_F", Perio_vs_Healthy_in_M = "P_M - H_M")
run_limma <- function(Y, adj_batch, what) {
  des <- if (adj_batch && length(unique(donors$Batch)) > 1) model.matrix(~ 0 + Group + Batch, donors) else model.matrix(~ 0 + Group, donors)
  colnames(des) <- sub("^Group", "", colnames(des)); colnames(des) <- make.names(colnames(des))
  cm  <- makeContrasts(contrasts = contr_txt, levels = des); colnames(cm) <- names(contr_txt)
  fit <- eBayes(contrasts.fit(lmFit(Y, des), cm), robust = TRUE)
  bind_rows(lapply(names(contr_txt), function(cn) {
    tt <- topTable(fit, coef = cn, number = Inf, sort.by = "none")
    data.frame(feature = rownames(tt), contrast = cn, batch_adjusted = adj_batch, log2FC = tt$logFC,
               AveLog2 = tt$AveExpr, t = tt$t, P = tt$P.Value, FDR = tt$adj.P.Val)
  })) |> mutate(what = what)
}
pw_res <- bind_rows(run_limma(L, FALSE, "pathway"), run_limma(L, TRUE, "pathway")) |>
  left_join(det_df[, c("pathway", "n_donors_detected", "H_F", "H_M", "P_F", "P_M")], by = c("feature" = "pathway")) |>
  rename(pathway = feature, frac_detected_H_F = H_F, frac_detected_H_M = H_M, frac_detected_P_F = P_F, frac_detected_P_M = P_M) |>
  arrange(batch_adjusted, contrast, P)
write.csv(pw_res, file.path(OUT_DIR, "CC_pathway_tests_v8.csv"), row.names = FALSE)

# ---- 4. rete complessiva: coppie mittente -> ricevente -----------------------------------
edge_list <- lapply(donors$SampleID, function(d) {
  ws <- lapply(runs[[d]], function(x) { w <- x$weight; data.frame(sender = rep(rownames(w), ncol(w)), receiver = rep(colnames(w), each = nrow(w)), w = as.vector(w)) })
  bind_rows(ws) |> group_by(sender, receiver) |> summarise(weight = sum(w) / length(ws), .groups = "drop") |> mutate(SampleID = d)
})
edges <- bind_rows(edge_list) |> mutate(edge = paste(sender, "->", receiver)) |>
  select(SampleID, edge, sender, receiver, weight) |>
  complete(SampleID = donors$SampleID, nesting(edge, sender, receiver), fill = list(weight = 0))
E <- edges |> select(edge, SampleID, weight) |> pivot_wider(names_from = SampleID, values_from = weight) |> as.data.frame()
rownames(E) <- E$edge; E <- as.matrix(E[, donors$SampleID, drop = FALSE])
E <- E[rowSums(E > 0) >= MIN_DONORS, , drop = FALSE]
LE <- log2(E + apply(E, 1, function(v) min(v[v > 0]) / 2))
edge_res <- bind_rows(run_limma(LE, FALSE, "edge"), run_limma(LE, TRUE, "edge")) |> rename(edge = feature) |> arrange(batch_adjusted, contrast, P)
write.csv(edge_res, file.path(OUT_DIR, "CC_edge_tests_v8.csv"), row.names = FALSE)
glob <- data.frame(SampleID = donors$SampleID,
                   total_interactions = sapply(donors$SampleID, function(d) mean(sapply(runs[[d]], function(x) sum(x$count)))),
                   total_strength     = sapply(donors$SampleID, function(d) mean(sapply(runs[[d]], function(x) sum(x$weight)))),
                   n_pathways         = colSums(flow > 0)) |> left_join(donors[, c("SampleID", "Sex", "Condition", "Group", "Disease", "Batch")], by = "SampleID")
write.csv(glob, file.path(OUT_DIR, "CC_global_network_per_donor_v8.csv"), row.names = FALSE)

# ---- 5. riassunto ------------------------------------------------------------------------
summ <- bind_rows(pw_res |> mutate(level = "pathway"), edge_res |> mutate(level = "sender->receiver")) |>
  group_by(level, batch_adjusted, contrast) |>
  summarise(n_tested = n(), n_P05 = sum(P < 0.05), n_FDR05 = sum(FDR < FDR_CUT),
            median_abs_log2FC = round(median(abs(log2FC)), 3), .groups = "drop")
write.csv(summ, file.path(OUT_DIR, "CC_SUMMARY_counts_v8.csv"), row.names = FALSE)

# ---- 6. figure ---------------------------------------------------------------------------
MyTheme <- theme_bw(base_size = 10) + theme(panel.grid = element_blank(), panel.border = element_rect(colour = "black", fill = NA, linewidth = .5),
                                            strip.background = element_blank(), strip.text = element_text(face = "bold"))
CondCols <- c("Healthy" = "#C7E9B4", "Periodontitis" = "#8C5383")
save_fig <- function(p, name, w, h) {
  ggsave(file.path(OUT_DIR, paste0(name, ".pdf")), p, width = w, height = h, device = "pdf", limitsize = FALSE)
  ggsave(file.path(OUT_DIR, paste0(name, ".png")), p, width = w, height = h, dpi = 150, limitsize = FALSE)
  message("  salvata: ", name)
}
# simboli di Marte e Venere disegnati come linee (come nella PCA dello script 08)
sex_glyph_paths <- function(x, y, sex, r, id) {
  th <- seq(0, 2 * pi, length.out = 49)
  out <- list(data.frame(pid = paste0(id, "_c"), x = x + r * cos(th), y = y + r * sin(th)))
  if (sex == "M") { a <- c(cos(pi / 4), sin(pi / 4)); s0 <- c(x, y) + r * a; s1 <- c(x, y) + 2.25 * r * a; h <- 0.85 * r
    out <- c(out, list(data.frame(pid = paste0(id, "_s"), x = c(s0[1], s1[1]), y = c(s0[2], s1[2])),
                       data.frame(pid = paste0(id, "_h"), x = c(s1[1] - h, s1[1], s1[1]), y = c(s1[2], s1[2], s1[2] - h))))
  } else {
    out <- c(out, list(data.frame(pid = paste0(id, "_s"), x = c(x, x), y = c(y - r, y - 2.3 * r)),
                       data.frame(pid = paste0(id, "_x"), x = c(x - 0.6 * r, x + 0.6 * r), y = c(y - 1.65 * r, y - 1.65 * r))))
  }
  do.call(rbind, out)
}
glyph_layers <- function(g, r, lw = 1.15) {
  paths <- do.call(rbind, lapply(seq_len(nrow(g)), function(i) cbind(sex_glyph_paths(g$x[i], g$y[i], g$Sex[i], r, g$id[i]), Condition = g$Condition[i])))
  circ <- paths[grepl("_c$", paths$pid), ]
  list(geom_polygon(data = circ, aes(x, y, group = pid), fill = "white", colour = NA, inherit.aes = FALSE),
       geom_path(data = paths, aes(x, y, group = pid), colour = "grey25", linewidth = lw + .7, lineend = "round", inherit.aes = FALSE),
       geom_path(data = paths, aes(x, y, group = pid, colour = Condition), linewidth = lw, lineend = "round", inherit.aes = FALSE),
       if (any(g$Diabetes)) geom_point(data = g[g$Diabetes, ], aes(x, y), size = .9, colour = "black", inherit.aes = FALSE),
       scale_colour_manual(values = CondCols, guide = "none"))
}
fmt_p <- function(p) if (p < 0.001) "< 0.001" else sprintf("= %.3f", p)
g <- data.frame(x = pc$x[, 1], y = pc$x[, 2], Sex = as.character(donors$Sex), Condition = as.character(donors$Condition),
                id = donors$SampleID, Diabetes = donors$Diabetes)
rad <- 0.026 * max(diff(range(g$x)), diff(range(g$y)))
t1  <- pca_tests[1, ]
p_pca <- ggplot() + glyph_layers(g, rad) +
  coord_equal(xlim = range(g$x) + c(-3, 3.5) * rad, ylim = range(g$y) + c(-3, 3.5) * rad, expand = FALSE) +
  labs(x = sprintf("PC1 (%.1f%%)", ve[1]), y = sprintf("PC2 (%.1f%%)", ve[2]),
       caption = sprintf("Cell-cell communication profile of each donor (CellChat, %d pathways, no pathway selected a priori; no adjustment).\nFemale-male distance (first %d PCs): healthy %.1f (P %s), periodontitis %.1f (P %s); difference P %s (permutation test).",
                         nrow(Z), t1$n_PCs, t1$dist_FM_Healthy, fmt_p(t1$p_Healthy), t1$dist_FM_Perio, fmt_p(t1$p_Perio), fmt_p(t1$p_delta_two_sided))) +
  MyTheme + theme(plot.caption = element_text(size = 7.5, hjust = 0))
key <- data.frame(x = 0, y = 3:0, Sex = c("F", "F", "M", "M"), Condition = c("Healthy", "Periodontitis", "Healthy", "Periodontitis"), id = paste0("k", 1:4), Diabetes = FALSE)
p_key <- ggplot() + glyph_layers(key, .22, lw = 1) +
  annotate("text", x = .75, y = key$y, label = c("Healthy female", "Periodontitis female", "Healthy male", "Periodontitis male"), hjust = 0, size = 3.4) +
  coord_equal(xlim = c(-.6, 4.6), ylim = c(-.7, 3.7), expand = FALSE) + theme_void()
save_fig(wrap_plots(p_pca, p_key, widths = c(4, 1.35)), "CC_Fig1_PCA_donors_all_pathways", 9, 6.2)

# heatmap: tutte le vie x tutti i donatori, ordinate per raggruppamento gerarchico (nessuna scelta)
ord_r <- hclust(dist(Z), "average")$order; ord_c <- hclust(dist(t(Z)), "average")$order
hm <- as.data.frame(as.table(Z)) |> setNames(c("pathway", "SampleID", "z")) |>
  mutate(pathway = factor(pathway, rownames(Z)[ord_r]), SampleID = factor(SampleID, colnames(Z)[ord_c]),
         z = pmax(pmin(z, 2.5), -2.5))
ann <- donors |> mutate(SampleID = factor(SampleID, colnames(Z)[ord_c])) |>
  transmute(SampleID, Sex = as.character(Sex), Condition = as.character(Condition), Diabetes = ifelse(Diabetes, "yes", "no"), Batch) |>
  pivot_longer(-SampleID, names_to = "track", values_to = "value") |> mutate(track = factor(track, c("Batch", "Diabetes", "Condition", "Sex")))
annCols <- c(F = "#F88B9D", M = "#8ECEFD", Healthy = "#C7E9B4", Periodontitis = "#8C5383", yes = "black", no = "grey92",
             Batch1 = "#D95F02", Batch2 = "#7570B3")
p_ann <- ggplot(ann, aes(SampleID, track, fill = value)) + geom_tile(colour = "white") + scale_fill_manual(values = annCols, name = NULL) +
  guides(fill = guide_legend(nrow = 1)) +
  theme_void() + theme(axis.text.y = element_text(size = 8, hjust = 1), legend.position = "top", legend.text = element_text(size = 7))
p_hm <- ggplot(hm, aes(SampleID, pathway, fill = z)) + geom_tile() +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", name = "z (log2 flow)") +
  labs(x = NULL, y = NULL) + theme_minimal(base_size = 8) +
  theme(axis.text.x = element_text(angle = 90, vjust = .5, hjust = 1, size = 6), panel.grid = element_blank())
save_fig(p_ann / p_hm + plot_layout(heights = c(1, max(6, nrow(Z) / 4))), "CC_Fig2_Heatmap_all_pathways_clustered", 11, max(7, nrow(Z) / 4.5 + 2))

# F vs M per via, sani e malati affiancati (tutte le vie; senza correzione)
fm <- pw_res |> filter(!batch_adjusted, contrast %in% c("Sex_in_Healthy", "Sex_in_Periodontitis")) |>
  mutate(contrast = recode(contrast, Sex_in_Healthy = "Healthy: F vs M", Sex_in_Periodontitis = "Periodontitis: F vs M"),
         sig = ifelse(FDR < FDR_CUT, "FDR < 0.05", ifelse(P < 0.05, "P < 0.05", "n.s.")))
ord_fm <- fm |> group_by(pathway) |> summarise(m = max(abs(log2FC))) |> arrange(m) |> pull(pathway)
p_fm <- ggplot(fm |> mutate(pathway = factor(pathway, ord_fm)), aes(log2FC, pathway)) +
  geom_vline(xintercept = 0, colour = "grey60") +
  geom_segment(aes(x = 0, xend = log2FC, yend = pathway), colour = "grey75") +
  geom_point(aes(fill = sig), shape = 21, size = 2.3) +
  scale_fill_manual(values = c("FDR < 0.05" = "#B2182B", "P < 0.05" = "#F4A582", "n.s." = "white"), name = NULL) +
  facet_wrap(~ contrast) + labs(x = "log2 information flow, female / male", y = NULL) + MyTheme + theme(axis.text.y = element_text(size = 7))
save_fig(p_fm, "CC_Fig3_FvsM_per_pathway_Healthy_vs_Perio", 10, max(6, nrow(Z) / 5))

# rete complessiva: differenza F-M (log2) per coppia mittente -> ricevente
em <- edge_res |> filter(!batch_adjusted, contrast %in% c("Sex_in_Healthy", "Sex_in_Periodontitis")) |>
  mutate(sender = sub(" -> .*", "", edge), receiver = sub(".* -> ", "", edge),
         contrast = recode(contrast, Sex_in_Healthy = "Healthy: F vs M", Sex_in_Periodontitis = "Periodontitis: F vs M"),
         lab = ifelse(FDR < FDR_CUT, "**", ifelse(P < 0.05, "*", "")))
lim <- max(abs(em$log2FC))
p_em <- ggplot(em, aes(receiver, sender, fill = log2FC)) + geom_tile(colour = "white") + geom_text(aes(label = lab), size = 4) +
  scale_fill_gradient2(low = "#8ECEFD", mid = "white", high = "#F88B9D", limits = c(-lim, lim), name = "log2 F/M") +
  facet_wrap(~ contrast) + labs(x = "Receiver", y = "Sender", caption = "* P < 0.05; ** FDR < 0.05 (limma, donor = unit; no adjustment)") +
  MyTheme + theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_fig(p_em, "CC_Fig4_Sender_Receiver_FvsM", 11, 5.5)

p_glob <- ggplot(glob, aes(Condition, total_strength, colour = Sex)) +
  geom_boxplot(outlier.shape = NA, position = position_dodge(.8), width = .6) +
  geom_point(position = position_jitterdodge(jitter.width = .15, dodge.width = .8), size = 2) +
  scale_colour_manual(values = c(F = "#F88B9D", M = "#8ECEFD")) + labs(x = NULL, y = "Total communication strength per donor") + MyTheme
save_fig(p_glob, "CC_Fig5_Global_strength_per_donor", 5.5, 4.5)

# ---- 7. stampa -----------------------------------------------------------------------------
message("\n===== PCA dei donatori sul profilo di tutte le vie (nessuna correzione) =====")
print(pca_tests |> mutate(across(where(is.numeric), ~ signif(.x, 3))), row.names = FALSE)
message("\n===== Numero di vie / coppie mittente->ricevente diverse (limma, donatore = unita') =====")
print(as.data.frame(summ), row.names = FALSE)
top_show <- pw_res |> filter(!batch_adjusted, contrast %in% c("Sex_in_Healthy", "Sex_in_Periodontitis", "Interaction"), P < 0.05) |>
  transmute(contrast, pathway, log2FC = round(log2FC, 2), P = signif(P, 2), FDR = signif(FDR, 2),
            det_HF = frac_detected_H_F, det_HM = frac_detected_H_M, det_PF = frac_detected_P_F, det_PM = frac_detected_P_M)
message("\n===== Vie con P < 0.05 (senza correzione per lotto; log2FC > 0 = piu' alto nelle donne) =====")
if (nrow(top_show)) print(as.data.frame(top_show), row.names = FALSE) else message("  nessuna")
message("\nRisultati in: ", OUT_DIR)
message("12 COMPLETATO")
