# ==============================================================================
# 13 — RACCOGLIE I RISULTATI DA GUARDARE in una sola cartella, con nomi chiari       v8
# ==============================================================================
# La cartella 04_Results_v8 contiene tutto quello che gli script producono (oltre cento file, con
# nomi ereditati dalle versioni precedenti: "_v6", "_v7", "Cohort"...). Questo script NON sposta e
# NON rinomina nulla li' dentro (gli altri script continuano a funzionare): COPIA i file che servono
# per leggere i risultati in  04_Results_v8/00_DA_GUARDARE/  con un numero d'ordine e un nome chiaro,
# e scrive 00_INDICE.csv con una riga di spiegazione per ciascuno.
# Si puo' rieseguire dopo ogni nuova esecuzione della pipeline: le copie vengono aggiornate.
# TEMPO: pochi secondi.
# ==============================================================================
BASE <- Sys.getenv("PBMC_BASE", ".")
RES  <- path.expand(file.path(BASE, "04_Results_v8"))
OUT  <- file.path(RES, "00_DA_GUARDARE")
if (!dir.exists(RES)) stop("Cartella non trovata: ", RES)
unlink(OUT, recursive = TRUE); dir.create(OUT, recursive = TRUE)
S9 <- "Step9_Pseudobulk_v8"; S0 <- "Step0_QC_v8"; S10 <- "Step10_PCA_v8"
idx <- read.csv(text = '
da;nuovo_nome;cosa_contiene
Step0_QC_v8/Step0_DuplicateSamples_v8.csv;01_QC_campioni_duplicati.csv;Le 8 coppie di campioni identici fra GSE174609 e GSE244515 (stessi codici a barre e stessi conteggi)
Step0_QC_v8/Step0_SexCheck_perSample_v8.csv;02_QC_sesso_da_espressione.csv;Sesso dichiarato contro XIST e geni Y, per campione
Step0_QC_v8/Step0_Batch_perSample_v8.csv;03_QC_lotti_per_campione.csv;Lotto di allineamento (Batch) di ogni campione
Step0_QC_v8/Step0_QC_perSample_v8.csv;04_QC_cellule_per_campione.csv;Cellule prima e dopo il QC, geni e % mitocondriale per campione
Step0_QC_v8/Step2_scVI_summary_v8.csv;05_QC_scVI_riassunto.csv;Parametri e iLISI dell integrazione scVI
QC_scVI_integration_check_v8.pdf;06_QC_scVI_UMAP.pdf;UMAP per lotto, condizione, sesso
QC_CohortImbalance_per_StatusSex.csv;07_QC_sbilanciamento_lotti_per_gruppo.csv;Quante cellule di ogni gruppo vengono da ciascun lotto
Overview_DonorLevel_v8/A_Donor_table_v8.csv;08_QUADRO_donatori_eta_lotto_stato_tecnico.csv;Una riga per donatore: eta, lotto, punteggio tecnico, emoglobina, n cellule
Overview_DonorLevel_v8/B_Variance_drivers_v8.pdf;09_QUADRO_FIG_cosa_fa_variare_i_dati.pdf;Quota di variabilita associata a lotto, stato tecnico, eta, sesso, condizione, diabete
Overview_DonorLevel_v8/B_Variance_drivers_v8.csv;09_QUADRO_cosa_fa_variare_i_dati.csv;Tabella della figura precedente
Overview_DonorLevel_v8/C_Composition_models_v8.csv;14_Composizione_modelli_sesso_condizione_eta.csv;Test su proporzioni: sesso nei sani e nei malati, interazione, condizione, eta (3 modelli)
Overview_DonorLevel_v8/C_Composition_boxplots_v8.pdf;15_FIG_composizione_per_gruppo.pdf;Boxplot delle proporzioni per sesso e condizione, un punto per donatore
Overview_DonorLevel_v8/D_DE_robustness_counts_v8.csv;28_DONATORE_geni_per_contrasto_con_e_senza_eta.csv;Numero di geni per contrasto con tre modelli: lotto - lotto ed eta - lotto eta e stato tecnico
Overview_DonorLevel_v8/D_DE_sex_genes_AgeAdjusted_v8.csv;29_DONATORE_geni_F_vs_M_aggiustati_per_eta.csv;Elenco dei geni diversi fra i sessi con cromosoma (modello lotto ed eta)
Overview_DonorLevel_v8/E_GeneSets_inflammation_v8.csv;36_Gruppi_di_geni_infiammatori.csv;Test sui gruppi di geni infiammatori (e Hallmark se disponibile) per sesso, condizione e interazione
Composition_per_patient.csv;10_Composizione_per_donatore.csv;Percentuale di ogni tipo cellulare per donatore
Propeller_Sex_Healthy_CohortAdj_v7.csv;11_Abbondanza_F_vs_M_SANI_aggiustata_per_lotto.csv;Test di abbondanza F vs M nei sani (nel nome originale Cohort = lotto)
Propeller_Sex_Periodontitis_CohortAdj_v7.csv;12_Abbondanza_F_vs_M_PARODONTITE_aggiustata_per_lotto.csv;Test di abbondanza F vs M nella parodontite
Fig2b_Composition_Boxplot_DonorLevel.pdf;13_Composizione_boxplot_per_donatore.pdf;Boxplot delle proporzioni per sesso e condizione
Step9_Pseudobulk_v8/Check_SexDEG_counts_PB_v8.csv;20_DONATORE_geni_F_vs_M_conteggi.csv;Numero di geni diversi fra i sessi, per tipo cellulare e condizione
Step9_Pseudobulk_v8/Check_Autosomal_vs_background_PB_v8.csv;21_DONATORE_geni_F_vs_M_autosomici_o_XY.csv;Quota autosomica dei geni diversi fra i sessi rispetto all atteso
Step9_Pseudobulk_v8/MainResult_WithinSex_DEGcounts_PB_v8.csv;22_DONATORE_geni_parodontite_entro_sesso_conteggi.csv;Geni che cambiano con la parodontite entro ciascun sesso (tutti, senza diabetici, un solo lotto)
Step9_Pseudobulk_v8/Check_Interaction_SexByCondition_counts_PB_v8.csv;23_DONATORE_interazione_sesso_x_condizione.csv;Test formale di risposta diversa nei due sessi, per tipo cellulare
Step9_Pseudobulk_v8/Check_WithinSex_DiabetesSeparated_counts_PB_v8.csv;24_DONATORE_parodontite_separata_dal_diabete.csv;Sani contro parodontite senza diabete e con diabete, entro sesso
Step9_Pseudobulk_v8/Check_Concordance_MAST_vs_PB_WithinSex_v8.csv;25_Concordanza_MAST_vs_donatore_entro_sesso.csv;Quanti geni MAST reggono a livello di donatore
Step9_Pseudobulk_v8/Check_Concordance_MAST_vs_PB_FvsM_v8.csv;26_Concordanza_MAST_vs_donatore_F_vs_M.csv;Come sopra per il confronto fra i sessi
Pseudobulk_Interaction_Summary_v7.csv;27_Interazione_PBMC_intero.csv;Interazione sesso x condizione sul campione intero (27 donatori e 21 senza diabetici)
Step9_Pseudobulk_v8/FigMain_v8_WithinSex_DEGcounts_PB.pdf;30_FIG_geni_parodontite_entro_sesso.pdf;Figura del risultato principale (livello donatore)
Step9_Pseudobulk_v8/Fig2A_v8_Heatmap_TopSexGenes_AllGenes.pdf;31_FIG_2A_geni_F_vs_M_tutti.pdf;Heatmap dei geni piu diversi fra i sessi
Step9_Pseudobulk_v8/Fig2A_v8_Heatmap_TopSexGenes_AutosomalOnly.pdf;32_FIG_2A_geni_F_vs_M_solo_autosomici.pdf;Come sopra, solo autosomici
Step9_Pseudobulk_v8/Fig2B_v8_WithinSex_PB_fill-DiseaseDirection.pdf;33_FIG_2B_top15_parodontite_entro_sesso.pdf;Bubble plot corretto (attenzione: i geni femminili in testa sono una firma tecnica, vedi revisione)
Step9_Pseudobulk_v8/Fig2C_v8_DivergingBar_SexDEG_PB.pdf;34_FIG_2C_geni_F_vs_M_per_tipo_cellulare.pdf;Barre divergenti al posto del Venn
Step9_Pseudobulk_v8/Fig2C_v8_Overlap_WithinSex_PB.pdf;35_FIG_2C_geni_condivisi_fra_i_sessi.pdf;Geni di malattia solo F, solo M, condivisi
Step10_PCA_v8/FigFinal_PCA_SexByCondition_v8.pdf;40_FIG_PCA_donatori.pdf;PCA per donatore, geni autosomici, indipendente dalla composizione
Step10_PCA_v8/PCA_centroid_distance_tests_v8.csv;41_PCA_test_distanze.csv;Distanza F-M nei sani e nella parodontite con test per permutazione
CellChat_Exclusivity_Stability_v7.csv;50_CellChat_stabilita_vie_esclusive.csv;Quante volte su 10 ogni via risulta solo F, solo M o condivisa
Fig12_CellChat_RankNet.pdf;51_FIG_CellChat_flusso_relativo.pdf;Flusso di informazione F vs M
CellChat_DonorLevel_v8/CC_SUMMARY_counts_v8.csv;52_CellChat_DONATORE_riassunto.csv;CellChat per donatore (script 12): quante vie e coppie mittente-ricevente differiscono F vs M nei sani e nei malati
CellChat_DonorLevel_v8/CC_PCA_FM_distance_tests_v8.csv;53_CellChat_DONATORE_PCA_test.csv;CellChat per donatore: distanza F-M sul profilo di tutte le vie con test per permutazione
CellChat_DonorLevel_v8/CC_pathway_tests_v8.csv;54_CellChat_DONATORE_test_per_via.csv;CellChat per donatore: tutti i test via per via (con e senza lotto)
CellChat_DonorLevel_v8/CC_Fig1_PCA_donors_all_pathways.pdf;55_FIG_CellChat_DONATORE_PCA.pdf;PCA dei donatori sul profilo di comunicazione (nessuna via scelta a priori)
CellChat_DonorLevel_v8/CC_Fig2_Heatmap_all_pathways_clustered.pdf;56_FIG_CellChat_DONATORE_heatmap.pdf;Tutte le vie per tutti i donatori, ordinate per somiglianza
CellChat_DonorLevel_v8/CC_Fig3_FvsM_per_pathway_Healthy_vs_Perio.pdf;57_FIG_CellChat_DONATORE_FvsM_per_via.pdf;Differenza F vs M di ogni via, sani e malati affiancati
CellChat_DonorLevel_v8/CC_Fig4_Sender_Receiver_FvsM.pdf;58_FIG_CellChat_DONATORE_mittente_ricevente.pdf;Differenza F vs M per coppia di tipi cellulari
Inflammatory_Dimorphism_v8/INF_flattening_tests_v8.csv;70_INFIAMMAZIONE_test_appiattimento.csv;Script 14: differenza F-M nei programmi infiammatori, sani contro parodontite, con permutazioni e analisi di sensibilita
Inflammatory_Dimorphism_v8/INF_who_moves_v8.csv;71_INFIAMMAZIONE_chi_si_muove.csv;Script 14: malati-sani nelle donne e negli uomini per i programmi piu alti nelle donne sane
Inflammatory_Dimorphism_v8/INF_CellChat_inflammatory_pathways_tests_v8.csv;72_INFIAMMAZIONE_CellChat_vie_infiammatorie.csv;Script 14: stessa domanda sulle sole vie CellChat di citochine e chemochine
Inflammatory_Dimorphism_v8/INF_Fig1_heatmap_FM.pdf;73_FIG_INFIAMMAZIONE_heatmap_FM.pdf;Heatmap F-M dei programmi infiammatori, sani e parodontite affiancati
Inflammatory_Dimorphism_v8/INF_Fig3_who_moves.pdf;74_FIG_INFIAMMAZIONE_chi_si_muove.pdf;Medie dei gruppi: chi si muove fra sani e malati
OneK1K_Replication_v8/OK1K_SUMMARY_v8.txt;75_ONEK1K_riassunto.txt;Script 15: replicazione del dimorfismo dei sani in OneK1K (982 sani), i numeri principali in italiano
OneK1K_Replication_v8/OK1K_key_programmes_v8.csv;76_ONEK1K_MHCII_interferone_AP1.csv;Script 15: F-M per MHC-II, interferone e AP-1 in OneK1K e nella nostra coorte, tipo cellulare per tipo cellulare
OneK1K_Replication_v8/OK1K_pseudocohort_test_v8.csv;77_ONEK1K_pseudocoorti_test.csv;Script 15: la nostra D confrontata con 1000 pseudo-coorti di sani OneK1K appaiate per sesso ed eta
OneK1K_Replication_v8/OK1K_Fig2_scatter_ours_vs_OneK1K.pdf;78_FIG_ONEK1K_confronto_con_noi.pdf;F-M in OneK1K contro F-M nei nostri sani e nei nostri malati
OneK1K_Replication_v8/OK1K_Fig4_pseudocohorts_D.pdf;79_FIG_ONEK1K_pseudocoorti.pdf;Distribuzione di D nelle pseudo-coorti di soli sani e la nostra D
CellChat_CirclePlots_v8/CCC_SUMMARY_v8.txt;80_CELLCHAT_CERCHI_riassunto.txt;Script 16: quante vie di comunicazione differiscono fra donne e uomini, nei sani e nei malati (per donatore)
CellChat_CirclePlots_v8/CCC_selected_for_plots_v8.csv;81_CELLCHAT_CERCHI_disegnati.csv;Script 16: vie disegnate, perche' (via o freccia), statistiche e frecce significative
CellChat_CirclePlots_v8/plots_FDR05/CCC_TAVOLA_riassuntiva.pdf;82_FIG_CELLCHAT_CERCHI_FDR05.pdf;Script 16: cerchi delle differenze donne-uomini con FDR < 0,05 (manca se nessuna via e' significativa)
CellChat_CirclePlots_v8/plots_P05_esplorativo/CCC_TAVOLA_riassuntiva.pdf;83_FIG_CELLCHAT_CERCHI_esplorativi_P05.pdf;Script 16: cerchi con P nominale < 0,05, solo esplorativi
Manuscript_Results_Summary_v8.xlsx;60_Riassunto_numeri_per_il_manoscritto.xlsx;Excel leggero con i numeri chiave: prima quelli a livello di donatore poi MAST come confronto (script 11)
', sep = ";", stringsAsFactors = FALSE, strip.white = TRUE)
src <- file.path(RES, idx$da)
idx$trovato <- file.exists(src)
ok <- file.copy(src[idx$trovato], file.path(OUT, idx$nuovo_nome[idx$trovato]), overwrite = TRUE)
idx$aggiornato_il <- ifelse(idx$trovato, format(file.mtime(src), "%Y-%m-%d %H:%M"), NA)
write.csv(idx[, c("nuovo_nome", "cosa_contiene", "trovato", "aggiornato_il", "da")], file.path(OUT, "00_INDICE.csv"), row.names = FALSE)
message("Copiati ", sum(ok), " file su ", nrow(idx), " in: ", OUT)
if (any(!idx$trovato)) { message("Non trovati (script non ancora eseguito o file non prodotto):"); message(paste0("  - ", idx$da[!idx$trovato], collapse = "\n")) }
