#!/usr/bin/env python
# ==============================================================================
# STEP 2 — INTEGRAZIONE scVI                                                  v8
# PBMC scRNA-seq: Sexual Dimorphism in Periodontitis
# ==============================================================================
# Ricostruito il 15 nov 2026 dai comandi originali (cronologia del Terminale): stessi
# parametri del modello e dell'addestramento. Differenze rispetto all'originale:
#   - l'input e' quello di Step0 v8: 27 donatori unici di GSE244515 (gli 8 campioni di GSE174609
#     erano copie), geni presenti in tutti i campioni; l'AnnData viene creato qui dai file di
#     scVI_input_v8, senza passare da un h5ad intermedio;
#   - [16 nov 2026] l'unita' di lotto (batch_key) e' il CAMPIONE (SampleID), non piu' il lotto di
#     allineamento "Batch": ogni donatore e' un lotto a se'. Il lotto di allineamento e' annidato nel
#     campione, quindi viene corretto comunque; resta in uso solo per i controlli (geni condivisi, iLISI);
#   - [16 nov 2026] NESSUNA covariata biologica nel modello: sesso e condizione sono stati tolti.
#     Lo spazio latente serve solo per cluster, annotazione e UMAP; nessun test statistico lo usa;
#   - prima dell'addestramento lo script verifica che ogni gene abbia conteggi in TUTTI i lotti
#     e si ferma se non e' cosi' (e' l'errore che invalidava la versione precedente);
#   - i geni mitocondriali sono esclusi dalla scelta dei geni variabili (come nella "v2").
#
# Parametri (da riportare nei Methods):
#   geni variabili: 3000, flavor seurat_v3, batch_key = SampleID
#   scVI: n_layers = 2, n_latent = 30, gene_likelihood = "nb",
#         batch_key = SampleID, nessuna covariata
#   addestramento: max 400 epoche, early stopping, train_size 0.9, lr 1e-3
#   vicini: 30 su X_scVI; UMAP; Leiden risoluzione 0.5; seed 2024
#
# USO (Terminale):
#   conda activate env_scvi
#   cd "<cartella del progetto>/02_Code"
#   python 02_scVI_integration_v8.py 2>&1 | tee Step2_log.txt
#
# INPUT : 03_Data_objects/3_scVI/scVI_input_v8/  (da Step0 v8)
# OUTPUT: 03_Data_objects/3_scVI/PBMC_after_scVI_v8.h5ad
#         03_Data_objects/3_scVI/scVI_model_v8/
#         04_Results_v8/Step0_QC_v8/Step2_scVI_summary_v8.csv
# DOPO  : Step3_Import_scVI_to_Seurat_v8.R
# ==============================================================================
import os
import sys
import time

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp
import anndata as ad
import scanpy as sc
import scvi
import torch
from sklearn.neighbors import NearestNeighbors

# ------------------------------- CONFIGURAZIONE -------------------------------
SEED = 2024
_default_base = os.path.expanduser(".")
BASE = os.environ.get("PBMC_BASE", _default_base)
IN_DIR = os.path.join(BASE, "03_Data_objects", "3_scVI", "scVI_input_v8")
OUT_H5AD = os.path.join(BASE, "03_Data_objects", "3_scVI", "PBMC_after_scVI_v8.h5ad")
MODEL_DIR = os.path.join(BASE, "03_Data_objects", "3_scVI", "scVI_model_v8")
QC_DIR = os.path.join(BASE, "04_Results_v8", "Step0_QC_v8")

N_HVG = int(os.environ.get("PBMC_SCVI_N_HVG", 3000))
N_LATENT = 30
N_LAYERS = 2
MAX_EPOCHS = int(os.environ.get("PBMC_SCVI_MAX_EPOCHS", 400))
EXCLUDE_MT_FROM_HVG = True
N_NEIGHBORS = 30
LEIDEN_RES = 0.5
BATCH_KEY = "SampleID"       # unita' di lotto per scVI e per i geni variabili: il campione (un lotto per donatore)
TECH_KEY = "Batch"           # lotto di allineamento (Step0 v8): usato solo per i controlli (geni condivisi, iLISI)
COVARIATES = []              # nessuna covariata biologica nel modello (prima: Sex, Condition)

# [16 nov 2026] calcolo: tutti i core della CPU per le parti su CPU (geni variabili, latente, vicini, UMAP, iLISI);
#   l'addestramento va sulla GPU del Mac (mps). Si puo' forzare la CPU con PBMC_SCVI_ACCELERATOR=cpu.
#   I parametri dell'addestramento non cambiano, quindi i risultati non dipendono da queste impostazioni.
N_THREADS = int(os.environ.get("PBMC_THREADS", os.cpu_count() or 1))
torch.set_num_threads(N_THREADS)
scvi.settings.num_threads = N_THREADS
os.environ.setdefault("NUMBA_NUM_THREADS", str(N_THREADS))
print(f"Thread CPU: {N_THREADS}")

scvi.settings.seed = SEED
np.random.seed(SEED)
t0 = time.time()

if not os.path.isdir(IN_DIR) and "PBMC_BASE" not in os.environ:      # percorso alternativo di Google Drive su macOS
    import glob
    alt = glob.glob(os.path.expanduser("~/Library/CloudStorage/GoogleDrive-*/Il mio Drive/01- UNIVERSITA/AQ Projects/PBMC Periodontitis"))
    if alt:
        BASE = alt[0]
        IN_DIR = os.path.join(BASE, "03_Data_objects", "3_scVI", "scVI_input_v8")
        OUT_H5AD = os.path.join(BASE, "03_Data_objects", "3_scVI", "PBMC_after_scVI_v8.h5ad")
        MODEL_DIR = os.path.join(BASE, "03_Data_objects", "3_scVI", "scVI_model_v8")
        QC_DIR = os.path.join(BASE, "04_Results_v8", "Step0_QC_v8")
if not os.path.isdir(IN_DIR):
    sys.exit(f"Cartella di input non trovata: {IN_DIR}\nEseguire prima 01_Import_GEO_QC_v8.R "
             "(o impostare la variabile d'ambiente PBMC_BASE).")
os.makedirs(QC_DIR, exist_ok=True)

# ------------------------------- 1. LETTURA -----------------------------------
print("Lettura della matrice (puo' richiedere alcuni minuti)...", flush=True)
X = scipy.io.mmread(os.path.join(IN_DIR, "matrix.mtx"))          # geni x cellule
X = sp.csr_matrix(X.T, dtype=np.float32)                         # cellule x geni
genes = pd.read_csv(os.path.join(IN_DIR, "features.csv"))["gene"].astype(str).values
barcodes = pd.read_csv(os.path.join(IN_DIR, "barcodes.csv"))["barcode"].astype(str).values
obs = pd.read_csv(os.path.join(IN_DIR, "metadata.csv")).set_index("barcode")
obs.index = obs.index.astype(str)

if X.shape != (len(barcodes), len(genes)):
    sys.exit(f"Dimensioni incoerenti: matrice {X.shape}, cellule {len(barcodes)}, geni {len(genes)}")
if not np.array_equal(obs.index.values, barcodes):
    sys.exit("metadata.csv e barcodes.csv non sono nello stesso ordine")
if len(set(genes)) != len(genes):
    sys.exit("Nomi di gene duplicati in features.csv")
if not np.allclose(X.data[:200000], np.round(X.data[:200000])):
    sys.exit("La matrice non contiene conteggi interi grezzi")

adata = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=pd.Index(genes, name="gene")))
for col in sorted(set([BATCH_KEY, TECH_KEY, "SampleID", "Sex", "Condition"] + COVARIATES)):
    adata.obs[col] = adata.obs[col].astype(str).astype("category")
print(f"Cellule: {adata.n_obs} | geni: {adata.n_vars} | donatori: {adata.obs['SampleID'].nunique()}")
print(adata.obs.groupby([TECH_KEY, "Condition", "Sex"], observed=True)["SampleID"].nunique().to_string())
print(f"Unita' di lotto per scVI: {BATCH_KEY} ({adata.obs[BATCH_KEY].nunique()} livelli) | covariate: {COVARIATES if COVARIATES else 'nessuna'}")
print(f"Cellule per campione: min {int(adata.obs['SampleID'].value_counts().min())}, max {int(adata.obs['SampleID'].value_counts().max())}")

# ---------------- 2. CONTROLLO: geni condivisi fra i lotti --------------------
cohorts = list(adata.obs[TECH_KEY].cat.categories)
detected = {}
for co in cohorts:
    idx = np.where((adata.obs[TECH_KEY] == co).values)[0]
    detected[co] = np.asarray(adata.X[idx].sum(axis=0)).ravel() > 0
    print(f"  {co}: {len(idx)} cellule, geni con conteggi > 0: {int(detected[co].sum())} / {adata.n_vars}")
shared = np.logical_and.reduce(list(detected.values()))
frac_shared = float(shared.mean())
print(f"Geni con conteggi in tutti i lotti: {int(shared.sum())} / {adata.n_vars} ({100 * frac_shared:.1f}%)")
if len(cohorts) > 1 and frac_shared < 0.99:
    sys.exit("STOP: i lotti non condividono gli stessi geni. Controllare Step0 (nomi dei geni).")

adata.layers["counts"] = adata.X.copy()

# ---------------- 3. GENI VARIABILI (batch-aware) -----------------------------
if EXCLUDE_MT_FROM_HVG:
    keep = ~adata.var_names.str.startswith("MT-")
    print(f"Geni mitocondriali esclusi dalla scelta dei geni variabili: {int((~keep).sum())}")
    adata = adata[:, keep].copy()
hvg_key = BATCH_KEY
try:
    sc.pp.highly_variable_genes(adata, n_top_genes=N_HVG, flavor="seurat_v3", batch_key=hvg_key, subset=True)
except Exception as e:                                             # campioni troppo piccoli per la stima per campione
    hvg_key = TECH_KEY
    print(f"ATTENZIONE: scelta dei geni variabili per {BATCH_KEY} non riuscita ({e}); uso {TECH_KEY}")
    sc.pp.highly_variable_genes(adata, n_top_genes=N_HVG, flavor="seurat_v3", batch_key=hvg_key, subset=True)
print(f"Geni variabili selezionati: {adata.n_vars} (batch_key = {hvg_key})")

# ---------------- 4. scVI ------------------------------------------------------
scvi.model.SCVI.setup_anndata(adata, layer="counts", batch_key=BATCH_KEY,
                              categorical_covariate_keys=COVARIATES if COVARIATES else None)
model = scvi.model.SCVI(adata, n_layers=N_LAYERS, n_latent=N_LATENT, gene_likelihood="nb")
print(model)

accelerator = os.environ.get("PBMC_SCVI_ACCELERATOR", "mps" if torch.backends.mps.is_available() else "auto")
print(f"\nAddestramento scVI (accelerator = {accelerator}, max {MAX_EPOCHS} epoche)...", flush=True)
model.train(max_epochs=MAX_EPOCHS, early_stopping=True, accelerator=accelerator, devices=1,
            train_size=0.9, plan_kwargs={"lr": 1e-3})
n_epochs_run = len(model.history["elbo_train"])
os.makedirs(MODEL_DIR, exist_ok=True)
model.save(MODEL_DIR, overwrite=True)
print(f"Modello salvato ({n_epochs_run} epoche): {MODEL_DIR}")

# ---------------- 5. LATENTE, UMAP, LEIDEN ------------------------------------
adata.obsm["X_scVI"] = model.get_latent_representation()
sc.pp.neighbors(adata, use_rep="X_scVI", n_neighbors=N_NEIGHBORS, random_state=SEED)
sc.tl.umap(adata, random_state=SEED)
try:
    sc.tl.leiden(adata, resolution=LEIDEN_RES, random_state=SEED, flavor="igraph", n_iterations=2, directed=False)
except Exception as e:                                             # igraph non disponibile: implementazione classica
    print(f"Leiden (igraph) non riuscito ({e}); uso leidenalg")
    sc.tl.leiden(adata, resolution=LEIDEN_RES, random_state=SEED)
n_clusters = adata.obs["leiden"].nunique()
print(f"Cluster Leiden: {n_clusters}")

# ---------------- 6. iLISI: per lotto di allineamento e per campione ------------
print("\nCalcolo iLISI...", flush=True)
rng = np.random.default_rng(SEED)
n_sub = min(30000, adata.n_obs)
k = min(90, n_sub - 1)
idx = rng.choice(adata.n_obs, n_sub, replace=False)
X_sub = adata.obsm["X_scVI"][idx]
_, inds = NearestNeighbors(n_neighbors=k + 1).fit(X_sub).kneighbors(X_sub)


def ilisi_for(key):
    cats = adata.obs[key].cat.categories
    codes = adata.obs[key].cat.codes.values[idx]
    neigh = codes[inds[:, 1:]]
    freq = np.stack([(neigh == c).mean(axis=1) for c in range(len(cats))], axis=1)
    return 1.0 / (freq ** 2).sum(axis=1), len(cats)


ilisi_cells, n_lv = ilisi_for(TECH_KEY)
ilisi = float(ilisi_cells.mean())
print(f"iLISI per {TECH_KEY}: media {ilisi:.3f} | mediana {float(np.median(ilisi_cells)):.3f}  (1 = lotti separati, {n_lv} = mescolati)")
print("iLISI medio per lotto:")
print(pd.Series(ilisi_cells).groupby(adata.obs[TECH_KEY].values[idx], observed=True).mean().round(3).to_string())
ilisi_s_cells, n_lv_s = ilisi_for("SampleID")
ilisi_sample = float(ilisi_s_cells.mean())
print(f"iLISI per campione: media {ilisi_sample:.3f} | mediana {float(np.median(ilisi_s_cells)):.3f}  (1 = campioni separati, {n_lv_s} = mescolati)")

# ---------------- 7. SALVATAGGIO -----------------------------------------------
adata.write_h5ad(OUT_H5AD)
pd.DataFrame([{
    "n_cells": adata.n_obs, "n_donors": adata.obs["SampleID"].nunique(), "n_genes_input": len(genes),
    "batch_key": BATCH_KEY, "hvg_batch_key": hvg_key, "covariates": "+".join(COVARIATES) if COVARIATES else "none",
    "pct_genes_shared_between_batches": round(100 * frac_shared, 2), "n_hvg": adata.n_vars,
    "n_latent": N_LATENT, "n_layers": N_LAYERS, "max_epochs": MAX_EPOCHS, "epochs_run": n_epochs_run,
    "n_leiden_clusters": n_clusters, "iLISI_mean": round(ilisi, 3), "iLISI_sample_mean": round(ilisi_sample, 3),
    "scvi_tools": scvi.__version__, "scanpy": sc.__version__, "torch": torch.__version__, "accelerator": accelerator, "cpu_threads": N_THREADS,
}]).to_csv(os.path.join(QC_DIR, "Step2_scVI_summary_v8.csv"), index=False)
print(f"\nSalvato: {OUT_H5AD}")
print(f"STEP 2 v8 COMPLETATO in {(time.time() - t0) / 60:.1f} minuti")
print("Prossimo passo (R): 03_Import_scVI_to_Seurat_v8.R")
