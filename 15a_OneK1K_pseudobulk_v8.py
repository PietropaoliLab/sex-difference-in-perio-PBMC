#!/usr/bin/env python3
# ==============================================================================
# 15a — ONEK1K: SCARICAMENTO E PSEUDOBULK PER DONATORE x TIPO CELLULARE          v8
# ==============================================================================
# Perche': nella nostra coorte i sani sono 11 (4 donne). Per capire se le differenze donne-uomini che
# vediamo nei sani sono reali, le cerchiamo in un atlante esterno di persone sane: OneK1K
# (Yazar et al., Science 2022; 1,27 milioni di PBMC, 982 donatori, 10x 3').
# Dati: CELLxGENE, collezione dde06e0f-ab3b-46be-96a2-a8082383c4a1 (indicata nella sezione
# "Data and materials availability" dell'articolo); stessi dati anche in GEO GSE196830.
#
# Cosa fa questo script (Python, ambiente env_scvi o qualunque ambiente con numpy/pandas/scipy/h5py):
#  1. Trova e scarica il file .h5ad di OneK1K (circa 4-5 GB), FUORI da Google Drive.
#     Ordine dei tentativi: (a) file gia' presente (variabile ONEK1K_H5AD o cartella ONEK1K_DIR);
#     (b) API pubblica di CELLxGENE Discover (nessuna registrazione); (c) pacchetto cellxgene_census, se installato.
#     Se nessuno funziona, stampa le istruzioni per scaricarlo a mano dal sito.
#  2. Legge il file a blocchi (non serve caricarlo tutto in memoria) e usa i CONTEGGI GREZZI
#     (raw/X se presente, altrimenti X o layers/counts, verificando che siano numeri interi).
#  3. Converte le etichette cellulari di OneK1K nei nostri 7 tipi (quelli di SingleR/Monaco dello script 04):
#     B cells, CD4+ T cells, CD8+ T cells, Dendritic cells, Monocytes, NK cells, T cells.
#     La tabella di conversione viene salvata per controllo (OneK1K_celltype_mapping_v8.csv) e si puo'
#     sostituire con una propria (variabile ONEK1K_CT_MAP: csv con colonne onek1k_label, our_celltype).
#  4. Somma i conteggi per donatore x tipo cellulare (pseudobulk, come lo script 05).
#
# OUTPUT in ONEK1K_DIR/pseudobulk_v8/ (letti dallo script 15b):
#   counts_<tipo>.mtx.gz  geni x donatori (Matrix Market, interi)   donors_<tipo>.txt  colonne della matrice
#   genes.txt             simboli dei geni (righe di tutte le matrici)
#   donors.csv            donatore, sesso, eta', pool (se presente), cellule totali
#   cells_per_donor_celltype.csv, OneK1K_celltype_mapping_v8.csv, run_info.json
#
# USO (Terminale del Mac):
#   conda activate env_scvi
#   python "15a_OneK1K_pseudobulk_v8.py"
# Variabili facoltative:
#   ONEK1K_DIR   cartella per il file grande e il pseudobulk (predefinita data/OneK1K)
#   ONEK1K_H5AD  percorso di un .h5ad gia' scaricato
#   ONEK1K_CELLTYPE_COL  colonna delle etichette cellulari (predefinita: cell_type)
#   ONEK1K_CT_MAP        csv di conversione etichette personalizzata
# Tempo: download 10-40 minuti secondo la connessione; lettura e somma 10-20 minuti; RAM 6-10 GB.
# ==============================================================================
import gzip
import json
import os
import re
import sys
import time
import urllib.request

import h5py
import numpy as np
import pandas as pd
import scipy
import scipy.io
import scipy.sparse as sp

COLLECTION_ID = "dde06e0f-ab3b-46be-96a2-a8082383c4a1"
COLLECTION_DOI = "10.1126/science.abf3041"
CURATION_API = f"https://api.cellxgene.cziscience.com/curation/v1/collections/{COLLECTION_ID}"
DATA_DIR = os.path.expanduser(os.environ.get("ONEK1K_DIR", "data/OneK1K"))
OUT_DIR = os.path.join(DATA_DIR, "pseudobulk_v8")
CT_COL = os.environ.get("ONEK1K_CELLTYPE_COL", "cell_type")
CHUNK = int(os.environ.get("ONEK1K_CHUNK", "50000"))
os.makedirs(OUT_DIR, exist_ok=True)

OUR_TYPES = ["B cells", "CD4+ T cells", "CD8+ T cells", "Dendritic cells", "Monocytes", "NK cells", "T cells"]
# Regole in ordine: vince la prima che corrisponde. None = esclusa (non e' uno dei nostri 7 tipi).
RULES = [
    (r"erythro|platelet|megakaryocyte|progenitor|stem cell|precursor|unknown|doublet|innate lymphoid|macrophage|neutrophil|basophil|mast cell", None),
    (r"dendritic", "Dendritic cells"),
    (r"monocyte", "Monocytes"),
    (r"natural killer t|\bnkt\b|nk t cell", "T cells"),
    (r"natural killer|\bnk cell", "NK cells"),
    (r"b cell|plasmablast|plasma cell", "B cells"),
    (r"cd4|regulatory t|t-helper|helper t", "CD4+ T cells"),
    (r"cd8", "CD8+ T cells"),
    (r"gamma-delta|gamma delta|mucosal invariant|\bmait\b|double negative|double-negative|t cell", "T cells"),
]


def log(msg):
    print(time.strftime("%H:%M:%S"), msg, flush=True)


# ------------------------------ 1. TROVARE IL FILE ----------------------------
def h5ad_ok(path):
    try:
        with h5py.File(path, "r") as f:
            return "obs" in f and ("X" in f or "raw" in f)
    except Exception:
        return False


def urls_from_curation_api():
    """Dataset H5AD della collezione OneK1K secondo l'API pubblica di CELLxGENE Discover."""
    req = urllib.request.Request(CURATION_API, headers={"Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=120) as r:
        js = json.load(r)
    out = []
    for d in js.get("datasets", []):
        for a in d.get("assets", []) or []:
            url = a.get("url", "")
            if str(a.get("filetype", "")).upper() == "H5AD" or url.endswith(".h5ad"):
                out.append(dict(title=d.get("title"), dataset_id=d.get("dataset_id"), cell_count=d.get("cell_count") or 0,
                                url=url, filesize=a.get("filesize")))
    return sorted(out, key=lambda x: -int(x["cell_count"] or 0))


def download(url, dest):
    """Scarica con ripresa (se si interrompe, rilanciando lo script riparte da dove era arrivato)."""
    part = dest + ".part"
    done = os.path.getsize(part) if os.path.exists(part) else 0
    req = urllib.request.Request(url, headers={"Range": f"bytes={done}-"} if done else {})
    with urllib.request.urlopen(req, timeout=300) as r:
        if done and r.status != 206:      # il server non accetta la ripresa: si ricomincia
            done = 0
        total = done + int(r.headers.get("Content-Length", 0))
        with open(part, "ab" if done else "wb") as fh:
            t0, last = time.time(), 0
            while True:
                buf = r.read(8 << 20)
                if not buf:
                    break
                fh.write(buf)
                done += len(buf)
                if time.time() - last > 15:
                    last = time.time()
                    log(f"  scaricati {done / 1e9:.2f} / {total / 1e9:.2f} GB ({done / max(time.time() - t0, 1) / 1e6:.1f} MB/s)")
    os.replace(part, dest)


def locate_h5ad():
    env = os.environ.get("ONEK1K_H5AD")
    if env:
        env = os.path.expanduser(env)
        if not h5ad_ok(env):
            sys.exit(f"ONEK1K_H5AD indica {env}, ma il file non esiste o non e' un .h5ad leggibile.")
        return env, {"source": "ONEK1K_H5AD", "path": env}
    local = [os.path.join(DATA_DIR, f) for f in os.listdir(DATA_DIR) if f.endswith(".h5ad")]
    local = [f for f in local if h5ad_ok(f)]
    if local:
        log(f"Uso il file gia' presente: {local[0]}")
        return local[0], {"source": "local", "path": local[0]}
    # (b) API CELLxGENE Discover
    try:
        log(f"Cerco OneK1K nell'API di CELLxGENE (collezione {COLLECTION_ID}) ...")
        cands = urls_from_curation_api()
        for c in cands:
            log(f"  trovato: {c['title']} | dataset {c['dataset_id']} | {c['cell_count']} cellule | {c['url']}")
        if cands:
            c = cands[0]
            dest = os.path.join(DATA_DIR, f"OneK1K_{c['dataset_id']}.h5ad")
            log(f"Scarico {c['url']} -> {dest}")
            download(c["url"], dest)
            if h5ad_ok(dest):
                return dest, {"source": "CELLxGENE curation API", **c}
    except Exception as e:
        log(f"  API CELLxGENE non raggiungibile o risposta inattesa: {e!r}")
    # (c) cellxgene_census
    try:
        import cellxgene_census
        log("Provo con cellxgene_census ...")
        with cellxgene_census.open_soma(census_version="stable") as census:
            ds = census["census_info"]["datasets"].read().concat().to_pandas()
        sel = ds[(ds.collection_id == COLLECTION_ID) | ds.collection_doi.astype(str).str.contains("abf3041")]
        if len(sel):
            sel = sel.sort_values("dataset_total_cell_count", ascending=False).iloc[0]
            dest = os.path.join(DATA_DIR, f"OneK1K_{sel.dataset_id}.h5ad")
            log(f"  dataset {sel.dataset_id}: {sel.dataset_title} ({sel.dataset_total_cell_count} cellule) -> {dest}")
            cellxgene_census.download_source_h5ad(sel.dataset_id, to_path=dest)
            if h5ad_ok(dest):
                return dest, {"source": "cellxgene_census", "dataset_id": sel.dataset_id, "title": sel.dataset_title,
                              "cell_count": int(sel.dataset_total_cell_count)}
    except ImportError:
        log("  cellxgene_census non installato (facoltativo: pip install cellxgene-census)")
    except Exception as e:
        log(f"  cellxgene_census non ha funzionato: {e!r}")
    sys.exit(
        "\nNon sono riuscito a scaricare OneK1K in automatico. Scaricalo a mano:\n"
        f"  1. apri https://cellxgene.cziscience.com/collections/{COLLECTION_ID}\n"
        "  2. accanto al dataset (circa 1,25 milioni di cellule) clicca l'icona di download e scegli il formato .h5ad\n"
        f"  3. salva il file in {DATA_DIR} (oppure indica il percorso con ONEK1K_H5AD) e rilancia questo script.\n")


# ------------------------------ 2. LETTURA ------------------------------------
def read_column(g, name):
    """Legge una colonna di obs/var scritta da anndata (categoriale o semplice)."""
    x = g[name]
    if isinstance(x, h5py.Group) and "values" in x:     # nullable-string/integer/boolean (anndata >= 0.10)
        v = x["values"][:]
        v = np.array([s.decode() if isinstance(s, bytes) else s for s in v], dtype=object) if v.dtype.kind in ("S", "O") else v.astype(object)
        if "mask" in x:
            v[x["mask"][:].astype(bool)] = None
        return v
    if isinstance(x, h5py.Group):                       # categoriale (anndata >= 0.8)
        codes = x["codes"][:]
        cats = x["categories"][:]
        cats = np.array([c.decode() if isinstance(c, bytes) else c for c in cats], dtype=object)
        out = np.empty(len(codes), dtype=object)
        ok = codes >= 0
        out[ok] = cats[codes[ok]]
        out[~ok] = None
        return out
    v = x[:]
    if v.dtype.kind in ("S", "O"):
        return np.array([s.decode() if isinstance(s, bytes) else s for s in v], dtype=object)
    if "__categories" in g and name in g["__categories"]:   # formato vecchio di anndata
        cats = np.array([c.decode() if isinstance(c, bytes) else c for c in g["__categories"][name][:]], dtype=object)
        return np.where(v >= 0, cats[np.clip(v, 0, None)], None)
    return v


def read_frame(g, cols=None):
    idx_name = g.attrs.get("_index", "_index")
    idx = read_column(g, idx_name)
    names = [k for k in g.keys() if k not in (idx_name, "__categories")]
    if cols is not None:
        names = [c for c in names if c in cols]
    return pd.DataFrame({c: read_column(g, c) for c in names}, index=pd.Index(idx.astype(str)))


def matrix_info(node):
    if isinstance(node, h5py.Dataset):
        return "dense", node.shape
    enc = node.attrs.get("encoding-type", node.attrs.get("h5sparse_format", ""))
    enc = enc.decode() if isinstance(enc, bytes) else str(enc)
    shape = tuple(node.attrs.get("shape", node.attrs.get("h5sparse_shape")))
    return ("csr" if "csr" in enc else "csc" if "csc" in enc else enc), shape


def looks_integer(node):
    kind, _ = matrix_info(node)
    v = node["data"][: min(200000, node["data"].shape[0])] if kind in ("csr", "csc") else node[: min(2000, node.shape[0])]
    v = np.asarray(v).ravel()
    v = v[v != 0]
    return v.size > 0 and np.all(np.abs(v - np.round(v)) < 1e-6) and v.max() > 1


def pick_counts(f):
    for key, var_key in (("raw/X", "raw/var"), ("layers/counts", "var"), ("X", "var")):
        if key in f and looks_integer(f[key]):
            return key, var_key
    sys.exit("Non trovo conteggi grezzi (numeri interi) in raw/X, layers/counts o X.")


def map_celltype(label, custom):
    if label is None or (isinstance(label, float) and np.isnan(label)):
        return None
    if custom is not None:
        return custom.get(label)
    s = str(label).lower()
    for pat, target in RULES:
        if re.search(pat, s):
            return target
    return None


def parse_age(obs):
    for c in ("age", "Age", "donor_age", "age_years"):
        if c in obs.columns:
            v = pd.to_numeric(pd.Series(obs[c]), errors="coerce")
            if v.notna().mean() > 0.9:
                return v.values, c
    if "development_stage" in obs.columns:
        v = pd.Series(obs["development_stage"]).astype(str).str.extract(r"(\d+)[- ]year")[0]
        return pd.to_numeric(v, errors="coerce").values, "development_stage"
    return np.full(len(obs), np.nan), None


def main():
    t0 = time.time()
    path, src = locate_h5ad()
    log(f"File: {path} ({os.path.getsize(path) / 1e9:.2f} GB)")
    with h5py.File(path, "r") as f:
        obs_cols = [k for k in f["obs"].keys() if k not in ("__categories", f["obs"].attrs.get("_index", "_index"))]
        log(f"Colonne di obs: {', '.join(obs_cols)}")
        if CT_COL not in obs_cols:
            sys.exit(f"Colonna {CT_COL} assente. Indica quella giusta con ONEK1K_CELLTYPE_COL.")
        pool_col = next((c for c in ("pool_number", "pool", "Pool", "sample_pool", "batch", "library_id") if c in obs_cols), None)
        want = {"donor_id", "sex", CT_COL, "development_stage", "age", "Age", "donor_age", "disease", "assay"} | ({pool_col} if pool_col else set())
        obs = read_frame(f["obs"], want)
        counts_key, var_key = pick_counts(f)
        var = read_frame(f[var_key], {"feature_name", "gene_symbols", "gene_symbol"})
        sym_col = next((c for c in ("feature_name", "gene_symbols", "gene_symbol") if c in var.columns), None)
        symbols = (var[sym_col].astype(str).values if sym_col else var.index.values).astype(str)
        node = f[counts_key]
        kind, shape = matrix_info(node)
        log(f"Conteggi grezzi: {counts_key} ({kind}, {shape[0]} cellule x {shape[1]} geni); simboli da: {sym_col or 'indice'}")
        if shape[0] != len(obs) or shape[1] != len(symbols):
            sys.exit("Dimensioni di obs/var non coerenti con la matrice.")

        # --- metadati per cellula
        if "disease" in obs.columns:
            log(f"Malattia: {pd.Series(obs['disease']).value_counts().to_dict()}")
        sex = pd.Series(obs["sex"]).astype(str).str.lower().map({"female": "F", "male": "M", "f": "F", "m": "M"}).values
        age, age_src = parse_age(obs)
        custom = None
        if os.environ.get("ONEK1K_CT_MAP"):
            cm = pd.read_csv(os.path.expanduser(os.environ["ONEK1K_CT_MAP"]))
            custom = {r.onek1k_label: (r.our_celltype if isinstance(r.our_celltype, str) and r.our_celltype in OUR_TYPES else None)
                      for r in cm.itertuples()}
        labels = pd.Series(obs[CT_COL]).astype(object)
        lab_u = labels.dropna().unique()
        lmap = {l: map_celltype(l, custom) for l in lab_u}
        mapping = labels.value_counts().rename_axis("onek1k_label").reset_index(name="n_cells")
        mapping["our_celltype"] = mapping["onek1k_label"].map(lmap).fillna("(esclusa)")
        mapping.to_csv(os.path.join(OUT_DIR, "OneK1K_celltype_mapping_v8.csv"), index=False)
        log("Conversione etichette (controllare!):\n" + mapping.to_string(index=False))
        ct = labels.map(lmap).values
        donor = pd.Series(obs["donor_id"]).astype(str).values
        keep = pd.notna(ct) & pd.notna(sex)
        if "disease" in obs.columns:
            keep &= (pd.Series(obs["disease"]).astype(str).str.lower() == "normal").values
        log(f"Cellule usate: {keep.sum()} di {len(keep)}")

        # --- gruppi donatore x tipo
        donors_u = np.array(sorted(pd.unique(donor[keep])))
        d_idx = pd.Series(np.arange(len(donors_u)), index=donors_u)
        c_idx = {c: i for i, c in enumerate(OUR_TYPES)}
        gid = np.full(len(donor), -1, dtype=np.int64)
        gid[keep] = d_idx[donor[keep]].values * len(OUR_TYPES) + np.array([c_idx[c] for c in ct[keep]])
        n_groups = len(donors_u) * len(OUR_TYPES)
        acc = np.zeros((n_groups, shape[1]), dtype=np.float64)

        # --- somma a blocchi
        if kind == "csr":
            indptr = node["indptr"][:].astype(np.int64)
            for s in range(0, shape[0], CHUNK):
                e = min(s + CHUNK, shape[0])
                p0, p1 = indptr[s], indptr[e]
                X = sp.csr_matrix((node["data"][p0:p1], node["indices"][p0:p1], indptr[s:e + 1] - p0), shape=(e - s, shape[1]))
                g = gid[s:e]
                ok = np.nonzero(g >= 0)[0]
                if ok.size:
                    G = sp.csr_matrix((np.ones(ok.size), (g[ok], ok)), shape=(n_groups, e - s))
                    M = (G @ X).tocoo()
                    acc[M.row, M.col] += M.data
                if (s // CHUNK) % 5 == 0:
                    log(f"  cellule {e}/{shape[0]}")
        elif kind == "dense":
            for s in range(0, shape[0], CHUNK):
                e = min(s + CHUNK, shape[0])
                g = gid[s:e]
                ok = np.nonzero(g >= 0)[0]
                if ok.size:
                    G = sp.csr_matrix((np.ones(ok.size), (g[ok], ok)), shape=(n_groups, e - s))
                    acc += G @ np.asarray(node[s:e])
        else:   # csc o altro: si carica tutto (con 128 GB di RAM e' fattibile)
            import anndata as ad
            log(f"Matrice {kind}: la carico intera con anndata ...")
            a = ad.read_h5ad(path)
            X = (a.raw.X if counts_key == "raw/X" else a.layers["counts"] if counts_key == "layers/counts" else a.X)
            X = sp.csr_matrix(X)
            ok = np.nonzero(gid >= 0)[0]
            G = sp.csr_matrix((np.ones(ok.size), (gid[ok], ok)), shape=(n_groups, shape[0]))
            acc = (G @ X).toarray()

    # --- geni: simboli duplicati sommati, geni mai osservati eliminati
    if not np.allclose(acc, np.round(acc)):
        sys.exit("Somme non intere: i conteggi scelti non sono grezzi.")
    sym_u, inv = np.unique(symbols, return_inverse=True)   # np.unique ordina i simboli: le colonne vanno riordinate sempre
    A = sp.csr_matrix((np.ones(len(symbols)), (np.arange(len(symbols)), inv)), shape=(len(symbols), len(sym_u)))
    acc = (sp.csr_matrix(acc) @ A).toarray()
    nz = acc.sum(axis=0) > 0
    acc, sym_u = acc[:, nz], sym_u[nz]
    with open(os.path.join(OUT_DIR, "genes.txt"), "w") as fh:
        fh.write("\n".join(sym_u) + "\n")

    # --- conteggio cellule e tabella donatori
    ncell = np.bincount(gid[gid >= 0], minlength=n_groups)
    cpd = pd.DataFrame({"donor_id": np.repeat(donors_u, len(OUR_TYPES)), "celltype": np.tile(OUR_TYPES, len(donors_u)), "n_cells": ncell})
    cpd.to_csv(os.path.join(OUT_DIR, "cells_per_donor_celltype.csv"), index=False)
    dt = pd.DataFrame({"donor_id": donor, "sex": sex, "age": age})
    if pool_col:
        dt["pool"] = pd.Series(obs[pool_col]).astype(str).values
    dt = dt[keep]
    agg = dt.groupby("donor_id").agg(
        sex=("sex", lambda x: x.mode().iloc[0] if x.nunique() == 1 else "discordante"),
        age=("age", "first"), n_cells_total=("sex", "size"), **({"pool": ("pool", "first")} if pool_col else {}))
    agg.loc[donors_u].reset_index().to_csv(os.path.join(OUT_DIR, "donors.csv"), index=False)

    # --- matrici geni x donatori per tipo cellulare
    for ci, c in enumerate(OUR_TYPES):
        rows = np.arange(len(donors_u)) * len(OUR_TYPES) + ci
        present = ncell[rows] > 0
        if not present.any():
            log(f"{c}: nessuna cellula (tipo assente nelle etichette di OneK1K)")
            continue
        m = sp.coo_matrix(acc[rows[present]].T.astype(np.int64))
        tag = re.sub(r"[^A-Za-z0-9]+", "_", c).strip("_")
        with gzip.open(os.path.join(OUT_DIR, f"counts_{tag}.mtx.gz"), "wb") as fh:
            scipy.io.mmwrite(fh, m, field="integer")
        with open(os.path.join(OUT_DIR, f"donors_{tag}.txt"), "w") as fh:
            fh.write("\n".join(donors_u[present]) + "\n")
        log(f"{c}: {present.sum()} donatori con cellule, mediana {int(np.median(ncell[rows][present]))} cellule/donatore")

    info = dict(source=src, file=path, counts_matrix=counts_key, celltype_column=CT_COL, pool_column=pool_col, age_source=age_src,
                n_cells_file=int(shape[0]), n_cells_used=int(keep.sum()), n_donors=int(len(donors_u)), n_genes=int(len(sym_u)),
                sex_counts=agg["sex"].value_counts().to_dict(), collection_id=COLLECTION_ID, doi=COLLECTION_DOI,
                minutes=round((time.time() - t0) / 60, 1), python=sys.version.split()[0], numpy=np.__version__, scipy=scipy.__version__)
    json.dump(info, open(os.path.join(OUT_DIR, "run_info.json"), "w"), indent=2, default=str)
    log(f"15a COMPLETATO -> {OUT_DIR}\n{json.dumps(info, indent=2, default=str)}")


if __name__ == "__main__":
    main()
