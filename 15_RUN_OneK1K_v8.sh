#!/bin/bash
# ==============================================================================
# 15 — REPLICAZIONE ONEK1K: lancia 15a (Python) e poi 15b (R)                   v8
# USO (Terminale del Mac, dalla radice del repository: bash code/15_RUN_OneK1K_v8.sh):
#   bash 15_RUN_OneK1K_v8.sh
# Per una prova veloce (meno pseudo-coorti):  PBMC_NPSEUDO=100 PBMC_NBOOT=100 bash 15_RUN_OneK1K_v8.sh
# Il file grande di OneK1K (circa 4-5 GB) va in data/OneK1K (ONEK1K_DIR per cambiarlo).
# Il log completo viene salvato in data/OneK1K/15_run.log
# ==============================================================================
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
export ONEK1K_DIR="${ONEK1K_DIR:-data/OneK1K}"
CONDA_ENV="${CONDA_ENV:-env_scvi}"
mkdir -p "$ONEK1K_DIR"
LOG="$ONEK1K_DIR/15_run.log"
echo "Log: $LOG"
{
  echo "=== 15a pseudobulk OneK1K ($(date)) ==="
  if [ -f "$ONEK1K_DIR/pseudobulk_v8/run_info.json" ] && [ "${ONEK1K_REDO:-0}" != "1" ]; then
    echo "Pseudobulk gia' presente: salto 15a (ONEK1K_REDO=1 per rifarlo)."
  else
    conda run --no-capture-output -n "$CONDA_ENV" python "$HERE/15a_OneK1K_pseudobulk_v8.py"
  fi
  echo "=== 15b replicazione ($(date)) ==="
  Rscript "$HERE/15b_OneK1K_Replication_v8.R"
  echo "=== fine ($(date)) ==="
} 2>&1 | tee "$LOG"
