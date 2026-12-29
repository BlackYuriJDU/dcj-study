#!/bin/sh
# Fase 2 inteira (S3 e S4), retomável. Uso: sh rodar_fase2.sh [python]. Cerca de 50 min com 4 núcleos.
set -e
cd "$(dirname "$0")"
PY=${1:-../../../.venv/bin/python}
passo() { echo "== $* ($(date -u +%H:%M:%S))"; "$PY" "$@"; }
passo s3_painel.py
passo s3_painel.py conferir
passo s4_n.py
echo "== oraculo_fase2.py exportar ($(date -u +%H:%M:%S))"
PASTA=$("$PY" oraculo_fase2.py exportar)       # respeita SIM_FUMACA
echo "== oraculo_fase2.R ($(date -u +%H:%M:%S))"
Rscript oraculo_fase2.R "$PASTA"
passo oraculo_fase2.py conferir
echo "== fim ($(date -u +%H:%M:%S))"
