#!/bin/sh
# Fase 1 inteira, retomável: cada passo pula o que já está gravado. Uso: sh rodar.sh [python]
# Cerca de 1 h 30 min com 4 núcleos.
set -e
cd "$(dirname "$0")"
PY=${1:-../../../.venv/bin/python}
passo() { echo "== $* ($(date -u +%H:%M:%S))"; "$PY" "$@"; }
passo s2_abf.py
passo s1_desvio.py
passo s2_prior.py
passo s2_susie.py
passo s2_susie.py conferir
passo s1_desvio.py susie
passo s1_bateria.py gerar
passo s1_bateria.py avaliar
passo s1_bateria.py confirmar
echo "== oraculo.py exportar ($(date -u +%H:%M:%S))"
PASTA=$("$PY" oraculo.py exportar)            # respeita SIM_FUMACA
echo "== oraculo.R ($(date -u +%H:%M:%S))"
Rscript oraculo.R "$PASTA"
passo oraculo.py conferir
echo "== fim ($(date -u +%H:%M:%S))"
