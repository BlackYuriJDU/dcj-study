#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Figura do teto: risco concentrado no 1% e tamanho do ensaio, em função da variância
de responsabilidade explicada pelo escore (R²).

Lê research/teto_herdabilidade/resultados/teto_h2.json — nenhum número é recalculado
aqui, para que a figura não possa discordar do relatório.

Uso: python3 -I figura_teto.py [saida.png]
"""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

D = Path(__file__).resolve().parents[1]
J = json.load(open(D / "resultados/teto_h2.json", encoding="utf-8"))
SAIDA = Path(sys.argv[1]) if len(sys.argv) > 1 else D / "resultados/figura_teto.png"

curva = {(d["R2"], d["q"]): d for d in J["E1_curva"]}
r2s = J["entradas"]["grade_R2"]
hoje = J["E2_r2_dos_loci_conhecidos"]["rota_a_conversao_liability"]
hoje_q1 = J["E1_hoje_r2_dos_loci_conhecidos"]["0.01"]
limiar = J["entradas"]["limiar_viabilidade"]
r2_viavel = J["E1_inversao"]["q=0.01"]["R2_viavel_100k"]

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.4))

# --- painel A: risco relativo médio no 1% de maior risco
ax1.plot(r2s, [curva[(r, 0.01)]["rr_medio"] for r in r2s], "o-", color="#2563eb",
         label="1% de maior risco")
ax1.plot(r2s, [curva[(r, 0.10)]["rr_medio"] for r in r2s], "s--", color="#7c3aed",
         label="10% de maior risco")
ax1.plot([hoje], [hoje_q1["rr_medio"]], "*", ms=16, color="#dc2626",
         label="loci conhecidos (R² %s)" % f"{hoje:.4f}".replace(".", ","))
ax1.set_xlabel("R²: variância da responsabilidade explicada pelo escore")
ax1.set_ylabel("risco relativo médio do estrato\n(população = 1)")
ax1.set_yscale("log")
ax1.set_title("A. Quanto o risco pode se concentrar", loc="left", fontsize=11)
ax1.grid(alpha=0.25)
ax1.legend(fontsize=8, loc="lower right")

# --- painel B: tamanho do ensaio e pessoas a genotipar
ax2.plot(r2s, [curva[(r, 0.01)]["n_participantes"] for r in r2s], "o-", color="#2563eb",
         label="participantes (recrutados no 1%)")
ax2.plot(r2s, [curva[(r, 0.01)]["n_participantes"] / 0.01 for r in r2s], "^:",
         color="#64748b", label="pessoas a genotipar para achá-los")
ax2.axhline(limiar, color="#dc2626", lw=1, ls="--")
ax2.annotate(f"{limiar:,.0f}".replace(",", " "), (r2s[-1], limiar), fontsize=8,
             color="#dc2626", ha="right", va="bottom")
ax2.axvline(r2_viavel, color="#dc2626", lw=1, ls=":")
ax2.annotate(f"R² = {r2_viavel:.3f}".replace(".", ","), (r2_viavel, 4e7), fontsize=8,
             color="#dc2626", rotation=90, ha="right", va="top")
ax2.plot([hoje], [hoje_q1["n_participantes"]], "*", ms=16, color="#dc2626")
ax2.set_xlabel("R²: variância da responsabilidade explicada pelo escore")
ax2.set_ylabel("pessoas")
ax2.set_yscale("log")
ax2.set_title("B. Ensaio de prevenção de 5 anos (65+, HR 0,5)", loc="left", fontsize=11)
ax2.grid(alpha=0.25)
ax2.legend(fontsize=8, loc="upper right")

fig.suptitle("Teto da estratificação genética na sCJD — modelo de limiar, risco de vida 1 em 7.000",
             fontsize=11)
fig.tight_layout(rect=(0, 0.02, 1, 0.96))
fig.text(0.5, 0.005, "Cálculo de viabilidade com dados públicos. R² da sCJD é desconhecido: "
                     "a curva é um mapa, não uma estimativa.", ha="center", fontsize=7.5,
         color="#475569")
fig.savefig(SAIDA, dpi=200)
print(SAIDA, "escrita", flush=True)
