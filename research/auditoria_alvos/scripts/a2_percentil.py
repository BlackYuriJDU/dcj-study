# -*- coding: utf-8 -*-
"""
a2_percentil.py — A2 do plano: a evidência do GWAS em torno de cada gene
priorizado se destaca do fundo do genoma?

Para cada gene da S4 de Küçükali 2025: menor p do GWAS em
[início − 1 Mb, fim + 1 Mb] (GRCh38), comparado com o menor p de 10.000
janelas aleatórias do mesmo comprimento nos autossomos.

Detalhes de implementação não escritos no plano (declarados no relatório como
pós-plano, sem efeito na regra):
  - zonas excluídas = extensão das variantes com p < 5e-8 em cada cromossomo,
    ±1 Mb;
  - janela aleatória só vale se tiver ao menos metade das variantes da janela
    do gene (evita gaps de centrômero, que dariam min p artificialmente alto);
  - semente 20261215 + índice do gene.

Saída: resultados/a2_percentil.tsv e resultados/a2_resumo.json.
Uso:  .venv/bin/python -I research/auditoria_alvos/scripts/a2_percentil.py
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import comum  # noqa: E402

N_JANELAS = 10_000
SEMENTE = 20261215
LIMIAR_PERC = 0.05


def zonas_excluidas(gw):
    zonas = {}
    for c, (pos, p, _, _) in gw.items():
        sel = pos[p < comum.GWS]
        if sel.size:
            zonas[c] = (int(sel.min()) - comum.JANELA, int(sel.max()) + comum.JANELA)
    return zonas


def min_p(pos, p, a, b):
    i, j = np.searchsorted(pos, a, "left"), np.searchsorted(pos, b, "right")
    if j <= i:
        return np.nan, 0
    return float(np.nanmin(p[i:j])), int(j - i)


def janelas_aleatorias(gw, zonas, L, n_min, rng, n=N_JANELAS):
    crs = sorted(gw)
    span = np.array([max(0, int(gw[c][0][-1] - gw[c][0][0]) - L) for c in crs], float)
    peso = span / span.sum()
    out, tentativas = [], 0
    while len(out) < n:
        tentativas += 1
        if tentativas > 50 * n:
            raise SystemExit("[ERRO] janelas aleatórias insuficientes")
        c = crs[rng.choice(len(crs), p=peso)]
        pos, p = gw[c][0], gw[c][1]
        a = int(pos[0] + rng.integers(0, max(1, int(pos[-1] - pos[0]) - L)))
        b = a + L
        z = zonas.get(c)
        if z and not (b < z[0] or a > z[1]):
            continue
        m, k = min_p(pos, p, a, b)
        if k < n_min or np.isnan(m):
            continue
        out.append(m)
    return np.array(out), tentativas


def main():
    gw = comum.carregar_gwas()
    zonas = zonas_excluidas(gw)
    linhas = []
    for i, g in enumerate(comum.genes()):
        c = g["chr"]
        a, b = g["inicio_b38"] - comum.JANELA, g["fim_b38"] + comum.JANELA
        L = b - a
        m, k = min_p(gw[c][0], gw[c][1], a, b)
        rng = np.random.default_rng(SEMENTE + i)
        aleat, tent = janelas_aleatorias(gw, zonas, L, max(1, k // 2), rng)
        perc = float(np.mean(aleat <= m))
        linhas.append({
            "gene": g["gene"], "ensg": g["ensg"], "tier": g["tier"], "locus": g["locus"],
            "tipo_locus": g["tipo_locus"], "grupo_p_kucukali": g["grupo_p_gwas"],
            "chr": c, "janela_ini": a, "janela_fim": b, "n_variantes": k,
            "min_p": m, "percentil_genomico": perc,
            "mediana_min_p_aleatoria": float(np.median(aleat)),
            "acima_do_fundo": bool(perc < LIMIAR_PERC)})
        print(f"{g['gene']:16s} {g['tier']:7s} min p {m:9.3g}  percentil {perc:6.4f}  "
              f"(mediana aleatória {np.median(aleat):.3g}; {k} variantes)")
    comum.RESULTADOS.mkdir(exist_ok=True)
    cols = list(linhas[0])
    with open(comum.RESULTADOS / "a2_percentil.tsv", "w", encoding="utf-8") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in linhas:
            fh.write("\t".join(f"{r[k]:.6g}" if isinstance(r[k], float) else str(r[k])
                               for k in cols) + "\n")
    priorizados = [r for r in linhas if r["tier"] in ("Tier 1", "Tier 2")]
    fora = [r for r in priorizados if r["tipo_locus"] != "GWS"]
    resumo = {
        "n_janelas": N_JANELAS, "semente": SEMENTE, "limiar_percentil": LIMIAR_PERC,
        "zonas_excluidas_b38": {str(c): z for c, z in zonas.items()},
        "n_genes_s4": len(linhas), "n_priorizados": len(priorizados),
        "n_priorizados_fora_gws": len(fora),
        "n_fora_gws_acima_do_fundo": sum(r["acima_do_fundo"] for r in fora),
        "fora_gws_acima_do_fundo": [r["gene"] for r in fora if r["acima_do_fundo"]],
        "n_tier1_fora_gws": sum(r["tier"] == "Tier 1" for r in fora),
        "n_tier1_fora_gws_acima_do_fundo": sum(r["tier"] == "Tier 1" and r["acima_do_fundo"] for r in fora),
        "n_fora_gws_abaixo_da_mediana": sum(r["percentil_genomico"] > 0.5 for r in fora),
        "sha256_gwas": comum.SHA256_GWAS_H,
    }
    (comum.RESULTADOS / "a2_resumo.json").write_text(
        json.dumps(resumo, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({k: v for k, v in resumo.items() if k != "zonas_excluidas_b38"}, ensure_ascii=False))


if __name__ == "__main__":
    main()
