#!/usr/bin/env python3
"""Números de viabilidade do programa de pesquisa (`../PROGRAMA.md`).

Não analisa resultado nenhum do projeto: calcula o que cada desenho **conseguiria** ver,
antes de os dados serem abertos, e refaz a tabela publicada do experimento em camundongo.

Uso: python3 -I research/programa/scripts/poder.py
Grava `../resultados/poder.json` e imprime o resumo.
"""

import csv
import json
from pathlib import Path
from statistics import NormalDist

AQUI = Path(__file__).resolve().parent
DADOS = AQUI.parent / "dados"
SAIDA = AQUI.parent / "resultados" / "poder.json"
N = NormalDist()

# Desenho de Mammana 2025 (doi:10.1186/s40478-025-02168-9): 42 MM(V)1, 42 VV2,
# 42 MV2K e 42 controles; 797 proteínas por amostra, 7 comparações na tabela S3.
PROTEINAS = 797
GRUPOS = {"MM(V)1": 42, "VV2": 42, "MV2K": 42, "CTRL": 42}
PODER_ALVO = 0.80


def mde(n1, n2, alfa, lados, poder=PODER_ALVO):
    """Menor diferença de médias, em desvios-padrão, detectável com o poder pedido."""
    z = N.inv_cdf(1 - alfa / lados) + N.inv_cdf(poder)
    return z * (1 / n1 + 1 / n2) ** 0.5


def poder_para(n1, n2, d, alfa, lados):
    """Poder de ver uma diferença de d desvios-padrão com esses tamanhos."""
    return 1 - N.cdf(N.inv_cdf(1 - alfa / lados) - d / (1 / n1 + 1 / n2) ** 0.5)


def camada_a():
    """O que a proteômica de líquor de Mammana 2025 conseguiria ver na sintaxina-6."""
    casos = GRUPOS["MM(V)1"] + GRUPOS["VV2"] + GRUPOS["MV2K"]
    ctrl = GRUPOS["CTRL"]
    linhas = []
    for nome, n1, n2 in (("sCJD vs controles", casos, ctrl),
                         ("um subtipo vs controles", GRUPOS["VV2"], ctrl),
                         ("subtipo vs subtipo", GRUPOS["VV2"], GRUPOS["MV2K"])):
        linhas.append({
            "comparacao": nome, "n1": n1, "n2": n2,
            # Uma proteína declarada de antemão, com direção prevista: unilateral, sem correção.
            "mde_unilateral_0_05": round(mde(n1, n2, 0.05, 1), 3),
            # Se alguém exigir a correção pelas 797 do painel, bilateral.
            "mde_bonferroni_797": round(mde(n1, n2, 0.05 / PROTEINAS, 2), 3),
        })
    return {
        "proteinas_no_painel": PROTEINAS, "grupos": GRUPOS, "casos": casos,
        "comparacoes_na_tabela": 7, "poder_alvo": PODER_ALVO, "linhas": linhas,
        "poder_se_o_efeito_for": {
            str(d): round(poder_para(casos, ctrl, d, 0.05, 1), 2) for d in (0.2, 0.3, 0.4, 0.5)
        },
    }


def camada_c():
    """Refaz a tabela de taxa de ataque de Hill 2025 (Mantel-Haenszel, estratificado por dose)."""
    with open(DADOS / "hill2025_tabela1.tsv", encoding="utf-8") as f:
        linhas = [r for r in csv.DictReader((l for l in f if not l.startswith("#")), delimiter="\t")]
    num = den = esperado = variancia = 0.0
    a_t = b_t = c_t = d_t = 0
    doses = []
    for r in linhas:
        a, na = int(r["casos_wt"]), int(r["n_wt"])      # Stx6+/+ adoecidos / inoculados
        c, nc = int(r["casos_ko"]), int(r["n_ko"])      # Stx6-/- adoecidos / inoculados
        b, d, t = na - a, nc - c, na + nc
        num += a * d / t
        den += b * c / t
        esperado += na * (a + c) / t
        if t > 1:
            variancia += na * nc * (a + c) * (b + d) / (t * t * (t - 1))
        a_t, b_t, c_t, d_t = a_t + a, b_t + b, c_t + c, d_t + d
        doses.append({"diluicao": r["diluicao"], "wt": f"{a}/{na}", "ko": f"{c}/{nc}",
                      "or_nossa": None if b * c == 0 else round(a * d / (b * c), 2),
                      "or_publicada": r["or_publicada"]})
    chi2 = (abs(a_t - esperado) - 0.5) ** 2 / variancia
    return {
        "doses": doses,
        "agregado_wt": f"{a_t}/{a_t + b_t}", "agregado_ko": f"{c_t}/{c_t + d_t}",
        "or_mantel_haenszel": round(num / den, 2),
        "or_agregada": round(a_t * d_t / (b_t * c_t), 2),
        "qui2_mantel_haenszel": round(chi2, 2),
        "p_mantel_haenszel": round(2 * (1 - N.cdf(chi2 ** 0.5)), 3),
        "p_publicado_do_genotipo": 0.050,
        "ld50_log10_publicada": {"a_conferir": True, "valores": [5.82, 6.61],
                                 "diferenca": round(6.61 - 5.82, 2)},
    }


def main():
    saida = {"camada_a_liquor": camada_a(), "camada_c_camundongo": camada_c()}
    SAIDA.parent.mkdir(exist_ok=True)
    SAIDA.write_text(json.dumps(saida, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    a, c = saida["camada_a_liquor"], saida["camada_c_camundongo"]
    for L in a["linhas"]:
        print(f"{L['comparacao']:24s} n={L['n1']}+{L['n2']}  MDE {L['mde_unilateral_0_05']:.2f} DP"
              f"  (Bonferroni 797: {L['mde_bonferroni_797']:.2f})")
    print("poder por tamanho de efeito:", a["poder_se_o_efeito_for"])
    print(f"camundongo: {c['agregado_wt']} contra {c['agregado_ko']}, OR de Mantel-Haenszel"
          f" {c['or_mantel_haenszel']}, p {c['p_mantel_haenszel']} (publicado {c['p_publicado_do_genotipo']})")


if __name__ == "__main__":
    main()
