#!/usr/bin/env python3
"""Poder, efeito mínimo detectável e margem de equivalência da Camada A.

Não lê dado nenhum do estudo: só os tamanhos de grupo publicados. Serve para que
o `PRE_REGISTRO.md` só contenha número impresso por código, antes de o dado ser lido.

Só biblioteca padrão; o teste confere tudo contra scipy (segunda rota).

Uso: python3 -I research/liquor_stx6/scripts/poder.py
Grava `../resultados/poder.json` e imprime o resumo.
"""

import json
from pathlib import Path
from statistics import NormalDist

AQUI = Path(__file__).resolve().parent
SAIDA = AQUI.parent / "resultados" / "poder.json"
N = NormalDist()

# Bentivenga 2026 (doi:10.1186/s40478-025-02168-9): 42 por subtipo e 42 controles.
GRUPOS = {"MM(V)1": 42, "VV2": 42, "MV2K": 42, "CTRL": 42}
CASOS = GRUPOS["MM(V)1"] + GRUPOS["VV2"] + GRUPOS["MV2K"]
PROTEINAS = 797
PODER_ALVO = 0.80
ALFA_PRIMARIO = 0.05          # unilateral: a direção é prevista antes
COVARIAVEIS = 3              # grupo, idade, sexo (mais o intercepto)


def _fator(n1, n2):
    """Fator de escala que liga erro-padrão e desvio-padrão residual."""
    return (1 / n1 + 1 / n2) ** 0.5


def mde(n1, n2, alfa, lados, poder=PODER_ALVO):
    """Menor diferença em desvios-padrão detectável com o poder pedido."""
    return (N.inv_cdf(1 - alfa / lados) + N.inv_cdf(poder)) * _fator(n1, n2)


def poder_para(n1, n2, d, alfa, lados):
    """Poder de ver uma diferença de d desvios-padrão."""
    return 1 - N.cdf(N.inv_cdf(1 - alfa / lados) - d / _fator(n1, n2))


def d_de_p(p_bilateral, n1, n2):
    """Efeito padronizado a partir do p publicado e dos n, sem precisar do desvio-padrão.

    A tabela suplementar 3 publica beta e P, não o erro-padrão. Mas
    `SE = s * sqrt(1/n1 + 1/n2)` e `z = beta / SE`, logo

        d = beta / s = z * sqrt(1/n1 + 1/n2),

    com `z = Phi^-1(1 - P/2)` e o sinal vindo do beta. É esta a conversão
    NPX(log2) -> desvio-padrão que o pré-registro declara, e o `s` dela é o
    **desvio-padrão residual do modelo ajustado**, não o bruto da amostra.
    """
    z = N.inv_cdf(1 - p_bilateral / 2)
    return z * _fator(n1, n2)


def margem_de_equivalencia(n1, n2):
    """Delta declarado: o próprio MDE do desfecho primário."""
    return mde(n1, n2, ALFA_PRIMARIO, 1)


def comparacoes():
    linhas = []
    for nome, n1, n2 in (
        ("sCJD vs CTRL (primário)", CASOS, GRUPOS["CTRL"]),
        ("MM(V)1 vs CTRL", GRUPOS["MM(V)1"], GRUPOS["CTRL"]),
        ("VV2 vs CTRL", GRUPOS["VV2"], GRUPOS["CTRL"]),
        ("MV2K vs CTRL", GRUPOS["MV2K"], GRUPOS["CTRL"]),
        ("VV2 vs MM(V)1", GRUPOS["VV2"], GRUPOS["MM(V)1"]),
        ("MV2K vs MM(V)1", GRUPOS["MV2K"], GRUPOS["MM(V)1"]),
        ("MV2K vs VV2", GRUPOS["MV2K"], GRUPOS["VV2"]),
    ):
        linhas.append({
            "comparacao": nome, "n1": n1, "n2": n2,
            "graus_de_liberdade": n1 + n2 - 1 - COVARIAVEIS,
            "mde_unilateral_0_05": round(mde(n1, n2, ALFA_PRIMARIO, 1), 3),
            "mde_bilateral_0_05": round(mde(n1, n2, 0.05, 2), 3),
            "mde_bonferroni_797": round(mde(n1, n2, 0.05 / PROTEINAS, 2), 3),
            "margem_de_equivalencia": round(margem_de_equivalencia(n1, n2), 3),
        })
    return linhas


def main():
    primario = (CASOS, GRUPOS["CTRL"])
    saida = {
        "grupos": GRUPOS, "casos": CASOS, "proteinas_no_painel": PROTEINAS,
        "comparacoes_na_tabela": 7, "poder_alvo": PODER_ALVO,
        "alfa_primario_unilateral": ALFA_PRIMARIO,
        "covariaveis_do_modelo": ["grupo diagnóstico", "idade", "sexo"],
        "linhas": comparacoes(),
        "poder_no_primario_se_o_efeito_for": {
            str(d): round(poder_para(*primario, d, ALFA_PRIMARIO, 1), 3)
            for d in (0.2, 0.3, 0.4, 0.5, 0.6)
        },
        "conversao_npx_para_desvio_padrao": {
            "formula": "d = Phi^-1(1 - P/2) * sqrt(1/n1 + 1/n2), com o sinal do beta",
            "o_desvio_padrao_e": "residual do modelo com idade, sexo e grupo, não o bruto da amostra",
            "exemplos_de_p_no_primario": {
                str(p): round(d_de_p(p, *primario), 3) for p in (0.05, 0.01, 0.001, 1e-5)
            },
        },
        "equivalencia": {
            "delta_declarado": round(margem_de_equivalencia(*primario), 3),
            "de_onde_vem": "é o próprio MDE do primário: o que o desenho consegue excluir",
            "procedimento": "TOST com dois testes unilaterais a 0,05, equivalente ao IC90",
            "regra": "sem este teste, a palavra 'nulo forte' não pode ser escrita no relatório",
        },
    }
    SAIDA.parent.mkdir(exist_ok=True)
    SAIDA.write_text(json.dumps(saida, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    for L in saida["linhas"]:
        print(f"{L['comparacao']:24s} n={L['n1']}+{L['n2']:<3d} gl={L['graus_de_liberdade']:<3d}"
              f" MDE {L['mde_unilateral_0_05']:.3f} DP (unilateral)"
              f"  Bonferroni 797: {L['mde_bonferroni_797']:.2f}")
    print("poder no primário por tamanho de efeito:", saida["poder_no_primario_se_o_efeito_for"])
    print("margem de equivalência no primário:", saida["equivalencia"]["delta_declarado"], "DP")
    print("d implicado por p:", saida["conversao_npx_para_desvio_padrao"]["exemplos_de_p_no_primario"])


if __name__ == "__main__":
    main()
