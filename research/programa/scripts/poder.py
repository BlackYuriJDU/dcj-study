#!/usr/bin/env python3
"""Números de viabilidade do programa de pesquisa (`../PROGRAMA.md`).

Não analisa resultado nenhum do projeto: calcula o que cada desenho **conseguiria** ver,
antes de os dados serem abertos, e refaz a tabela publicada do experimento em camundongo
por seis rotas estatísticas, para medir de quanto a conclusão depende do método.

Só biblioteca padrão: o teste confere tudo contra scipy e statsmodels (segunda rota).

Uso: python3 -I research/programa/scripts/poder.py
Grava `../resultados/poder.json` e imprime o resumo.
"""

import csv
import json
from fractions import Fraction
from math import comb, exp, log, sqrt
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

# O que Hill 2025 publica na própria tabela 1 e no texto, para comparar rota a rota.
PUBLICADO = {
    "or_combinada": 2.19,
    "ic_combinada": [1.01, 4.56],
    "p_genotipo": 0.050,
    "modelo_do_p": "regressão logística binária com genótipo e dose como fatores",
    "metodo_do_ic": "não declarado no artigo",
}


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


# --- rotas estatísticas sobre a tabela publicada do camundongo ------------------

def _resolve(A, b):
    """Sistema linear por eliminação de Gauss com pivô parcial (só biblioteca padrão)."""
    n = len(b)
    M = [list(A[i]) + [b[i]] for i in range(n)]
    for k in range(n):
        p = max(range(k, n), key=lambda i: abs(M[i][k]))
        if abs(M[p][k]) < 1e-14:
            raise ValueError("matriz singular")
        M[k], M[p] = M[p], M[k]
        for i in range(k + 1, n):
            f = M[i][k] / M[k][k]
            for j in range(k, n + 1):
                M[i][j] -= f * M[k][j]
    x = [0.0] * n
    for i in range(n - 1, -1, -1):
        x[i] = (M[i][n] - sum(M[i][j] * x[j] for j in range(i + 1, n))) / M[i][i]
    return x


def _logistica(X, y, n, iteracoes=60):
    """Logística binomial agrupada por mínimos quadrados reponderados. Devolve beta e o erro-padrão."""
    p = len(X[0])
    beta = [0.0] * p
    for _ in range(iteracoes):
        W, z, g = [], [], []
        for xi, yi, ni in zip(X, y, n):
            eta = sum(b * v for b, v in zip(beta, xi))
            mu = 1 / (1 + exp(-eta))
            w = ni * mu * (1 - mu)
            W.append(max(w, 1e-10))
            g.append(yi - ni * mu)
            z.append(eta)
        A = [[sum(W[k] * X[k][i] * X[k][j] for k in range(len(X))) for j in range(p)]
             for i in range(p)]
        b = [sum(g[k] * X[k][i] for k in range(len(X))) for i in range(p)]
        passo = _resolve(A, b)
        beta = [bi + si for bi, si in zip(beta, passo)]
        if max(abs(s) for s in passo) < 1e-11:
            break
    A = [[sum(W[k] * X[k][i] * X[k][j] for k in range(len(X))) for j in range(p)]
         for i in range(p)]
    # erro-padrão do coeficiente 1 (genótipo): coluna da inversa pela resolução de A u = e1
    e1 = [1.0 if i == 1 else 0.0 for i in range(p)]
    u = _resolve(A, e1)
    return beta, sqrt(u[1])


def _desvio(X, y, n, beta):
    """−2 × log-verossimilhança (parte que depende de beta), para o teste da razão de verossimilhanças."""
    s = 0.0
    for xi, yi, ni in zip(X, y, n):
        eta = sum(b * v for b, v in zip(beta, xi))
        mu = min(max(1 / (1 + exp(-eta)), 1e-12), 1 - 1e-12)
        s += yi * log(mu) + (ni - yi) * log(1 - mu)
    return -2 * s


def _ajusta(linhas, dose):
    """Ajusta a logística com genótipo mais dose, como fator ('fator') ou linear em log10 ('linear')."""
    X, y, n = [], [], []
    for k, r in enumerate(linhas):
        for g, casos, total in ((1, int(r["casos_wt"]), int(r["n_wt"])),
                                (0, int(r["casos_ko"]), int(r["n_ko"]))):
            if dose == "fator":
                extra = [1.0 if k == j else 0.0 for j in range(1, len(linhas))]
            else:
                extra = [float(log(float(r["diluicao"]), 10))]
            X.append([1.0, float(g)] + extra)
            y.append(casos)
            n.append(total)
    beta, ep = _logistica(X, y, n)
    X0 = [[v for i, v in enumerate(xi) if i != 1] for xi in X]
    beta0, _ = _logistica(X0, y, n) if len(X0[0]) > 1 else (_logistica(X0, y, n))
    rv = _desvio(X0, y, n, beta0) - _desvio(X, y, n, beta)
    z = beta[1] / ep
    return {
        "dose": dose,
        "or": round(exp(beta[1]), 3),
        "ic95_wald": [round(exp(beta[1] - 1.96 * ep), 3), round(exp(beta[1] + 1.96 * ep), 3)],
        "p_wald": round(2 * (1 - N.cdf(abs(z))), 4),
        "qui2_razao_verossimilhancas": round(rv, 4),
        "p_razao_verossimilhancas": round(2 * (1 - N.cdf(sqrt(max(rv, 0.0)))), 4),
    }


def _hipergeometrica(total, marca, tirados):
    """P(a = k) da hipergeométrica central, exata em frações."""
    den = comb(total, tirados)
    lo = max(0, tirados - (total - marca))
    hi = min(tirados, marca)
    return {k: Fraction(comb(marca, k) * comb(total - marca, tirados - k), den)
            for k in range(lo, hi + 1)}


def _exato_condicional(linhas):
    """Teste exato condicional da razão de chances comum: convolução das hipergeométricas, sem aproximação."""
    dist = {0: Fraction(1)}
    observado = 0
    for r in linhas:
        a, na = int(r["casos_wt"]), int(r["n_wt"])
        c, nc = int(r["casos_ko"]), int(r["n_ko"])
        observado += a
        h = _hipergeometrica(na + nc, a + c, na)
        novo = {}
        for s, p in dist.items():
            for k, q in h.items():
                novo[s + k] = novo.get(s + k, Fraction(0)) + p * q
        dist = novo
    acima = sum(p for s, p in dist.items() if s >= observado)
    abaixo = sum(p for s, p in dist.items() if s <= observado)
    return {
        "soma_observada": observado,
        "p_unilateral": round(float(acima), 4),
        "p_bilateral": round(float(min(Fraction(1), 2 * min(acima, abaixo))), 4),
        "convencao": "duas vezes a cauda menor",
    }


def _fisher_colapsada(a, b, c, d):
    """Fisher exato bilateral (probabilidade do ponto) na tabela 2×2 colapsada."""
    h = _hipergeometrica(a + b + c + d, a + c, a + b)
    alvo = h[a]
    return round(float(sum(p for p in h.values() if p <= alvo * Fraction(1000001, 1000000))), 4)


def _perfil_ic(a, b, c, d):
    """IC95% de perfil de verossimilhança da razão de chances bruta (bissecção, só biblioteca padrão)."""
    def perfil(theta):
        melhor = -1e18
        lo, hi = -12.0, 12.0
        for _ in range(200):                      # busca ternária em logito(p2)
            m1, m2 = lo + (hi - lo) / 3, hi - (hi - lo) / 3
            f = lambda x: _ll2x2(a, b, c, d, theta, x)
            if f(m1) < f(m2):
                lo = m1
            else:
                hi = m2
        melhor = _ll2x2(a, b, c, d, theta, (lo + hi) / 2)
        return melhor
    centro = log(a * d / (b * c))
    alvo = perfil(centro) - 1.920729410347062       # qui2(0,95; 1) / 2
    def acha(lo, hi):
        for _ in range(200):
            m = (lo + hi) / 2
            if perfil(m) < alvo:
                lo = m
            else:
                hi = m
        return (lo + hi) / 2
    return [round(exp(acha(centro - 6, centro)), 3), round(exp(acha(centro + 6, centro)), 3)]


def _ll2x2(a, b, c, d, theta, x2):
    p2 = 1 / (1 + exp(-x2))
    o = exp(theta)
    p1 = o * p2 / (1 - p2 + o * p2)
    p1 = min(max(p1, 1e-12), 1 - 1e-12)
    p2 = min(max(p2, 1e-12), 1 - 1e-12)
    return a * log(p1) + b * log(1 - p1) + c * log(p2) + d * log(1 - p2)


def camada_c():
    """Refaz a tabela de taxa de ataque de Hill 2025 por seis rotas e compara com o publicado."""
    with open(DADOS / "hill2025_tabela1.tsv", encoding="utf-8") as f:
        linhas = [r for r in csv.DictReader((l for l in f if not l.startswith("#")), delimiter="\t")]
    num = den = esperado = variancia = 0.0
    soma_r = soma_s = soma_pr = soma_qr_ps = soma_qs = 0.0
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
        # Robins-Breslow-Greenland, para dar intervalo à razão de chances estratificada
        R, S = a * d / t, b * c / t
        P, Q = (a + d) / t, (b + c) / t
        soma_r += R; soma_s += S
        soma_pr += P * R; soma_qr_ps += Q * R + P * S; soma_qs += Q * S
        a_t, b_t, c_t, d_t = a_t + a, b_t + b, c_t + c, d_t + d
        doses.append({"diluicao": r["diluicao"], "wt": f"{a}/{na}", "ko": f"{c}/{nc}",
                      "or_nossa": None if b * c == 0 else round(a * d / (b * c), 2),
                      "or_publicada": r["or_publicada"],
                      "ic_publicado": r.get("ic_publicado", "")})
    chi2 = (abs(a_t - esperado) - 0.5) ** 2 / variancia
    or_mh = num / den
    ep_log_mh = sqrt(soma_pr / (2 * soma_r ** 2) + soma_qr_ps / (2 * soma_r * soma_s)
                     + soma_qs / (2 * soma_s ** 2))
    or_bruta = a_t * d_t / (b_t * c_t)
    ep_woolf = sqrt(1 / a_t + 1 / b_t + 1 / c_t + 1 / d_t)
    # Pearson na tabela colapsada, com e sem correção de continuidade
    nn = a_t + b_t + c_t + d_t
    esp = [(a_t + b_t) * (a_t + c_t) / nn, (a_t + b_t) * (b_t + d_t) / nn,
           (c_t + d_t) * (a_t + c_t) / nn, (c_t + d_t) * (b_t + d_t) / nn]
    obs = [a_t, b_t, c_t, d_t]
    pearson = sum((o - e) ** 2 / e for o, e in zip(obs, esp))
    pearson_c = sum((abs(o - e) - 0.5) ** 2 / e for o, e in zip(obs, esp))
    logit_fator, logit_linear = _ajusta(linhas, "fator"), _ajusta(linhas, "linear")
    exato = _exato_condicional(linhas)
    rotas_p = {
        "logistica_dose_fator_razao_verossimilhancas": logit_fator["p_razao_verossimilhancas"],
        "pearson_colapsada_sem_correcao": round(2 * (1 - N.cdf(sqrt(pearson))), 4),
        "logistica_dose_fator_wald": logit_fator["p_wald"],
        "logistica_dose_linear_wald": logit_linear["p_wald"],
        "fisher_colapsada": _fisher_colapsada(a_t, b_t, c_t, d_t),
        "exato_condicional_estratificado": exato["p_bilateral"],
        "pearson_colapsada_com_correcao": round(2 * (1 - N.cdf(sqrt(pearson_c))), 4),
        "mantel_haenszel_com_correcao": round(2 * (1 - N.cdf(chi2 ** 0.5)), 3),
    }
    return {
        "doses": doses,
        "agregado_wt": f"{a_t}/{a_t + b_t}", "agregado_ko": f"{c_t}/{c_t + d_t}",
        "or_mantel_haenszel": round(or_mh, 2),
        "ic95_mantel_haenszel_rbg": [round(exp(log(or_mh) - 1.96 * ep_log_mh), 3),
                                     round(exp(log(or_mh) + 1.96 * ep_log_mh), 3)],
        "or_agregada": round(or_bruta, 2),
        "ic95_bruta_woolf": [round(exp(log(or_bruta) - 1.96 * ep_woolf), 3),
                             round(exp(log(or_bruta) + 1.96 * ep_woolf), 3)],
        "ic95_bruta_perfil": _perfil_ic(a_t, b_t, c_t, d_t),
        "qui2_mantel_haenszel": round(chi2, 2),
        "p_mantel_haenszel": round(2 * (1 - N.cdf(chi2 ** 0.5)), 3),
        "p_publicado_do_genotipo": 0.050,
        "publicado": PUBLICADO,
        "logistica_dose_fator": logit_fator,
        "logistica_dose_linear": logit_linear,
        "exato_condicional": exato,
        "pearson_colapsada": {"qui2": round(pearson, 4), "qui2_com_correcao": round(pearson_c, 4)},
        "faixa_de_p": [min(rotas_p.values()), max(rotas_p.values())],
        "p_por_rota": rotas_p,
        # A OR que o artigo mostra na linha "Combined" é a bruta, não a ajustada por dose.
        "or_publicada_e_a_bruta": round(or_bruta, 2) == PUBLICADO["or_combinada"],
        "ajuste_por_dose_afasta_do_nulo": round(or_mh, 2) > round(or_bruta, 2),
        "ic_publicado_reproduzido": False,
        "ld50_log10_publicada": {
            "a_conferir": False,
            "valores": [5.82, 6.61],
            "diferenca": round(6.61 - 5.82, 2),
            "diferenca_reed_muench": 0.5,
            "frase_do_artigo": ("reduced in Stx6-/- mice by a log order of magnitude relative to "
                                "Stx6+/+ mice (10^5.82 LD50/mL and 10^6.61 LD50/mL, respectively)"),
            "ambiguidade": ("o 'respectively' atribui 5,82 ao Stx6+/+, mas a oração anterior diz que "
                            "a dose efetiva caiu no Stx6-/-, o que exige 5,82 no Stx6-/-"),
            "leitura_coerente_com_a_taxa_de_ataque": {"Stx6-/-": 5.82, "Stx6+/+": 6.61},
        },
        "sem_efeito_no_curso": {
            "incubacao_ko_dias": [139, 134, 141], "incubacao_wt_dias": [140.5, 139, 144],
            "fonte": "Hill 2025, texto; medianas com IC95%",
        },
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
    print(f"camundongo: {c['agregado_wt']} contra {c['agregado_ko']}")
    print(f"  OR bruta {c['or_agregada']} IC Woolf {c['ic95_bruta_woolf']} perfil {c['ic95_bruta_perfil']}"
          f"  (publicada: {c['publicado']['or_combinada']} IC {c['publicado']['ic_combinada']})")
    print(f"  OR Mantel-Haenszel {c['or_mantel_haenszel']} IC {c['ic95_mantel_haenszel_rbg']}")
    print(f"  logistica dose fator  OR {c['logistica_dose_fator']['or']} p_wald "
          f"{c['logistica_dose_fator']['p_wald']} p_rv {c['logistica_dose_fator']['p_razao_verossimilhancas']}")
    print(f"  logistica dose linear OR {c['logistica_dose_linear']['or']} p_wald "
          f"{c['logistica_dose_linear']['p_wald']}")
    print(f"  p por rota: {c['p_por_rota']}")
    print(f"  faixa de p {c['faixa_de_p']}; OR publicada e a bruta: {c['or_publicada_e_a_bruta']}")


if __name__ == "__main__":
    main()
