#!/usr/bin/env python3
"""Números de viabilidade do programa de pesquisa (`../PROGRAMA.md`).

Não analisa resultado nenhum do projeto: calcula o que cada desenho **conseguiria** ver,
antes de os dados serem abertos, e refaz a tabela publicada do experimento em camundongo
por oito rotas estatísticas, todas bilaterais, para medir de quanto a conclusão depende do método.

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
        "ic95_wald": [round(exp(beta[1] - 1.96 * ep), 4), round(exp(beta[1] + 1.96 * ep), 4)],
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


def _exato_ic_2x2(a, b, c, d, alfa=0.05):
    """Intervalo exato condicional (Cornfield) da razão de chances de uma tabela 2x2.

    Distribuição hipergeométrica não-central de `a` com as margens fixas:
    P(X = k) proporcional a C(n1, k) C(n2, m1-k) psi^k.
    """
    n1, n2, m1 = a + b, c + d, a + c
    ks = range(max(0, m1 - n2), min(n1, m1) + 1)
    pesos = {k: comb(n1, k) * comb(n2, m1 - k) for k in ks}

    def cauda(psi, acima):
        termos = {k: w * psi ** k for k, w in pesos.items()}
        total = sum(termos.values())
        alvo_ks = [k for k in ks if (k >= a if acima else k <= a)]
        return sum(termos[k] for k in alvo_ks) / total

    def resolve(acima):
        baixo, alto = 1e-8, 1e8
        for _ in range(200):
            meio = (baixo * alto) ** 0.5
            if (cauda(meio, acima) < alfa / 2) == acima:
                baixo = meio
            else:
                alto = meio
        return (baixo * alto) ** 0.5

    return [round(resolve(True), 4), round(resolve(False), 4)]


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


def _or_mh_de(linhas):
    """Razão de chances de Mantel-Haenszel de um subconjunto de estratos."""
    num = den = 0.0
    for r in linhas:
        a, na = int(r["casos_wt"]), int(r["n_wt"])
        c, nc = int(r["casos_ko"]), int(r["n_ko"])
        b, d, n = na - a, nc - c, na + nc
        num += a * d / n
        den += b * c / n
    return num / den


def _nao_colapsabilidade(linhas, or_condicional):
    """Qual seria a OR colapsada se a OR por estrato fosse constante e igual a esta.

    Resposta à objeção certa: o vão entre a OR bruta (2,19) e a estratificada (3,0) não
    precisa de confundimento nenhum por dose. A razão de chances não é colapsável, então
    mesmo com efeito idêntico em todo estrato a colapsada fica mais perto de 1.
    """
    saida = {}
    for alvo in (or_condicional, PUBLICADO["or_combinada"]):
        a_t = b_t = c_t = d_t = 0.0
        for r in linhas:
            na, nc = int(r["n_wt"]), int(r["n_ko"])
            c, _nc = int(r["casos_ko"]), nc
            # Mantém o risco observado no KO e aplica a OR alvo para obter o do WT.
            p_ko = c / nc
            if p_ko <= 0:
                p_ko = 0.5 / nc            # continuidade só para o estrato sem evento
            chance = p_ko / (1 - p_ko) * alvo
            p_wt = chance / (1 + chance)
            a_t += na * p_wt
            b_t += na * (1 - p_wt)
            c_t += nc * p_ko
            d_t += nc * (1 - p_ko)
        saida[f"condicional_{round(alvo, 2)}"] = round(a_t * d_t / (b_t * c_t), 3)
    return {
        "o_que": "OR colapsada que uma OR constante por estrato produziria, sem confundimento algum",
        "colapsada_simulada": saida,
        "leitura": ("o vão de 2,19 para 3,0 é da ordem do que a não-colapsabilidade da razão de "
                    "chances produz sozinha; não é prova de confundimento por dose"),
    }


def _sem_o_estrato_zero(linhas):
    """A direção depende do estrato 10^-8, que tem um único evento nos dois braços?"""
    cheio = _or_mh_de(linhas)
    sem_ultimo = _or_mh_de(linhas[:-1])
    dois_primeiros = _or_mh_de(linhas[:2])
    return {
        "or_mh_todos_os_estratos": round(cheio, 3),
        "or_mh_sem_a_diluicao_mais_alta": round(sem_ultimo, 3),
        "or_mh_so_nas_duas_menores": round(dois_primeiros, 3),
        "direcao_sobrevive": min(cheio, sem_ultimo, dois_primeiros) > 1,
    }


def camada_c():
    """Refaz a tabela de taxa de ataque de Hill 2025 por oito rotas bilaterais.

    Todo p devolvido aqui é bilateral. O exato condicional guarda também o unilateral,
    que por construção é menor e fica fora da faixa: a faixa é só dos bilaterais.
    """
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
    # Oito rotas, todas bilaterais e todas com a mesma precisão, em ordem crescente.
    rotas_p = dict(sorted({
        "logistica_dose_fator_razao_verossimilhancas": logit_fator["p_razao_verossimilhancas"],
        "pearson_colapsada_sem_correcao": round(2 * (1 - N.cdf(sqrt(pearson))), 4),
        "logistica_dose_fator_wald": logit_fator["p_wald"],
        "logistica_dose_linear_wald": logit_linear["p_wald"],
        "fisher_colapsada": _fisher_colapsada(a_t, b_t, c_t, d_t),
        "pearson_colapsada_com_correcao": round(2 * (1 - N.cdf(sqrt(pearson_c))), 4),
        "exato_condicional_estratificado": exato["p_bilateral"],
        "mantel_haenszel_com_correcao": round(2 * (1 - N.cdf(chi2 ** 0.5)), 4),
    }.items(), key=lambda kv: kv[1]))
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
        "p_mantel_haenszel": round(2 * (1 - N.cdf(chi2 ** 0.5)), 4),
        "p_publicado_do_genotipo": 0.050,
        "publicado": PUBLICADO,
        "logistica_dose_fator": logit_fator,
        "logistica_dose_linear": logit_linear,
        "exato_condicional": exato,
        "pearson_colapsada": {"qui2": round(pearson, 4), "qui2_com_correcao": round(pearson_c, 4)},
        "faixa_de_p": [min(rotas_p.values()), max(rotas_p.values())],
        "faixa_de_p_e_bilateral": True,
        "p_unilateral_fora_da_faixa": exato["p_unilateral"],
        "p_por_rota": rotas_p,
        # A OR que o artigo mostra na linha "Combined" é a bruta, não a ajustada por dose.
        "or_publicada_e_a_bruta": round(or_bruta, 2) == PUBLICADO["or_combinada"],
        "ajuste_por_dose_afasta_do_nulo": round(or_mh, 2) > round(or_bruta, 2),
        # Calculado, não declarado: o IC publicado só conta como reproduzido se ALGUMA
        # das rotas devolver os dois limites dele dentro de 0,05.
        "ic_publicado_reproduzido": any(
            abs(lo - PUBLICADO["ic_combinada"][0]) < 0.05
            and abs(hi - PUBLICADO["ic_combinada"][1]) < 0.05
            for lo, hi in (
                [round(exp(log(or_bruta) - 1.96 * ep_woolf), 3),
                 round(exp(log(or_bruta) + 1.96 * ep_woolf), 3)],
                _perfil_ic(a_t, b_t, c_t, d_t),
                _exato_ic_2x2(a_t, b_t, c_t, d_t),
            )),
        "rotas_do_ic_publicado": {
            "woolf": [round(exp(log(or_bruta) - 1.96 * ep_woolf), 4),
                      round(exp(log(or_bruta) + 1.96 * ep_woolf), 4)],
            "perfil": _perfil_ic(a_t, b_t, c_t, d_t),
            "exato_condicional": _exato_ic_2x2(a_t, b_t, c_t, d_t),
            "nota": ("o limite inferior 1,01 sai do perfil, do escore e do teste-baseado; "
                     "nenhuma rota devolve o limite superior 4,56, e o ponto médio em log do "
                     "intervalo publicado não cai sobre 2,19"),
        },
        "ld50_log10_publicada": {
            "a_conferir": False,
            "valores": [5.82, 6.61],
            "diferenca": round(6.61 - 5.82, 2),
            "diferenca_reed_muench": 0.5,
            "frase_do_artigo": ("reduced in Stx6-/- mice by a log order of magnitude relative to "
                                "Stx6+/+ mice (10^5.82 LD50/mL and 10^6.61 LD50/mL, respectively)"),
            "ambiguidade": ("a frase tem dois antecedentes possiveis para 'respectively': o par "
                            "mais proximo ('reduced in Stx6-/- ... relative to Stx6+/+') da 5,82 ao "
                            "Stx6-/-, e o par mais distante ('Stx6+/+ and Stx6-/- mice') daria 5,82 "
                            "ao Stx6+/+ e contradiria a oracao. Pelo antecedente mais proximo ha uma "
                            "leitura consistente; a atribuicao abaixo e essa leitura, declarada."),
            "leitura_coerente_com_a_taxa_de_ataque": {"Stx6-/-": 5.82, "Stx6+/+": 6.61},
        },
        "nao_colapsabilidade": _nao_colapsabilidade(linhas, or_mh),
        "sensibilidade_ao_estrato_zero": _sem_o_estrato_zero(linhas),
        "sem_efeito_no_curso": {
            "incubacao_ko_dias": [139, 134, 141], "incubacao_wt_dias": [140.5, 139, 144],
            "fonte": "Hill 2025, texto; medianas com IC95%",
        },
    }


# --- o limite do "não replicou" no Leste Asiático ------------------------------

# GWAS de sCJD em população chinesa (A R e col. 2026, doi:10.1002/alz.71999):
# 143 casos clínicos contra 301 controles de ascendência chinesa do 1000 Genomas.
LESTE_ASIATICO = {"casos": 143, "controles": 301}

# Efeitos europeus conferidos por este repositório no próprio arquivo do GWAS
# (GCST90001389, md5 conferido; `research/teto_prevencao/RELATORIO.md`):
# beta por alelo no log do risco e frequência do alelo de risco.
EUROPEU = {
    "STX6": {"lider": "rs3747957", "beta": 0.149, "freq_risco": 0.42, "or_publicada": 1.16},
    "GAL3ST1": {"lider": "rs2267161", "beta": 0.169, "freq_risco": 0.68, "or_publicada": 1.18},
}

# O que o artigo chinês publica, lido no texto completo em 31/12/2026.
PUBLICADO_CHINA = {
    "p_nos_lideres_europeus": {"STX6": 0.58, "GAL3ST1": 0.58},
    "p_rs1799990": 0.078,
    "codon_129_MM": "140 de 143 casos",
    "lambda_gc": 0.976,
    "intercepto_ldsc": 0.987,
    "ep_do_intercepto": 0.007,
    "frase_do_poder": "Power calculations indicated >=80% power only for variants with "
                      "OR >= 2.40 at MAF = 0.50, leaving variants with modest effects undetectable.",
    "or_mde_declarada": 2.40,
    "maf_da_declaracao": 0.50,
    "metodo_do_poder": "não declarado no artigo",
}
ALFA_DESCOBERTA = 5e-8
ALFA_REPLICACAO = 0.05


def _ep_log_or(n_casos, n_controles, freq):
    """Erro-padrão do log da razão de chances por alelo no teste aditivo.

    Var(beta) = (1/n_casos + 1/n_controles) / (2 f (1-f)): cada pessoa entrega dois alelos.
    """
    return ((1 / n_casos + 1 / n_controles) / (2 * freq * (1 - freq))) ** 0.5


def or_detectavel(n_casos, n_controles, freq, alfa, poder=PODER_ALVO):
    """Razão de chances por alelo detectável com o poder pedido, nesse limiar."""
    z = N.inv_cdf(1 - alfa / 2) + N.inv_cdf(poder)
    return exp(z * _ep_log_or(n_casos, n_controles, freq))


def poder_para_or(n_casos, n_controles, freq, razao, alfa):
    """Poder de ver essa razão de chances por alelo nesse limiar."""
    z = abs(log(razao)) / _ep_log_or(n_casos, n_controles, freq)
    return 1 - N.cdf(N.inv_cdf(1 - alfa / 2) - z)


def replicacao_leste_asiatico():
    """Quanto o GWAS chinês conseguiria ver nos dois loci onde ele dá p = 0,58."""
    nc, nk = LESTE_ASIATICO["casos"], LESTE_ASIATICO["controles"]
    # Controle positivo: o artigo publica o MDE no limiar de descoberta. Se a rotina
    # não reproduzir aquele número, ela não serve para estender nada.
    pc = or_detectavel(nc, nk, PUBLICADO_CHINA["maf_da_declaracao"], ALFA_DESCOBERTA)
    linhas = []
    for gene, e in EUROPEU.items():
        f = e["freq_risco"]
        linhas.append({
            "gene": gene,
            "lider_europeu": e["lider"],
            "or_europeia": e["or_publicada"],
            "beta_europeu_por_alelo": e["beta"],
            "freq_do_alelo_de_risco": f,
            "p_na_coorte_chinesa": PUBLICADO_CHINA["p_nos_lideres_europeus"][gene],
            "or_detectavel_alfa_0_05": round(or_detectavel(nc, nk, f, ALFA_REPLICACAO), 3),
            "or_detectavel_descoberta": round(or_detectavel(nc, nk, f, ALFA_DESCOBERTA), 3),
            "poder_para_o_efeito_europeu": round(
                poder_para_or(nc, nk, f, exp(e["beta"]), ALFA_REPLICACAO), 3),
        })
    return {
        "coorte": LESTE_ASIATICO,
        "publicado": PUBLICADO_CHINA,
        "controle_positivo": {
            "o_que": "reproduzir o MDE que o próprio artigo declara, no limiar de descoberta",
            "or_publicada": PUBLICADO_CHINA["or_mde_declarada"],
            "or_recalculada": round(pc, 3),
            "erro_relativo": round(abs(pc - PUBLICADO_CHINA["or_mde_declarada"])
                                  / PUBLICADO_CHINA["or_mde_declarada"], 4),
        },
        "linhas": linhas,
        "leitura": "no limiar de replicação de um locus declarado de antemão (alfa 0,05 "
                   "bilateral), a coorte veria com 80% de poder apenas razões de chances "
                   "a partir de cerca de 1,5 por alelo; contra os efeitos europeus de 1,16 "
                   "e 1,18 o poder é de 17% a 20%, então p = 0,58 nos dois loci não é "
                   "evidência de falha de replicação: é o resultado esperado.",
    }


def main():
    saida = {"camada_a_liquor": camada_a(), "camada_c_camundongo": camada_c(),
             "replicacao_leste_asiatico": replicacao_leste_asiatico()}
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
    r = saida["replicacao_leste_asiatico"]
    pc = r["controle_positivo"]
    print(f"leste asiatico: {r['coorte']['casos']} casos + {r['coorte']['controles']} controles")
    print(f"  PC: OR detectavel na descoberta {pc['or_recalculada']} contra {pc['or_publicada']} "
          f"publicada (erro {pc['erro_relativo']:.1%})")
    for L in r["linhas"]:
        print(f"  {L['gene']:8s} p={L['p_na_coorte_chinesa']}  OR detectavel a 0,05: "
              f"{L['or_detectavel_alfa_0_05']}  poder para a OR {L['or_europeia']}: "
              f"{L['poder_para_o_efeito_europeu']:.0%}")


if __name__ == "__main__":
    main()
