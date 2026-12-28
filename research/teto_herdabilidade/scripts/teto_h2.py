"""Teto da estratificação genética do risco de sCJD sob herdabilidade comum arbitrária.

Pergunta (PLANO.md, congelado antes de qualquer cálculo): `research/teto_prevencao/`
mediu quanto os loci CONHECIDOS concentram o risco de sCJD. Aqui o limite é outro: se
TODA a variação comum fosse descoberta e usada num preditor aditivo, quanto o risco
poderia se concentrar? A resposta não depende de quais loci já foram achados — depende
da variância da responsabilidade (liability) que o escore explica e da prevalência.

Modelo de limiar de responsabilidade (Falconer):

    responsabilidade = g + e,  g ~ N(0, R2), e ~ N(0, 1 - R2),  doente se > T,
    T = Phi^-1(1 - K)

onde R2 é a variância da responsabilidade explicada pelo escore. Com normalidade
conjunta, estratificar por um escore imperfeito que capta rho^2 da responsabilidade
genética h^2 é IDÊNTICO a estratificar por um escore perfeito com R2 = rho^2 * h^2
(refutação 4 do plano). Por isso o eixo é R2, e não h^2: a mesma curva serve para
herdabilidade total (teto) e para qualquer escore real.

Risco de quem tem responsabilidade genética g:   Phi((g - T) / sqrt(1 - R2))

Saídas (resultados/):
  teto_h2.json   tudo, com entradas e validações
  teto_h2.tsv    a curva (R2 x estrato)

Uso:
    python3 -I teto_h2.py <teto.json do teto_prevencao> <prefixo de saida>
"""
import json
import sys

import numpy as np
from scipy.stats import norm

# --------------------------------------------------------------------- entradas
# Mesmos valores, mesma origem e mesma fórmula de `research/teto_prevencao`, para que
# as duas contas sejam comparáveis (Maddox 2020, PMID 31757870; aproximações do próprio
# repositório, ver teto_prevencao/RELATORIO.md).
K_CENTRAL = 1 / 7000           # risco de vida de sCJD
K_FAIXA = (1 / 5000, 1 / 10000)
INC65 = 5.9e-6 * 0.85          # incidência anual em 65+, fração esporádica
QS = (0.001, 0.01, 0.05, 0.10, 0.25)
GRADE_R2 = (0.02, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50, 0.60, 0.70, 0.80, 0.90, 1.00)
N_FEASIVEL = 100_000           # limiar de viabilidade fixado no PLANO.md


# ------------------------------------------------------------ modelo de limiar
def _grade_u(q, n_geo=20_000, n_lin=200_000):
    """Grade em u = P(G > g) de 0 a q: geométrica perto de 0 (cauda extrema, onde o
    risco é alto e varia rápido) e linear no resto. Começa em q*1e-14, não em 0."""
    geo = np.geomspace(q * 1e-14, q * 1e-3, n_geo)
    lin = np.linspace(q * 1e-3, q, n_lin)
    return np.concatenate([geo, lin[1:]])


def risco_estrato(R2, q, K):
    """Risco absoluto médio no estrato dos q de maior responsabilidade genética.

    Média de Phi((g - T)/sqrt(1-R2)) sobre a cauda g > g_q da N(0, R2), integrada na
    escala de probabilidade (u = P(G > g)), onde a densidade de G é uniforme — regular
    mesmo com K minúsculo. A massa descartada em u < q*1e-14 é no máximo 1e-14 do
    estrato, e lá o integrando é <= 1.
    """
    if R2 <= 0:
        return K
    T = norm.isf(K)
    s = np.sqrt(R2)
    if R2 >= 1.0:
        # sem ruído ambiental: doente se g > T; risco no estrato = fração acima de T
        return min(float(norm.sf(T, scale=s)) / q, 1.0)
    se = np.sqrt(1.0 - R2)
    u = _grade_u(q)
    y = norm.cdf((s * norm.isf(u) - T) / se)
    return float((np.trapezoid(y, u) + u[0] * y[0]) / q)


def auc_limiar(R2, K, n=400_001):
    """AUC do escore (= g) contra o status, pelo modelo de limiar.

    f_caso(g) ∝ phi_s(g) * p(g);  f_ctrl(g) ∝ phi_s(g) * (1 - p(g)); AUC = P(g_caso > g_ctrl).
    """
    if R2 <= 0:
        return 0.5
    s = np.sqrt(R2)
    se = np.sqrt(max(1.0 - R2, 1e-12))
    T = norm.isf(K)
    u = np.linspace(0.0, 1.0, n)[1:-1]          # u = P(G > g), g decrescente em u
    g = s * norm.isf(u)
    p = norm.cdf((g - T) / se)
    # densidades em u (du = -dG), normalizadas
    wc = p / np.trapezoid(p, u)
    wk = (1 - p) / np.trapezoid(1 - p, u)
    # F_ctrl(g) = P(g_ctrl < g) = integral de u..1 do peso de controle
    Fk = np.concatenate([[0.0], np.cumsum((wk[1:] + wk[:-1]) / 2 * np.diff(u))])
    Fk = Fk[-1] - Fk                              # massa de controles ACIMA de u = abaixo de g
    return float(np.trapezoid(wc * Fk, u))


def ensaio(rr_estrato, inc_anual=INC65, anos=5, hr=0.5, alfa=0.05, poder=0.8):
    """Mesma fórmula de teto_prevencao/scripts/teto_genetico.py (Schoenfeld, 1:1)."""
    eventos = 4 * (norm.isf(alfa / 2) + norm.isf(1 - poder)) ** 2 / np.log(hr) ** 2
    taxa = inc_anual * rr_estrato * anos * (1 + hr) / 2
    return {"eventos": float(eventos), "n_participantes": float(eventos / taxa)}


def linha(R2, q, K, anos=5, hr=0.5):
    r = risco_estrato(R2, q, K)
    rr = r / K
    e = ensaio(rr, anos=anos, hr=hr)
    return {
        "R2": R2, "q": q, "K": K,
        "risco_absoluto": r, "rr_medio": rr,
        "fracao_casos": q * rr,
        "um_em": 1 / r if r > 0 else float("inf"),
        "n_participantes": e["n_participantes"], "eventos": e["eventos"],
        "genotipados_por_participante": 1 / q,
    }


# ------------------------------- conversão do modelo de RR por genótipo para liability
def r2_de_modelo_rr(freqs, rrs, K):
    """Variância de responsabilidade explicada por um modelo discreto de risco relativo.

    Penetrância do genótipo G: p_G = RR_G * K. Com m_G = c + sqrt(1-v)*Phi^-1(p_G) e
    média zero, v = Var_f(Phi^-1(p_G)) * (1 - v), logo v = V0 / (1 + V0). Exato dentro
    do modelo de limiar, sem iteração.
    """
    f = np.asarray(freqs, float)
    p = np.asarray(rrs, float) * K
    assert abs(f.sum() - 1) < 1e-9, f.sum()
    assert abs((f * p).sum() / K - 1) < 1e-6, "RR não normalizado para média 1"
    z = norm.ppf(p)
    V0 = float((f * z * z).sum() - (f * z).sum() ** 2)
    return V0 / (1 + V0)


def escore_discreto(R2, n_loci, q, K, p=0.3):
    """Mesma variância de responsabilidade R2 repartida em `n_loci` loci bialélicos
    idênticos e aditivos. Com loci idênticos a soma de alelos de risco é exatamente
    Binomial(2*n_loci, p), então a distribuição do escore é exata (sem simulação).

    Serve para mostrar que a curva contínua é um TETO: um escore com poucos loci não
    alcança o risco relativo de um escore normal de mesma R2 (ver EMENDAS.md).
    """
    from scipy.stats import binom
    n = 2 * n_loci
    var_por_alelo = n * p * (1 - p)
    a = np.sqrt(R2 / var_por_alelo)              # efeito por alelo na responsabilidade
    k = np.arange(n + 1)
    f = binom.pmf(k, n, p)
    g = a * (k - n * p)
    risco = norm.cdf((g - norm.isf(K)) / np.sqrt(1 - R2))
    o = np.argsort(-g)
    f, risco = f[o], risco[o]
    cum = np.cumsum(f)
    pega = np.clip(q - (cum - f), 0, f)
    return float((pega * risco).sum() / pega.sum() / K)


def poder_descoberta(R2, n_causais, K, p=0.3, n_caso=4110, n_ctrl=13569, alfa=5e-8):
    """Quantos loci um GWAS deste tamanho acharia se R2 estivesse repartido em
    `n_causais` variantes comuns de efeito igual (EMENDAS.md 3).

    Sem fórmula de conversão de escala: as frequências alélicas em casos e controles
    saem das penetrâncias do próprio modelo de limiar, e o qui-quadrado é o do teste
    de frequência alélica. Serve para checar se um R2 alto é compatível com um GWAS
    que achou três loci — a objeção mais forte contra a leitura da curva.
    """
    from scipy.stats import chi2, ncx2
    v = R2 / n_causais                                   # variância por variante
    a = np.sqrt(v / (2 * p * (1 - p)))                   # efeito por alelo
    k = np.array([0, 1, 2])
    f = np.array([(1 - p) ** 2, 2 * p * (1 - p), p * p])
    if R2 >= 1.0:
        raise ValueError("poder de descoberta não é definido sem variância residual (R2 = 1)")
    pen = norm.cdf((a * (k - 2 * p) - norm.isf(K)) / np.sqrt(1 - R2))
    pa = float((f * pen * k / 2).sum() / (f * pen).sum())          # freq. do alelo em casos
    pu = float((f * (1 - pen) * k / 2).sum() / (f * (1 - pen)).sum())
    pbar = (2 * n_caso * pa + 2 * n_ctrl * pu) / (2 * n_caso + 2 * n_ctrl)
    ncp = (pa - pu) ** 2 / (pbar * (1 - pbar) * (1 / (2 * n_caso) + 1 / (2 * n_ctrl)))
    poder = float(ncx2.sf(chi2.isf(alfa, 1), 1, ncp))
    return {"R2": R2, "n_causais": n_causais, "maf": p,
            "variancia_por_variante": v, "or_por_alelo": float(np.exp(np.log(pa / (1 - pa))
                                                                     - np.log(pu / (1 - pu)))),
            "ncp": float(ncp), "poder_por_variante": poder,
            "loci_esperados": n_causais * poder}


def causais_minimos(R2, K, p=0.3, loci_observados=3, lo=50, hi=1_000_000, n=241):
    """Menor número de variantes causais de efeito igual (entre `lo` e `hi`) em que um
    GWAS deste tamanho acharia no máximo `loci_observados` loci com essa R2.

    Varredura log-espaçada, não busca binária: `loci_esperados` NÃO é monótono em n_causais
    — com muitas variantes o poder encosta no próprio alfa e a contagem esperada volta a
    subir (falso-positivo). Devolve também se alguma n_causais MAIOR volta a ficar
    incompatível, para que o relatório não leia o valor como um limite limpo.

    O GCST90001389 reproduz 3 loci genome-wide neste repositório
    (pipeline/reports/relatorio_qc_gwas_gcst90001389.md).
    """
    grade = np.geomspace(lo, hi, n)
    esp = np.array([poder_descoberta(R2, float(m), K, p=p)["loci_esperados"] for m in grade])
    ok = np.where(esp <= loci_observados)[0]
    if len(ok) == 0:
        return {"minimo": None, "nao_monotono": False,
                "motivo": f"nenhuma poligenia entre {lo} e {hi} compatível com {loci_observados} loci"}
    i = int(ok[0])
    return {"minimo": float(grade[i]), "loci_esperados_no_minimo": float(esp[i]),
            "nao_monotono": bool((esp[i:] > loci_observados).any()),
            "maior_incompativel": (float(grade[i:][esp[i:] > loci_observados][-1])
                                   if (esp[i:] > loci_observados).any() else None)}


def _ida_e_volta(R2, n_loci, K, p=0.3):
    """Gera os RR por genótipo de um escore aditivo com variância R2 no modelo de limiar
    e devolve a R2 recuperada por `r2_de_modelo_rr` (validação da conversão)."""
    from scipy.stats import binom
    n = 2 * n_loci
    a = np.sqrt(R2 / (n * p * (1 - p)))
    k = np.arange(n + 1)
    f = binom.pmf(k, n, p)
    risco = norm.cdf((a * (k - n * p) - norm.isf(K)) / np.sqrt(1 - R2))
    rr = risco / (f * risco).sum()
    rec = r2_de_modelo_rr(f / f.sum(), rr, K)
    return {"R2_verdadeira": R2, "R2_recuperada": rec, "erro_relativo": rec / R2 - 1}


def r2_que_casa_rr(alvo_rr, q, K, lo=1e-6, hi=1.0):
    """Menor R2 cujo estrato q tem risco relativo igual a alvo_rr (busca binária)."""
    if risco_estrato(hi, q, K) / K < alvo_rr:
        return None
    for _ in range(80):
        mid = (lo + hi) / 2
        if risco_estrato(mid, q, K) / K < alvo_rr:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def r2_que_casa_auc(alvo_auc, K, lo=1e-6, hi=1.0):
    for _ in range(60):
        mid = (lo + hi) / 2
        if auc_limiar(mid, K) < alvo_auc:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def r2_viavel(q, K, limite=N_FEASIVEL, anos=5, hr=0.5):
    """Menor R2 em que o estrato q leva o ensaio a <= `limite` participantes."""
    f = lambda r2: ensaio(risco_estrato(r2, q, K) / K, anos=anos, hr=hr)["n_participantes"]
    if f(1.0) > limite:
        return None
    lo, hi = 1e-6, 1.0
    for _ in range(80):
        mid = (lo + hi) / 2
        if f(mid) > limite:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


# ----------------------------------------------------------------- Monte Carlo
def monte_carlo(R2, q, K, n=10_000_000, semente=20261228):
    """Refutação 1 do plano: RR do estrato e AUC por simulação, sem as fórmulas acima."""
    rng = np.random.default_rng(semente)
    T = norm.isf(K)
    g = rng.normal(0, np.sqrt(R2), n)
    L = g + rng.normal(0, np.sqrt(1 - R2), n)
    doente = L > T
    corte = np.quantile(g, 1 - q)
    topo = g >= corte
    rr = doente[topo].mean() / doente.mean()
    # AUC por amostragem pareada
    gc, gk = g[doente], g[~doente]
    m = min(len(gc), 2_000_000)
    a = rng.choice(gc, m, replace=True)
    b = rng.choice(gk, m, replace=True)
    return {"rr_medio": float(rr), "auc": float((a > b).mean() + 0.5 * (a == b).mean()),
            "casos_simulados": int(doente.sum()), "n": n, "semente": semente}


# ------------------------------------------------------------------------ main
def main(teto_json, prefixo):
    pub = json.load(open(teto_json))
    princ = pub["cenarios"]["principal (129 + STX6 + GAL3ST1)"]
    so129 = pub["cenarios"]["só códon 129"]

    # --- E2: R2 já explicado pelos loci conhecidos, pelas duas rotas do plano
    freqs, rrs = reconstroi_genotipos(pub)
    r2_rota_a = r2_de_modelo_rr(freqs, rrs, K_CENTRAL)
    r2_rota_b = r2_que_casa_rr(princ["topos"]["1%"]["rr_medio"], 0.01, K_CENTRAL)
    r2_auc = r2_que_casa_auc(princ["auc"], K_CENTRAL)
    e2 = {
        "rota_a_conversao_liability": r2_rota_a,
        "rota_b_casa_rr_1pct": r2_rota_b,
        "rota_c_casa_auc": r2_auc,
        "rr_1pct_publicado": princ["topos"]["1%"]["rr_medio"],
        "auc_publicada": princ["auc"],
        "var_log_rr_publicada": princ["var_log_rr"],
        "rr_1pct_reproduzido_pela_rota_a": risco_estrato(r2_rota_a, 0.01, K_CENTRAL) / K_CENTRAL,
        "auc_reproduzida_pela_rota_a": auc_limiar(r2_rota_a, K_CENTRAL),
        "so_codon129_rota_a": r2_de_modelo_rr(*reconstroi_genotipos(pub, "só códon 129"), K_CENTRAL),
        "so_codon129_rr_1pct_publicado": so129["topos"]["1%"]["rr_medio"],
        # Por que as rotas divergem (EMENDAS.md 1): o escore dos loci conhecidos tem um
        # RR MÁXIMO, e nenhum estrato pode passar dele. O códon 129 tem três categorias
        # em U (MM 2,62, MV 1, VV 3,10) e responde por quase toda a variância.
        "rr_max_modelo_publicado": princ["rr_max"],
        "rr_max_so_codon129": so129["rr_max"],
        "fracao_da_variancia_que_vem_do_129":
            r2_de_modelo_rr(*reconstroi_genotipos(pub, "só códon 129"), K_CENTRAL) / r2_rota_a,
        "rr_1pct_de_escore_normal_com_a_R2_do_129":
            risco_estrato(r2_de_modelo_rr(*reconstroi_genotipos(pub, "só códon 129"), K_CENTRAL),
                          0.01, K_CENTRAL) / K_CENTRAL,
    }

    # --- E1 e E3: a curva
    curva = [linha(r2, q, K_CENTRAL) for r2 in GRADE_R2 for q in QS]
    # a linha "hoje": R2 dos loci conhecidos, se o escore fosse normal
    hoje = {str(q): {**linha(r2_rota_a, q, K_CENTRAL),
                     "n_genotipados": linha(r2_rota_a, q, K_CENTRAL)["n_participantes"] / q}
            for q in (0.001, 0.01, 0.10)}
    hoje["auc"] = auc_limiar(r2_rota_a, K_CENTRAL)
    aucs = {str(r2): auc_limiar(r2, K_CENTRAL) for r2 in GRADE_R2}
    inversao = {
        f"q={q}": {"R2_viavel_100k": r2_viavel(q, K_CENTRAL),
                   "n_em_R2_1.0": linha(1.0, q, K_CENTRAL)["n_participantes"],
                   "n_em_R2_0.30": linha(0.30, q, K_CENTRAL)["n_participantes"]}
        for q in QS
    }

    # --- sensibilidades (refutação 3) e preditor imperfeito (refutação 4)
    sens = {
        "K": {str(k): {"rr_1pct_R2_0.30": risco_estrato(0.30, 0.01, k) / k,
                       "n_1pct_R2_0.30": ensaio(risco_estrato(0.30, 0.01, k) / k)["n_participantes"],
                       "R2_viavel_100k_q0.01": r2_viavel(0.01, k)}
              for k in (K_CENTRAL,) + K_FAIXA},
        "ensaio": {f"anos={a},hr={h}": {
            "n_1pct_R2_0.30": ensaio(risco_estrato(0.30, 0.01, K_CENTRAL) / K_CENTRAL,
                                     anos=a, hr=h)["n_participantes"],
            "R2_viavel_100k_q0.01": r2_viavel(0.01, K_CENTRAL, anos=a, hr=h)}
            for a, h in ((5, 0.5), (10, 0.5), (5, 0.7), (10, 0.7))},
        "preditor_imperfeito": {
            f"h2={h2},rho2={r}": linha(h2 * r, 0.01, K_CENTRAL)
            for h2 in (0.30, 1.00) for r in (0.25, 0.50, 1.00)},
    }

    # --- o custo que a seleção por genótipo transfere: menos gente acompanhada, mais
    #     gente genotipada. Não existe q que minimize os dois (n_genotipados é mínimo
    #     justamente em q = 1, isto é, sem seleção nenhuma).
    rastreio = {
        str(r2): {q: {"n_participantes": linha(r2, q, K_CENTRAL)["n_participantes"],
                      "n_genotipados": linha(r2, q, K_CENTRAL)["n_participantes"] / q,
                      "rr_medio": linha(r2, q, K_CENTRAL)["rr_medio"]}
                  for q in (0.001, 0.01, 0.10)}
        for r2 in GRADE_R2
    }
    rastreio["sem_selecao_q_1"] = {"n_participantes": ensaio(1.0)["n_participantes"],
                                   "n_genotipados": 0.0}

    # --- validações (refutações 1 e 5)
    val = {
        "monte_carlo": {f"R2={r2},q={q}": {"formula_rr": risco_estrato(r2, q, K_CENTRAL) / K_CENTRAL,
                                           "formula_auc": auc_limiar(r2, K_CENTRAL),
                                           **monte_carlo(r2, q, K_CENTRAL)}
                        for r2, q in ((0.30, 0.01), (0.30, 0.10), (0.10, 0.01))},
        "bordas": {"R2=0,q=0.01_rr": risco_estrato(0.0, 0.01, K_CENTRAL) / K_CENTRAL,
                   "R2=0_auc": auc_limiar(0.0, K_CENTRAL),
                   "q=1,R2=0.30_rr": risco_estrato(0.30, 1.0, K_CENTRAL) / K_CENTRAL},
        # Por que o modelo discreto de 3 loci fica abaixo da curva contínua de mesma R2:
        # com poucos loci o escore não tem cauda. Convergência exata (binomial).
        "convergencia_discreto_para_continuo": {
            f"R2={r2}": {"continuo_rr_1pct": risco_estrato(r2, 0.01, K_CENTRAL) / K_CENTRAL,
                         **{f"{L}_loci": escore_discreto(r2, L, 0.01, K_CENTRAL)
                            for L in (3, 10, 30, 100, 300, 1000)}}
            for r2 in (round(r2_rota_a, 6), 0.30)},
        "rr_maximo_possivel_no_modelo_publicado": princ["rr_max"],
        # Objeção do revisor (EMENDAS 3): um R2 alto seria incompatível com um GWAS que
        # achou só três loci? Quantos loci cada combinação (R2, nº de variantes causais)
        # faria aparecer neste tamanho de amostra.
        "compatibilidade_com_a_descoberta": {
            f"R2={r2},causais={mc},maf={maf}": poder_descoberta(r2, mc, K_CENTRAL, p=maf)
            for r2 in (0.10, 0.30, 0.60) for mc in (100, 1000, 10000) for maf in (0.1, 0.3)},
        "causais_minimos_compativeis_com_3_loci": {
            str(r2): {f"maf={maf}": causais_minimos(r2, K_CENTRAL, p=maf) for maf in (0.1, 0.3)}
            for r2 in (0.05, 0.10, 0.20, 0.30, 0.50, 0.70, 0.90)},
        # Ida e volta: parte-se do modelo de limiar com R2 conhecido, geram-se os RR por
        # genótipo e devolve-se a R2 com r2_de_modelo_rr. Testa a conversão, não a repete.
        "ida_e_volta_conversao": {
            f"R2={r2},L={L}": _ida_e_volta(r2, L, K_CENTRAL)
            for r2 in (0.02, 0.05, 0.20, 0.50) for L in (3, 50)},
        # Aproximação fechada de cauda: RR(q) ~ [1 - Phi(Phi^-1(1-q) - c*sqrt(R2))]/q,
        # c = T/(1-R2). Vale só enquanto o risco é minúsculo (R2 pequeno); serve de
        # terceira rota independente nesse regime.
        "aproximacao_de_cauda": {
            f"R2={r2}": {"aprox": float(norm.sf(norm.isf(0.01)
                                                - norm.isf(K_CENTRAL) / (1 - r2) * np.sqrt(r2)) / 0.01),
                         "exato": risco_estrato(r2, 0.01, K_CENTRAL) / K_CENTRAL}
            for r2 in (0.0173, 0.05, 0.10, 0.30)},
    }

    saida = {
        "entradas": {"K_central": K_CENTRAL, "K_faixa": list(K_FAIXA), "incidencia_65_esporadica": INC65,
                     "qs": list(QS), "grade_R2": list(GRADE_R2), "limiar_viabilidade": N_FEASIVEL,
                     "teto_prevencao_json": teto_json},
        "E2_r2_dos_loci_conhecidos": e2,
        "E1_curva": curva,
        "E1_hoje_r2_dos_loci_conhecidos": hoje,
        "E3_auc_teto": aucs,
        "E1_inversao": inversao,
        "sensibilidades": sens,
        "rastreio": rastreio,
        "validacoes": val,
    }
    with open(f"{prefixo}.json", "w") as f:
        json.dump(saida, f, indent=1, ensure_ascii=False)
    with open(f"{prefixo}.tsv", "w") as f:
        cols = ["R2", "q", "rr_medio", "risco_absoluto", "um_em", "fracao_casos", "n_participantes"]
        f.write("\t".join(cols) + "\n")
        for d in curva:
            f.write("\t".join(f"{d[c]:.6g}" for c in cols) + "\n")
    print(f"{prefixo}.json e {prefixo}.tsv escritos", flush=True)
    print("R2 dos loci conhecidos (rota a):", round(r2_rota_a, 4),
          "| rota b:", round(r2_rota_b or -1, 4), "| por AUC:", round(r2_auc, 4), flush=True)
    for q in QS:
        print(f"q={q}: R2 viável(<=100k) = {inversao[f'q={q}']['R2_viavel_100k']}",
              f"| n(R2=0,30) = {inversao[f'q={q}']['n_em_R2_0.30']:.3g}",
              f"| n(R2=1,0) = {inversao[f'q={q}']['n_em_R2_1.0']:.3g}", flush=True)


def reconstroi_genotipos(pub, cenario="principal (129 + STX6 + GAL3ST1)"):
    """Refaz os 27 (ou 3) genótipos de teto_prevencao a partir do próprio teto.json.

    Mesmo modelo: códon 129 com os riscos do modelo sombra, STX6 e GAL3ST1 aditivos no
    log do risco com |beta| e frequência do arquivo do GWAS; RR normalizado para média 1.
    """
    import itertools
    c129 = pub["codon129"]
    comps = [[(f, np.log(r)) for f, r in zip(c129["freq_129_MM_MV_VV"],
                                             [c129["rMM_vs_MV"], 1.0, c129["rVV_vs_MV"]])]]
    if cenario == "principal (129 + STX6 + GAL3ST1)":
        for g in ("STX6", "GAL3ST1"):
            b = abs(pub["loci_gwas"][g]["beta"]); p = pub["loci_gwas"][g]["eaf"]
            comps.append([((1 - p) ** 2, 0.0), (2 * p * (1 - p), b), (p * p, 2 * b)])
    elif cenario != "só códon 129":
        raise ValueError(cenario)
    f, lr = [], []
    for combo in itertools.product(*comps):
        f.append(float(np.prod([c[0] for c in combo])))
        lr.append(sum(c[1] for c in combo))
    f = np.array(f); rr = np.exp(np.array(lr))
    return f, rr / (f * rr).sum()


if __name__ == "__main__":
    main(*sys.argv[1:3])
