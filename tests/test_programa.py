"""`research/programa/PROGRAMA.md` é plano, não resultado: aqui travamos o que ele afirma.

Os números de viabilidade são recalculados por outro caminho (scipy, não `statistics`) e
comparados tanto com o JSON do script quanto com o texto do arquivo.
"""

import csv
import json
import re
from math import sqrt
from pathlib import Path

import pytest
from scipy import stats

RAIZ = Path(__file__).resolve().parent.parent
A = RAIZ / "research" / "programa"
TEXTO = (A / "PROGRAMA.md").read_text(encoding="utf-8")
# Junta o texto numa linha só, sem as marcas de citação, para procurar frases que quebram linha.
CORRIDO = " ".join(re.sub(r"(?m)^>[ \t]?", "", TEXTO).split())


@pytest.fixture(scope="module")
def saida():
    bruto = json.loads((A / "resultados" / "poder.json").read_text(encoding="utf-8"))
    return bruto


def _br(x, casas):
    return f"{x:.{casas}f}".replace(".", ",")


def test_entradas_do_camundongo_conferem_com_o_sha256():
    linha = (A / "sha256_entradas.txt").read_text(encoding="utf-8").split()
    import hashlib
    bruto = (A / "dados" / "hill2025_tabela1.tsv").read_bytes()
    assert hashlib.sha256(bruto).hexdigest() == linha[0]
    assert "10.1007/s00401-025-02946-8" in bruto.decode("utf-8")


def test_mde_da_camada_a_bate_por_outro_caminho(saida):
    """Menor efeito detectável com poder 80%, recalculado com scipy."""
    a = saida["camada_a_liquor"]
    assert a["proteinas_no_painel"] == 797
    assert sum(a["grupos"].values()) == 168 and a["casos"] == 126 and a["grupos"]["CTRL"] == 42
    assert set(a["grupos"]) == {"MM(V)1", "VV2", "MV2K", "CTRL"}
    for L in a["linhas"]:
        base = sqrt(1 / L["n1"] + 1 / L["n2"])
        uni = (stats.norm.ppf(0.95) + stats.norm.ppf(0.8)) * base
        bonf = (stats.norm.ppf(1 - 0.05 / 797 / 2) + stats.norm.ppf(0.8)) * base
        assert L["mde_unilateral_0_05"] == pytest.approx(uni, abs=5e-4)
        assert L["mde_bonferroni_797"] == pytest.approx(bonf, abs=5e-4)
        # A tabela do PROGRAMA.md traz os dois valores, com duas casas e vírgula.
        assert f"| **{_br(uni, 2)} DP** | {_br(bonf, 2)} DP |" in CORRIDO, L["comparacao"]
    poder = a["poder_se_o_efeito_for"]
    for d, p in poder.items():
        esperado = 1 - stats.norm.cdf(stats.norm.ppf(0.95) - float(d) / sqrt(1 / 126 + 1 / 42))
        assert p == pytest.approx(esperado, abs=5e-3)
    assert (f"{_br(poder['0.2'], 2)} para 0,2 DP; **{_br(poder['0.3'], 2)} para 0,3 DP**;"
            f" {_br(poder['0.4'], 2)} para 0,4 DP; {_br(poder['0.5'], 2)} para 0,5 DP") in CORRIDO
    # Um nulo com esse poder não exclui nada, e o texto tem de dizer isso.
    assert poder["0.3"] < 0.6 and "não exclui nada" in CORRIDO


def test_taxa_de_ataque_do_camundongo(saida):
    """Mantel-Haenszel refeito da tabela publicada, estratificado por diluição."""
    c = saida["camada_c_camundongo"]
    with open(A / "dados" / "hill2025_tabela1.tsv", encoding="utf-8") as f:
        linhas = list(csv.DictReader((x for x in f if not x.startswith("#")), delimiter="\t"))
    a_t = sum(int(r["casos_wt"]) for r in linhas)
    n_wt = sum(int(r["n_wt"]) for r in linhas)
    c_t = sum(int(r["casos_ko"]) for r in linhas)
    n_ko = sum(int(r["n_ko"]) for r in linhas)
    assert c["agregado_wt"] == f"{a_t}/{n_wt}" == "27/51"
    assert c["agregado_ko"] == f"{c_t}/{n_ko}" == "19/56"
    num = sum(int(r["casos_wt"]) * (int(r["n_ko"]) - int(r["casos_ko"])) / (int(r["n_wt"]) + int(r["n_ko"]))
              for r in linhas)
    den = sum((int(r["n_wt"]) - int(r["casos_wt"])) * int(r["casos_ko"]) / (int(r["n_wt"]) + int(r["n_ko"]))
              for r in linhas)
    assert c["or_mantel_haenszel"] == pytest.approx(num / den, abs=5e-3)
    # A razão de chances aponta para o Stx6+/+ adoecer mais, como o artigo diz.
    assert c["or_mantel_haenszel"] > 1 and a_t / n_wt > c_t / n_ko
    # Cada OR por dose tem de bater com a publicada, onde ela é finita.
    for d, r in zip(c["doses"], linhas):
        assert d["or_publicada"] == r["or_publicada"]
        if d["or_nossa"] is not None:
            assert d["or_nossa"] == pytest.approx(float(r["or_publicada"]), abs=5e-3), d["diluicao"]
    # O ponto da camada C: o p estratificado é mais fraco que o publicado.
    assert c["p_publicado_do_genotipo"] == 0.050
    assert 0.05 < c["p_mantel_haenszel"] < 0.2
    assert (f"**27/51 contra 19/56**; razão de chances de Mantel-Haenszel **{_br(c['or_mantel_haenszel'], 1)}**"
            in CORRIDO)
    assert (f"**p = {_br(c['p_mantel_haenszel'], 3)}**, contra o **p = {_br(c['p_publicado_do_genotipo'], 3)}**"
            in CORRIDO)
    # A pendência da dose letal foi resolvida pelo portão de arte prévia: vira ambiguidade declarada.
    ld50 = c["ld50_log10_publicada"]
    assert ld50["a_conferir"] is False
    assert ld50["leitura_coerente_com_a_taxa_de_ataque"] == {"Stx6-/-": 5.82, "Stx6+/+": 6.61}
    assert ld50["diferenca"] == 0.79 and ld50["diferenca_reed_muench"] == 0.5
    assert "respectively" in ld50["frase_do_artigo"]
    assert "As duas leituras não cabem na mesma frase." in CORRIDO
    assert "**5,82 no Stx6−/− e 6,61 no Stx6+/+**" in CORRIDO
    assert "0,5 log por Reed e Muench" in CORRIDO


def test_o_programa_nao_se_passa_por_pre_registro():
    assert "**Isto não é um pré-registro.**" in CORRIDO
    assert "publicado na `main` antes** de o dado ser lido" in CORRIDO
    # Camada A continua cega; camada C não, e o texto declara as duas coisas.
    assert "nenhum valor dela foi lido" in CORRIDO
    assert "Declaração de cegueira" in CORRIDO and "Eu **já li** essa tabela" in CORRIDO


def test_nao_afirma_resultado_novo_nem_clinica():
    assert "Nenhum resultado novo sobre a sCJD é afirmado aqui" in CORRIDO
    assert "colocalização não é mediação" in CORRIDO.lower()
    for proibida in ("deve ser tratado", "recomendamos tratar", "prova que", "cura"):
        assert proibida not in CORRIDO.lower(), proibida
    # Nenhuma linha do FINDINGS.md pode nascer de um plano.
    achados = (RAIZ / "FINDINGS.md").read_text(encoding="utf-8")
    assert "research/programa" not in achados


def test_dados_externos_citados_com_identificador():
    for ident in ("syn51824537", "syn51471422", "GCST90435377", "GCST90435378",
                  "10.1186/s40478-025-02168-9", "10.1007/s00401-025-02946-8"):
        assert ident in TEXTO, ident
    # Os GWAS de duração e idade de início existem no repositório como entrada conhecida.
    rota2 = (RAIZ / "research" / "inflacao_gwas_rota2" / "PLANO.md").read_text(encoding="utf-8")
    assert "GCST90435378" in rota2 and "GCST90435377" in rota2


def test_o_indice_de_research_aponta_para_o_programa():
    leia = (RAIZ / "research" / "README.md").read_text(encoding="utf-8")
    assert leia.count("programa/PROGRAMA.md") >= 2  # inglês e português


# --- as seis rotas sobre a tabela publicada, recalculadas por statsmodels e scipy ---------

@pytest.fixture(scope="module")
def tabela():
    with open(A / "dados" / "hill2025_tabela1.tsv", encoding="utf-8") as f:
        return list(csv.DictReader((x for x in f if not x.startswith("#")), delimiter="\t"))


def _colapsada(linhas):
    a = sum(int(r["casos_wt"]) for r in linhas)
    b = sum(int(r["n_wt"]) for r in linhas) - a
    c = sum(int(r["casos_ko"]) for r in linhas)
    d = sum(int(r["n_ko"]) for r in linhas) - c
    return a, b, c, d


def test_a_or_publicada_da_linha_combinada_e_a_bruta(saida, tabela):
    """O ponto da camada C: 2,19 é a razão de chances sem ajuste por dose."""
    c = saida["camada_c_camundongo"]
    a, b, ck, d = _colapsada(tabela)
    assert (a, b, ck, d) == (27, 24, 19, 37)
    assert c["or_agregada"] == pytest.approx(a * d / (b * ck), abs=5e-3) == 2.19
    assert c["publicado"]["or_combinada"] == 2.19 and c["or_publicada_e_a_bruta"] is True
    # E o ajuste por dose afasta a estimativa do nulo, em vez de aproximá-la.
    assert c["ajuste_por_dose_afasta_do_nulo"] is True
    assert c["or_mantel_haenszel"] > c["or_agregada"]
    assert 'é a **bruta**' in CORRIDO and "27·37 ÷ 24·19" in CORRIDO


def test_intervalos_da_or_bruta_por_tres_rotas(saida, tabela):
    """Wald, perfil de verossimilhança e exato condicional: nenhum reproduz o IC publicado."""
    from math import exp, log
    c = saida["camada_c_camundongo"]
    a, b, ck, d = _colapsada(tabela)
    ponto = log(a * d / (b * ck))
    ep = sqrt(1 / a + 1 / b + 1 / ck + 1 / d)
    wald = [exp(ponto - 1.96 * ep), exp(ponto + 1.96 * ep)]
    assert c["ic95_bruta_woolf"] == pytest.approx(wald, abs=5e-3)
    # Perfil: conferido contra a mesma verossimilhança resolvida por scipy.
    from scipy import optimize
    def perfil(theta):
        def nll(x):
            p2 = 1 / (1 + exp(-x)); o = exp(theta)
            p1 = min(max(o * p2 / (1 - p2 + o * p2), 1e-12), 1 - 1e-12)
            p2 = min(max(p2, 1e-12), 1 - 1e-12)
            return -(a * log(p1) + b * log(1 - p1) + ck * log(p2) + d * log(1 - p2))
        return -optimize.minimize_scalar(nll, bounds=(-12, 12), method="bounded").fun
    alvo = perfil(ponto) - stats.chi2.ppf(0.95, 1) / 2
    lo = optimize.brentq(lambda x: perfil(x) - alvo, ponto - 6, ponto - 1e-9)
    hi = optimize.brentq(lambda x: perfil(x) - alvo, ponto + 1e-9, ponto + 6)
    assert c["ic95_bruta_perfil"] == pytest.approx([exp(lo), exp(hi)], abs=5e-3)
    # O IC publicado fica de fora das três rotas, e o texto diz isso sem chamar de erro.
    pub = c["publicado"]["ic_combinada"]
    assert c["ic_publicado_reproduzido"] is False
    assert not (abs(pub[1] - c["ic95_bruta_woolf"][1]) < 0.05
                or abs(pub[1] - c["ic95_bruta_perfil"][1]) < 0.05)
    assert "não reproduzido" in CORRIDO and "não declara" in CORRIDO


def test_logistica_genotipo_mais_dose_bate_com_statsmodels(saida, tabela):
    """A logística do script (só biblioteca padrão) contra a do statsmodels."""
    import numpy as np
    import statsmodels.api as sm
    c = saida["camada_c_camundongo"]
    for chave, coluna in (("logistica_dose_fator", "fator"), ("logistica_dose_linear", "linear")):
        X, suc, fal = [], [], []
        for k, r in enumerate(tabela):
            for g, casos, total in ((1, int(r["casos_wt"]), int(r["n_wt"])),
                                    (0, int(r["casos_ko"]), int(r["n_ko"]))):
                extra = ([1.0 if k == j else 0.0 for j in range(1, len(tabela))] if coluna == "fator"
                         else [float(np.log10(float(r["diluicao"])))])
                X.append([1.0, float(g)] + extra)
                suc.append(casos); fal.append(total - casos)
        X = np.array(X); endog = np.column_stack([suc, fal])
        m = sm.GLM(endog, X, family=sm.families.Binomial()).fit()
        b, ep = m.params[1], m.bse[1]
        d = c[chave]
        assert d["or"] == pytest.approx(float(np.exp(b)), abs=5e-3), chave
        assert d["ic95_wald"] == pytest.approx(
            [float(np.exp(b - 1.96 * ep)), float(np.exp(b + 1.96 * ep))], abs=5e-2), chave
        assert d["p_wald"] == pytest.approx(float(m.pvalues[1]), abs=5e-4), chave
        m0 = sm.GLM(endog, np.delete(X, 1, axis=1), family=sm.families.Binomial()).fit()
        assert d["qui2_razao_verossimilhancas"] == pytest.approx(2 * (m.llf - m0.llf), abs=5e-3)
    # O P = 0,0500 publicado é reproduzido pela rota com a dose linear.
    assert c["logistica_dose_linear"]["p_wald"] == 0.05
    assert c["logistica_dose_fator"]["or"] == pytest.approx(3.013, abs=5e-3)


def test_exato_condicional_e_fisher(saida, tabela):
    """Convolução exata do script contra a hipergeométrica do scipy, e Fisher na colapsada."""
    import numpy as np
    c = saida["camada_c_camundongo"]
    dist = {0: 1.0}
    observado = 0
    for r in tabela:
        aw, nw = int(r["casos_wt"]), int(r["n_wt"])
        ak, nk = int(r["casos_ko"]), int(r["n_ko"])
        observado += aw
        h = {k: float(stats.hypergeom.pmf(k, nw + nk, aw + ak, nw))
             for k in range(max(0, aw + ak - nk), min(nw, aw + ak) + 1)}
        novo = {}
        for s, pr in dist.items():
            for k, q in h.items():
                novo[s + k] = novo.get(s + k, 0.0) + pr * q
        dist = novo
    acima = sum(pr for s, pr in dist.items() if s >= observado)
    abaixo = sum(pr for s, pr in dist.items() if s <= observado)
    e = c["exato_condicional"]
    assert e["soma_observada"] == observado == 27
    assert e["p_unilateral"] == pytest.approx(acima, abs=5e-4)
    assert e["p_bilateral"] == pytest.approx(min(1.0, 2 * min(acima, abaixo)), abs=5e-4)
    a, b, ck, d = _colapsada(tabela)
    assert c["p_por_rota"]["fisher_colapsada"] == pytest.approx(
        float(stats.fisher_exact([[a, b], [ck, d]])[1]), abs=5e-4)
    sem = stats.chi2_contingency([[a, b], [ck, d]], correction=False)
    com = stats.chi2_contingency([[a, b], [ck, d]], correction=True)
    assert c["p_por_rota"]["pearson_colapsada_sem_correcao"] == pytest.approx(float(sem[1]), abs=5e-4)
    assert c["p_por_rota"]["pearson_colapsada_com_correcao"] == pytest.approx(float(com[1]), abs=5e-4)


def test_a_faixa_de_p_esta_na_tabela_do_programa(saida):
    """Toda rota entra no PROGRAMA.md com o mesmo valor que o script imprimiu."""
    c = saida["camada_c_camundongo"]
    baixo, alto = c["faixa_de_p"]
    assert (baixo, alto) == (min(c["p_por_rota"].values()), max(c["p_por_rota"].values()))
    assert f"vai de **{_br(baixo, 3)} a {_br(alto, 3)}**" in CORRIDO
    for nome, valor in c["p_por_rota"].items():
        assert f"| {_br(valor, 3)} |" in CORRIDO, nome
    # A direção é a mesma em todas, e o texto não pode dizer que uma delas decide a questão.
    assert "a direção não muda em nenhuma delas" in CORRIDO
    assert c["or_mantel_haenszel"] > 1 and c["or_agregada"] > 1


def test_ic_da_or_estratificada_contem_o_nulo(saida):
    """O ponto estratificado é maior, e ainda assim o intervalo inclui 1: o texto tem de dizer."""
    c = saida["camada_c_camundongo"]
    lo, hi = c["ic95_mantel_haenszel_rbg"]
    assert lo < 1 < hi
    assert f"({_br(lo, 3)} a {_br(hi, 3)} por" in CORRIDO


def test_o_curso_da_doenca_no_camundongo_entra_com_numero(saida):
    """Hill 2025 publica o lado animal da predição da Subida 1; o programa cita os dois números."""
    s = saida["camada_c_camundongo"]["sem_efeito_no_curso"]
    assert s["incubacao_ko_dias"] == [139, 134, 141] and s["incubacao_wt_dias"] == [140.5, 139, 144]
    assert "mediana 139 dias (IC95% 134–141)" in CORRIDO and "140,5 (139–144)" in CORRIDO


# --- o portão de arte prévia -----------------------------------------------------------

def test_o_portao_de_arte_previa_existe_e_cita_as_fontes():
    """O portão é arquivo, não promessa: as citações literais ficam travadas aqui."""
    arte = (A / "ARTE_PREVIA.md").read_text(encoding="utf-8")
    corrido = " ".join(re.sub(r"(?m)^>[ \t]?", "", arte).split())
    for trecho in (
        "there was no evidence that the sCJD genetic susceptibility genes, STX6 or GAL3ST1",
        "no evidence that SNPs at the STX6 or GAL3ST1 loci have any effect on clinical phenotypes",
        "reduced in Stx6−/− mice by a log order of magnitude relative to Stx6+/+ mice",
        "the 'cell regulation' panel",
        "incubation times (Stx6−/− median [95% confidence interval] = 139 days [134–141]",
    ):
        assert trecho in corrido, trecho
    for ident in ("10.1371/journal.pone.0304528", "10.3390/ijms21249425",
                  "10.1007/s00401-025-02946-8", "10.1186/s40478-025-02168-9"):
        assert ident in arte, ident
    # Estado de cegueira declarado braço a braço, e a Camada A ainda cega.
    assert "Estado de cegueira e exposição prévia, por braço" in corrido
    assert "Nenhum anexo `.xlsx` aberto." in corrido
    assert "| Camada C — camundongo | **não cego** |" in corrido
    # E o PROGRAMA.md aponta para ele.
    assert "ARTE_PREVIA.md" in TEXTO


def test_o_programa_nao_se_diz_mais_inedito_onde_ha_negativo_publicado():
    """A correção central do portão: a literatura já respondeu, sem número."""
    assert "nunca foram olhados neles **por nós**" in CORRIDO
    assert "Mas a literatura já olhou, e disse que não há nada." in CORRIDO
    assert "ele **mede** um" in CORRIDO
    assert "negativo narrativo" in CORRIDO
    assert '"sem evidência" não vira "sem efeito"' in CORRIDO
    # A predição vira margem declarada, não "nenhum efeito".
    assert "**Predição, reescrita:**" in CORRIDO
    assert "contido numa margem declarada antes de abrir o arquivo" in CORRIDO
    assert "o beta se refere\nao alelo menor".replace("\n", " ") in CORRIDO


def test_bloqueios_da_camada_b_conferidos_na_fonte():
    """O que depende do usuário foi conferido na API do Synapse e na página do deCODE."""
    assert "a restrição é de autoassinatura, sem certificação nem perfil validado" in CORRIDO
    assert "manutenção anunciada até 2027-01-04" in CORRIDO
    assert "Nenhuma restrição de acesso no arquivo nem na pasta" in CORRIDO
    assert "conferidos na fonte em 2026-12-31" in CORRIDO
