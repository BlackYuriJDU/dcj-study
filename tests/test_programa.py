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
    """Os números da Camada A são os do plano congelado, e fecham pela t não central.

    Erro 81: este teste recalculava pela NORMAL e exigia 0,44 e 0,86 DP no texto, enquanto o
    plano, no mesmo repositório, publicava 0,445 e 0,885. Travava o valor já corrigido.
    """
    a = saida["camada_a_liquor"]
    plano = json.loads((RAIZ / a["fonte"]).read_text(encoding="utf-8"))
    assert a["ensaios_no_painel"] == plano["ensaios_no_painel"] == 797
    assert a["proteinas_distintas_no_painel"] == plano["proteinas_distintas_no_painel"] == 796
    assert sum(a["grupos"].values()) == 168 and a["casos"] == 126 and a["grupos"]["CTRL"] == 42
    assert set(a["grupos"]) == {"MM(V)1", "VV2", "MV2K", "CTRL"}
    assert len(a["linhas"]) == 3
    for L in a["linhas"]:
        gl, base = L["n1"] + L["n2"] - 4, sqrt(1 / L["n1"] + 1 / L["n2"])
        assert L["graus_de_liberdade"] == gl
        # No MDE publicado, a t não central tem de dar 80% de poder (três casas de arredondamento).
        for campo, alfa in (("mde_unilateral_0_05", 0.05),
                            ("mde_bonferroni_797_unilateral", 0.05 / 797),
                            ("mde_bonferroni_797_bilateral", 0.05 / 797 / 2)):
            tc = stats.t.isf(alfa, gl)
            abaixo, acima = (stats.nct.sf(tc, gl, (L[campo] + e) / base) for e in (-6e-4, 6e-4))
            assert abaixo < 0.80 < acima, (L["comparacao"], campo)
        linha = (f"| {L['n1']} + {L['n2']} | **{_br(L['mde_unilateral_0_05'], 3)} DP** | "
                 f"{_br(L['mde_bonferroni_797_unilateral'], 3)} DP | "
                 f"{_br(L['mde_bonferroni_797_bilateral'], 3)} DP |")
        assert f"| {L['comparacao']} {linha}".lower() in CORRIDO.lower(), linha
    poder = a["poder_se_o_efeito_for"]
    for d, p in poder.items():
        esperado = stats.nct.sf(stats.t.isf(0.05, 164), 164, float(d) / sqrt(1 / 126 + 1 / 42))
        assert p == pytest.approx(esperado, abs=6e-4), d
    pct = {d: f"{p * 100:.0f}%" for d, p in poder.items()}
    assert (f"{pct['0.2']} para 0,2 DP; **{pct['0.3']} para 0,3 DP**; {pct['0.4']} para 0,4 DP; "
            f"{pct['0.5']} para 0,5 DP") in CORRIDO
    # Um nulo com esse poder não exclui nada, e o texto tem de dizer isso.
    assert poder["0.3"] < 0.6 and "não exclui nada" in CORRIDO
    assert "Os MDE são **cota inferior**" in CORRIDO


def test_o_passo_2_da_escada_conta_as_rotas_que_lista():
    escada = " ".join((A / "ESCADA.md").read_text(encoding="utf-8").split())
    lista = re.search(r"(\w+) rotas sobre a Tabela 1 de Hill 2025 — (.*?) —", escada)
    rotas = [r for r in re.split(r", (?:e )?(?=[A-Zl]|exato)", re.sub(r"\([^)]*\)", "", lista[2])) if r]
    assert (lista[1], len(rotas)) == ("cinco", 5), rotas


def test_797_sao_ensaios_e_nao_proteinas():
    """Erro 82: a unidade corrigida no plano não tinha chegado às outras cópias."""
    for arquivo in (A / "PROGRAMA.md", A / "ARTE_PREVIA.md", A / "ESCADA.md", RAIZ / "CHANGELOG.md"):
        texto = " ".join(arquivo.read_text(encoding="utf-8").split())
        assert not re.search(r"797 proteínas", texto), f"{arquivo.name} chama ensaio de proteína"
    assert "797 ensaios (796 proteínas distintas)" in CORRIDO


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
    # A atribuição é a leitura pelo antecedente mais próximo, e a diferença bate com o artigo.
    assert ld50["leitura_coerente_com_a_taxa_de_ataque"] == {"Stx6-/-": 5.82, "Stx6+/+": 6.61}
    assert ld50["diferenca"] == pytest.approx(0.79, abs=1e-9)
    assert "antecedente" in ld50["ambiguidade"]
    # E o texto não acusa mais o artigo de se contradizer.
    assert "não cabem na mesma frase" not in CORRIDO
    assert "uma** leitura consistente" in CORRIDO or "uma leitura consistente" in CORRIDO
    assert ld50["leitura_coerente_com_a_taxa_de_ataque"] == {"Stx6-/-": 5.82, "Stx6+/+": 6.61}
    assert ld50["diferenca"] == 0.79 and ld50["diferenca_reed_muench"] == 0.5
    assert "respectively" in ld50["frase_do_artigo"]
    assert "Há dois antecedentes possíveis para o" in CORRIDO
    assert "**5,82 no Stx6−/− e 6,61 no Stx6+/+**" in CORRIDO
    assert "0,5 log por Reed e Muench" in CORRIDO


def test_o_programa_nao_se_passa_por_pre_registro():
    assert "**Isto não é um pré-registro.**" in CORRIDO
    assert "publicado na `main` antes** de o dado ser lido" in CORRIDO
    # Camada A: exposição parcial declarada (erros 54 e 87). "Nenhum valor dela", sem dizer de
    # quem, lê-se como "da tabela", que é falso. Camada C não é cega.
    assert "nenhum valor da sintaxina-6 foi lido" in CORRIDO
    assert "nenhum valor dela foi lido" not in CORRIDO.lower()
    assert "12 células de desfecho foram vistas por acidente" in CORRIDO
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
    import statsmodels.api as sm
    t2x2 = sm.stats.Table2x2([[a, b], [ck, d]])
    # O IC publicado fica de fora das três rotas, nos DOIS limites, e isso é calculado.
    pub = c["publicado"]["ic_combinada"]
    rotas = c["rotas_do_ic_publicado"]
    for nome in ("woolf", "perfil", "exato_condicional"):
        lo, hi = rotas[nome]
        assert not (abs(lo - pub[0]) < 0.05 and abs(hi - pub[1]) < 0.05), nome
        assert not abs(hi - pub[1]) < 0.05, nome
    assert c["ic_publicado_reproduzido"] is False
    # E o Woolf do script é o mesmo intervalo que o statsmodels dá para a mesma tabela.
    assert list(t2x2.oddsratio_confint()) == pytest.approx(rotas["woolf"], abs=5e-3)
    # O ponto médio em log do IC publicado não cai sobre a estimativa: não é log-simétrico.
    assert abs(sqrt(pub[0] * pub[1]) - c["or_agregada"]) > 0.03
    assert "não reproduzido" in CORRIDO and "não declara" in CORRIDO
    assert "não é log-simétrico" in CORRIDO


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
    # O p da rota linear é 0,050037: arredonda para 0,0500, mas NÃO é a rota do artigo,
    # que declara "genotype and dose as factors" e dá 0,0493. O texto não pode inverter isso.
    assert c["logistica_dose_linear"]["p_wald"] == 0.05
    assert c["logistica_dose_fator"]["p_wald"] == 0.0493
    assert "with genotype and dose as factors" in CORRIDO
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
    assert len(c["p_por_rota"]) == 8, "a tabela e o texto dizem oito rotas"
    assert "oito rotas" in CORRIDO and "seis rotas" not in CORRIDO
    assert f"vai de **{_br(baixo, 3)} a {_br(alto, 3)}**" in CORRIDO
    # Cada p tem de estar na linha que nomeia a sua própria rota, não em qualquer célula.
    rotulos = {
        "logistica_dose_fator_razao_verossimilhancas": "razão de verossimilhanças",
        "pearson_colapsada_sem_correcao": "sem correção",
        "logistica_dose_fator_wald": "dose como fator, Wald",
        "logistica_dose_linear_wald": "dose linear em log10, Wald",
        "fisher_colapsada": "Fisher exato",
        "pearson_colapsada_com_correcao": "com correção |",
        "exato_condicional_estratificado": "exato condicional estratificado",
        "mantel_haenszel_com_correcao": "Mantel-Haenszel com correção",
    }
    linhas = [l for l in TEXTO.splitlines() if l.startswith("| ")]
    for nome, valor in c["p_por_rota"].items():
        marca = rotulos[nome]
        casando = [l for l in linhas if marca in l and f"| {_br(valor, 3)} |" in l]
        assert len(casando) == 1, (nome, marca, _br(valor, 3))
    # A faixa é de p bilaterais, e o unilateral fica fora dela, declarado.
    assert c["faixa_de_p_e_bilateral"] is True
    assert c["p_unilateral_fora_da_faixa"] < baixo
    assert "Todos os oito são **bilaterais**" in CORRIDO
    # A direção é a mesma em todas, e o texto não pode dizer que uma delas decide a questão.
    assert "a direção não muda em nenhuma delas" in CORRIDO
    assert c["or_mantel_haenszel"] > 1 and c["or_agregada"] > 1


def test_ic_da_or_estratificada_contem_o_nulo(saida):
    """O ponto estratificado é maior, e ainda assim o intervalo inclui 1: o texto tem de dizer."""
    c = saida["camada_c_camundongo"]
    lo, hi = c["ic95_mantel_haenszel_rbg"]
    assert lo < 1 < hi
    # O texto tem de nomear a rota junto do intervalo, porque a outra rota exclui o 1.
    assert f"({_br(lo, 3)}–{_br(hi, 3)})" in CORRIDO
    fator = c["logistica_dose_fator"]["ic95_wald"]
    assert fator[0] > 1, "a logística ajustada exclui o 1, e o texto diz isso"
    assert f"({_br(fator[0], 3)}–{_br(fator[1], 3)})" in CORRIDO
    assert "contém o 1 por Mantel-Haenszel" in CORRIDO and "exclui o 1" in CORRIDO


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
    # Estado de cegueira declarado braço a braço. Este teste exigia a frase "nenhuma
    # célula … foi lida", que era falsa: travava o erro em vez de impedi-lo (erro 54).
    assert "Estado de cegueira e exposição prévia, por braço" in corrido
    assert "nenhuma célula de log2FC, beta, P ou Q foi lida" not in corrido.lower()
    assert "| Camada A — sintaxina-6 no líquor | **parcial, com exposição declarada** |" in corrido
    assert "4E-BP1, 5'-NT e AARSD1" in corrido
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


def test_o_limite_do_nao_replicou_no_leste_asiatico(saida):
    """A conta do GWAS chinês, por simulação independente da fórmula do script.

    O script usa a aproximação normal do teste alélico. Aqui o poder é medido por
    simulação do próprio teste qui-quadrado sobre contagens de alelos, que é outra rota.
    """
    import numpy as np
    from math import exp, log

    r = saida["replicacao_leste_asiatico"]
    n_casos, n_ctrl = r["coorte"]["casos"], r["coorte"]["controles"]
    assert (n_casos, n_ctrl) == (143, 301)

    # Controle positivo: a rotina reproduz o MDE que o próprio artigo publica.
    pc = r["controle_positivo"]
    assert pc["or_publicada"] == 2.40
    assert pc["erro_relativo"] < 0.05, pc

    rng = np.random.default_rng(20261231)
    repeticoes = 20000
    for linha in r["linhas"]:
        f = linha["freq_do_alelo_de_risco"]
        razao = exp(linha["beta_europeu_por_alelo"])
        # Frequência nos casos a partir da razão de chances por alelo.
        chance = f / (1 - f) * razao
        f_casos = chance / (1 + chance)
        a = rng.binomial(2 * n_casos, f_casos, repeticoes)
        b = rng.binomial(2 * n_ctrl, f, repeticoes)
        na, nb = 2 * n_casos, 2 * n_ctrl
        # Qui-quadrado 2x2 sem correção, em forma fechada, vetorizado.
        total = na + nb
        linha1, col1 = a + b, na
        esperado = linha1 * col1 / total
        var = linha1 * (total - linha1) * col1 * (total - col1) / (total**3)
        x2 = (a - esperado) ** 2 / var
        poder_simulado = float((x2 > 3.841458820694124).mean())
        assert abs(poder_simulado - linha["poder_para_o_efeito_europeu"]) < 0.025, (
            linha["gene"], poder_simulado, linha["poder_para_o_efeito_europeu"])
        # E o efeito europeu está muito abaixo do detectável: por isso p = 0,58 não diz nada.
        assert razao < linha["or_detectavel_alfa_0_05"]
        assert linha["p_na_coorte_chinesa"] == 0.58

    # A tabela do programa imprime os mesmos números que o script calcula.
    for pedaco in ("1,50", "1,54", "18%", "19%", "10.1002/alz.71999"):
        assert pedaco in TEXTO, pedaco


def test_a_segunda_passada_do_portao_esta_registrada():
    """Os quatro achados de §5 ficam travados pelas citações literais e pelos DOIs."""
    arte = (A / "ARTE_PREVIA.md").read_text(encoding="utf-8")
    corrido = " ".join(re.sub(r"(?m)^>[ \t]?", "", arte).split())
    for trecho in (
        "Beta coefficients from the linear model including age, sex, and diagnostic group",
        "Conversely, syntaxin-6 did not affect prion propagation kinetics or toxicity",
        "the European lead variants at STX6 and GAL3ST1 gave p = 0.58 in both cases",
        "80% power only for variants with OR",
        "Mendelian randomization prioritised causal proteins",
    ):
        assert trecho in corrido, trecho
    for ident in ("10.1007/s00401-026-03009-2", "10.1002/alz.71999",
                  "10.64898/2026.02.12.26345733", "10.1093/brain/awaf032"):
        assert ident in arte, ident
    # O INV da Camada A: estrutura conferida, e o número que ela produz.
    assert "797 × 7 comparações = 5.579 linhas" in corrido
    assert "Nada é filtrado por FDR" in corrido
    # O preprint entrou como resumo, e isso fica dito.
    assert "Só o resumo foi aberto" in corrido


def test_o_curso_do_camundongo_e_uma_frase_com_escopo():
    """Depois de Hill 2026, dizer "não mexe no curso" sem dizer "em príon" é falso."""
    corrido = " ".join(TEXTO.split())
    assert "Em príon, o camundongo diz" in corrido
    assert "a frase tem escopo, e o escopo é príon" in corrido
    assert "tauopatia" in corrido
    # E a Camada A não finge mais que o caveat da réplica de painel vale para ela.
    assert "não se aplica à sintaxina-6" in corrido
    assert "STX16" in corrido


def test_mantel_haenszel_tem_segunda_rota(saida, tabela):
    """O número-manchete da camada C recalculado pelo statsmodels, não só pelo script."""
    import numpy as np
    import statsmodels.api as sm

    c = saida["camada_c_camundongo"]
    # statsmodels quer a pilha de tabelas 2x2 no eixo 2.
    pilha = np.dstack([
        [[int(r["casos_wt"]), int(r["n_wt"]) - int(r["casos_wt"])],
         [int(r["casos_ko"]), int(r["n_ko"]) - int(r["casos_ko"])]]
        for r in tabela
    ])
    st = sm.stats.StratifiedTable(pilha)
    assert c["or_mantel_haenszel"] == pytest.approx(st.oddsratio_pooled, abs=5e-3)
    # O qui-quadrado com correção e o p: a rota que o braço usa como manchete.
    prova = st.test_null_odds(correction=True)
    assert c["qui2_mantel_haenszel"] == pytest.approx(float(prova.statistic), abs=5e-3)
    assert c["p_por_rota"]["mantel_haenszel_com_correcao"] == pytest.approx(
        float(prova.pvalue), abs=5e-4)
    # E o intervalo de Robins-Breslow-Greenland pela implementação deles.
    assert list(st.oddsratio_pooled_confint()) == pytest.approx(
        c["ic95_mantel_haenszel_rbg"], abs=5e-3)
    assert c["ic95_mantel_haenszel_rbg"][0] < 1 < c["ic95_mantel_haenszel_rbg"][1]


def test_o_ic_exato_condicional_bate_com_a_hipergeometrica_nao_central(saida, tabela):
    """O IC de Cornfield do script contra a distribuição do scipy, limite a limite."""
    from scipy.stats import nchypergeom_fisher
    from scipy.optimize import brentq

    c = saida["camada_c_camundongo"]
    a, b, ck, d = _colapsada(tabela)
    n1, n2, m1 = a + b, ck + d, a + ck

    def cauda(psi, acima):
        dist = nchypergeom_fisher(n1 + n2, n1, m1, psi)
        return float(dist.sf(a - 1)) if acima else float(dist.cdf(a))

    lo = brentq(lambda x: cauda(x, True) - 0.025, 1e-4, 50)
    hi = brentq(lambda x: cauda(x, False) - 0.025, 1e-4, 200)
    assert c["rotas_do_ic_publicado"]["exato_condicional"] == pytest.approx([lo, hi], abs=5e-3)


def test_nao_colapsabilidade_e_sensibilidade_ao_estrato_com_zero(saida, tabela):
    """O vão 2,19 -> 3,0 não é confundimento, e a direção não vem da célula com zero."""
    nc = saida["camada_c_camundongo"]["nao_colapsabilidade"]
    simulada = nc["colapsada_simulada"]
    # Uma OR condicional constante de 3,0 produz colapsada entre 1 e 3: é o efeito do estimador.
    for chave, valor in simulada.items():
        condicional = float(chave.rsplit("_", 1)[1])
        assert 1 < valor < condicional, (chave, valor)
    assert "não-colapsabilidade" in CORRIDO

    s = saida["camada_c_camundongo"]["sensibilidade_ao_estrato_zero"]
    # Recalculado aqui, por fora do script, a partir do TSV.
    def mh(linhas):
        num = den = 0.0
        for r in linhas:
            aw, nw = int(r["casos_wt"]), int(r["n_wt"])
            ak, nk = int(r["casos_ko"]), int(r["n_ko"])
            n = nw + nk
            num += aw * (nk - ak) / n
            den += (nw - aw) * ak / n
        return num / den
    assert s["or_mh_todos_os_estratos"] == pytest.approx(mh(tabela), abs=5e-3)
    assert s["or_mh_sem_a_diluicao_mais_alta"] == pytest.approx(mh(tabela[:-1]), abs=5e-3)
    assert s["or_mh_so_nas_duas_menores"] == pytest.approx(mh(tabela[:2]), abs=5e-3)
    assert s["direcao_sobrevive"] is True
    assert "2,694" in CORRIDO and "2,332" in CORRIDO


def test_as_fontes_do_programa_estao_no_sha256_e_a_citacao_confere():
    """O FONTES.tsv entra no selo, e a citação de Bentivenga 2026 é a conferida no Crossref."""
    import hashlib

    selo = dict(
        reversed(linha.split(maxsplit=1)[::-1])
        for linha in (A / "sha256_entradas.txt").read_text(encoding="utf-8").split("\n") if linha.strip()
    )
    selo = {}
    for linha in (A / "sha256_entradas.txt").read_text(encoding="utf-8").splitlines():
        if linha.strip():
            h, nome = linha.split()
            selo[nome] = h
    assert set(selo) == {"hill2025_tabela1.tsv", "FONTES.tsv"}
    for nome, h in selo.items():
        bruto = (A / "dados" / nome).read_bytes()
        assert hashlib.sha256(bruto).hexdigest() == h, nome
    fontes = (A / "dados" / "FONTES.tsv").read_text(encoding="utf-8")
    assert "Bentivenga GM" in fontes and "2026;14(1):14" in fontes
    assert "Mammana A et al., Acta Neuropathol Commun 2025;13:213" not in fontes
    # Os três artigos da segunda passada também entram na tabela de fontes.
    for doi in ("10.1007/s00401-026-03009-2", "10.1002/alz.71999", "10.64898/2026.02.12.26345733"):
        assert doi in fontes, doi


def test_a_ponte_de_escala_declara_a_unidade_de_cada_numero():
    """O 3,0 do camundongo é 'ter o gene'; apagar dá 0,33. Sem unidade, a comparação é falsa."""
    corrido = CORRIDO
    assert "chance de adoecer de **quem tem** o gene" in corrido
    assert "OR **0,33**" in corrido
    assert "por **alelo** de risco" in corrido
    # E a pergunta antiga, que comparava 3,0 com 1,16 sem unidade, não pode ter sobrado.
    assert "apagar o gene inteiro no camundongo dá razão de chances 3,0" not in corrido
