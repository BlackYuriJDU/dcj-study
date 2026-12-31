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
    assert c["ld50_log10_publicada"]["a_conferir"] is True and "precisa ser conferida" in CORRIDO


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
