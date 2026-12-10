# -*- coding: utf-8 -*-
"""Issue #13: colocalização de KIAA1614 com o mesmo pipeline de STX6.

O GWAS completo não é versionado. Os caches de KIAA1614 têm exatamente as
mesmas variantes dos de STX6 (conferido abaixo), então a entrada versionada
de STX6 (as 390 variantes do GWAS casadas com a meta) dá o mesmo casamento
para KIAA1614, e o relatório é reproduzido sem o GWAS."""
import re
import sys
from pathlib import Path

import pytest

BASE = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(BASE / "pipeline" / "lib"), str(BASE / "pipeline" / "scripts"),
                str(BASE / "tests")]
import coloc_kiaa1614 as K  # noqa: E402
import coloc_meta_stx6 as M  # noqa: E402
import fontes_qtl as F  # noqa: E402
import harmoniza as H  # noqa: E402
from test_coloc_pipeline import mini_gwas  # noqa: E402

RELATORIO = BASE / "pipeline" / "reports" / "relatorio_coloc_kiaa1614.md"


@pytest.fixture(scope="module")
def a():
    return K.analisar(mini_gwas()[0])


def test_caches_kiaa1614_conferem_com_a_proveniencia():
    meta, regs = F.carregar_proveniencia("KIAA1614")
    assert "ENSG00000135835" in meta["filtro_ge"]
    stx6 = F.datasets("ge")
    assert [r["dataset_id"] for r in regs] == [r["dataset_id"] for r in stx6]
    assert [r["n_amostras"] for r in regs] == [r["n_amostras"] for r in stx6]
    for r in regs:
        cache = F.DATA / F.nome_cache(r)
        assert F.sha256_arquivo(cache) == r["sha256"], cache.name
        assert len(cache.read_text().splitlines()) == r["linhas"]


def test_mesmas_variantes_que_stx6():
    """Premissa da reprodução sem o GWAS completo."""
    ps, _ = M.carregar_eqtl("STX6")
    pk, _ = M.carregar_eqtl("KIAA1614")
    for ds in ps:
        assert set(ps[ds]) == set(pk[ds]), ds
    assert set(H.meta_ivw(ps)[0]) == set(H.meta_ivw(pk)[0])


def test_stx6_reproduz_a_analise_principal(a):
    assert a["STX6"]["n"] == 390
    assert a["STX6"]["pp"][4] == pytest.approx(0.979605, abs=1e-6)
    assert a["STX6"]["pp_p12"][4] == pytest.approx(0.8277, abs=5e-5)


def test_kiaa1614_aponta_para_outra_variante(a):
    k = a["KIAA1614"]
    assert k["n"] == 390
    assert k["pp"][3] == pytest.approx(0.9997, abs=5e-5)
    assert k["pp"][4] < 1e-4 and k["pp_p12"][4] < 1e-4
    assert k["eqtl_lider"]["pos"] == 180_901_122
    assert k["eqtl_lider"]["p_gwas"] > 0.5
    assert a["sobreposicao"]["n_comuns"] == 0
    assert not a["sobreposicao"]["mesma_variante_top"]


def test_sentido_no_lider_do_gwas(a):
    for g in ("STX6", "KIAA1614"):
        assert a[g]["sentido"]["risco_aumenta_expressao"] is True
    assert a["KIAA1614"]["sentido"]["z_eqtl"] == pytest.approx(-4.49, abs=5e-3)


def test_relatorio_versionado_e_o_que_o_script_gera(tmp_path, monkeypatch):
    monkeypatch.setattr(K, "REPORTS", tmp_path)
    monkeypatch.setattr(K, "ENTRADA_R", tmp_path / "entrada.tsv")
    K.main(mini_gwas()[0])

    def sem_data(t):
        return re.sub(r"\b20\d\d-\d\d-\d\d\b", "<data>", t)
    gerado = (tmp_path / "relatorio_coloc_kiaa1614.md").read_text(encoding="utf-8")
    assert sem_data(gerado) == sem_data(RELATORIO.read_text(encoding="utf-8"))
    # valor a valor, não byte a byte: p_de_z usa math.erfc, cujo último dígito
    # pode variar com a libm da máquina (o CI e o ambiente local diferem)
    versionada = BASE / "pipeline" / "data" / "kiaa1614_crosscheck_input.tsv"
    ger = (tmp_path / "entrada.tsv").read_text().splitlines()
    ver = versionada.read_text().splitlines()
    assert ger[0] == ver[0] and len(ger) == len(ver) == 391
    for lg, lv in zip(ger[1:], ver[1:]):
        g, v = lg.split("\t"), lv.split("\t")
        assert g[:3] == v[:3] and g[9] == v[9]
        assert [float(x) for x in g[3:9] + g[10:]] == pytest.approx(
            [float(x) for x in v[3:9] + v[10:]], rel=1e-12)


@pytest.mark.parametrize("arq,dec", [("docs/en/scientists.md", "."),
                                     ("docs/pt-BR/cientistas.md", ","),
                                     ("docs/es/cientificos.md", "."),
                                     ("preprint/manuscrito_preprint.md", ".")])
def test_numeros_de_kiaa1614_nos_textos_sao_os_calculados(a, arq, dec):
    k = a["KIAA1614"]
    txt = (BASE / arq).read_text(encoding="utf-8")
    h3 = f"{k['pp'][3]:.4f}".replace(".", dec)
    h4 = f"{k['pp'][4]:.0e}"                       # '4e-06'
    mant, exp = h4.split("e")
    h4_txt = mant + "×10⁻" + str(int(exp[1:])).translate(
        str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹"))
    gtex = next(x[2] for x in k["por_conjunto"] if x[1] == "QTD000176")
    assert h3 in txt, (arq, h3)
    assert h4_txt in txt, (arq, h4_txt)
    assert f"{gtex:.2f}".replace(".", dec) in txt, (arq, gtex)


def test_relatorio_sai_mesmo_sem_o_lider_do_gwas(tmp_path, monkeypatch):
    """Sem a variante líder no índice, o sentido fica indisponível e o
    relatório ainda é escrito (achado do CodeRabbit no PR #21)."""
    gwas = {pos: v for pos, v in mini_gwas()[0].items()
            if pos != M.LEAD_GWAS_B37}
    monkeypatch.setattr(K, "REPORTS", tmp_path)
    monkeypatch.setattr(K, "ENTRADA_R", tmp_path / "entrada.tsv")
    K.main(gwas)
    txt = (tmp_path / "relatorio_coloc_kiaa1614.md").read_text(encoding="utf-8")
    assert "não está entre as variantes casadas" in txt
    assert "Separar os sinais pede" in txt


def test_conjuntos_pareados_por_id_e_nao_por_posicao():
    a = [("A", "Q1", 1, 0, 1, 1e-3), ("B", "Q2", 2, 0, 1, 1e-3)]
    b = [("B", "Q2", 20, 0, 1, 1e-4), ("A", "Q1", 10, 0, 1, 1e-4)]
    pares = K.parear_conjuntos(a, b)
    assert [(x[1], y[1]) for x, y in pares] == [("Q1", "Q1"), ("Q2", "Q2")]
    with pytest.raises(SystemExit):
        K.parear_conjuntos(a, b[:1])
    with pytest.raises(SystemExit):
        K.parear_conjuntos(a, [b[0], b[0]])
