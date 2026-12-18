"""Comparação com o repositório ssri-m (GSE124571): recalcula os números do relatório
a partir dos arquivos versionados e confere o texto."""
import importlib.util
import json
from pathlib import Path

import pytest

RAIZ = Path(__file__).resolve().parents[1]
BASE = RAIZ / "research" / "comparacao_ssri_m"


@pytest.fixture(scope="module")
def res():
    spec = importlib.util.spec_from_file_location("comparacao_ssri_m", BASE / "scripts" / "compara.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod.compara()


def test_json_versionado_igual_ao_recalculado(res):
    gravado = json.loads((BASE / "resultados" / "comparacao.json").read_text(encoding="utf-8"))
    assert gravado == json.loads(json.dumps(res))


def test_desenho_do_ssri_m(res):
    s = res["ssri_m"]
    assert s["n_sCJD_no_desenho"] == 11
    assert s["replica_tecnica_contada_como_caso"] is True
    assert s["n_genes_DEG"] == 2560
    assert s["fracao_DEG_com_abs_logFC_maior_1"] == 1.0
    assert res["matriz_GEO_valor_max"] > 1000  # escala linear


def test_cenarios(res):
    assert res["genes_q005_por_cenario"] == {
        "linear_11_sCJD": 1559, "linear_10_sCJD": 137, "log2_11_sCJD": 2443, "log2_10_sCJD": 923,
    }
    assert res["ssri_m_genes_que_passam_no_correto"] == 858
    assert res["ssri_m_genes_que_nao_passam_no_correto"] == 1702
    assert res["direcao_concordante"] == 857
    assert res["ssri_m_genes_que_passam_correto_com_fc15"] == 430


def test_bate_com_o_censo(res):
    """447 genes com o critério descritivo: o mesmo número do relatório do censo."""
    linhas = (RAIZ / "research" / "censo" / "GSE124571" / "resultados" / "genes_criterio_descritivo.tsv").read_text(encoding="utf-8").splitlines()
    assert res["correto_q005_fc15"] == len(linhas) - 1 == 447


def test_prnp_codon129(res):
    p = res["prnp_codon129"]
    assert p["plddt"] == pytest.approx(85.12)
    assert p["dssp"] == "E"
    assert round(p["plddt_medio_23_120"], 1) == 40.1
    assert round(p["plddt_medio_121_230"], 1) == 83.7


def test_texto_do_relatorio(res):
    t = (BASE / "RELATORIO.md").read_text(encoding="utf-8")
    c = res["genes_q005_por_cenario"]
    for n in (c["linear_11_sCJD"], c["linear_10_sCJD"], c["log2_11_sCJD"], c["log2_10_sCJD"],
              res["ssri_m_genes_que_passam_no_correto"], res["ssri_m_genes_que_nao_passam_no_correto"],
              res["direcao_concordante"], res["ssri_m_genes_que_passam_correto_com_fc15"]):
        assert str(n) in t
    assert f"{res['matriz_GEO_valor_max']:.2f}" in t
    assert f"−{abs(res['ssri_m']['logFC_min']):.1f}" in t and f"{res['ssri_m']['logFC_max']:.1f}" in t
