"""Protege research/onda3_codon129_contagens/ (issue #76): contagens da fonte, razões, regra do plano e números do texto."""
import csv
import importlib.util
from pathlib import Path

import pytest
from scipy.stats import chi2_contingency
from scipy.stats.contingency import odds_ratio

RAIZ = Path(__file__).resolve().parents[1]
D = RAIZ / "research" / "onda3_codon129_contagens"
spec = importlib.util.spec_from_file_location("codon129", D / "scripts" / "analise.py")
C = importlib.util.module_from_spec(spec)
spec.loader.exec_module(C)


def _res(nome):
    with open(D / "resultados" / nome, encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def _br(x, casas=2):
    return f"{float(x):.{casas}f}".replace("-", "−").replace(".", ",")


def test_contagens_reproduzem_as_estatisticas_do_artigo():
    """Tabela 2 (n e %) e Tabela 3 (p) de Bishop 2009: pega erro de transcrição."""
    ca, ctl = C.contagens()
    uk, esc = ctl["só UK DNA"], ctl["só doadores escoceses"]
    assert (ca.sum(), uk.sum(), esc.sum()) == (309, 192, 778)
    assert [round(100 * x / 309, 1) for x in ca] == [59.5, 21.4, 19.1]
    assert chi2_contingency([uk, esc])[1] == pytest.approx(0.185, abs=0.001)
    assert chi2_contingency([ca, uk])[1] < 0.001 and chi2_contingency([ca, esc])[1] < 0.001


def test_razoes_de_chances():
    ca, ctl = C.contagens()
    for r in _res("razoes.tsv"):
        i = 0 if r["contraste"].startswith("MM") else 2
        co = ctl[r["controles"]]
        o = odds_ratio([[int(ca[i]), int(ca[1])], [int(co[i]), int(co[1])]], kind="sample").statistic
        assert float(r["OR"]) == pytest.approx(o, rel=1e-4)
        assert r["modelo_no_IC"] == ("sim" if float(r["IC95_inf"]) <= float(r["modelo_sombra"]) <= float(r["IC95_sup"]) else "não") == "sim"


def test_teto_e_sombra_reproduzem_o_publicado_e_a_regra_do_plano():
    t = {r["codon129"]: r for r in _res("teto.tsv")}
    p, s = t["modelo sombra (publicado)"], t["controles somados"]
    assert _br(p["RR_topo1"]) == "2,07" and float(p["participantes"]) == pytest.approx(1.68e6, rel=0.01)
    assert float(s["RR_sup"]) <= 3 and float(s["part_inf"]) > 1e6            # regra do plano: "se mantém"
    assert float(t["só UK DNA"]["RR_sup"]) > 3                                # a sensibilidade que não passa
    import json
    J = json.load(open(RAIZ / "research/teto_prevencao/resultados/teto.json", encoding="utf-8"))
    g, (ca, ctl) = J["loci_gwas"], C.contagens()
    co = ctl["controles somados"]
    certo = [(g["STX6"]["beta"], g["STX6"]["eaf"]), (g["GAL3ST1"]["beta"], 1 - g["GAL3ST1"]["eaf"])]   # alelo T do GAL3ST1
    rr = C.topo1(C.razao(ca, co, 0)[0], C.razao(ca, co, 2)[0], co / co.sum(), certo, J["incidencia_65_esporadica"])[0]
    assert f"2,17 a {_br(rr)};" in (D / "RELATORIO.md").read_text(encoding="utf-8")
    # as fórmulas dos alvos devolvem os z do GWAS com os riscos do modelo sombra
    S = json.load(open(RAIZ / "research/onda2_prnp/dados/sombra_resumo.json", encoding="utf-8"))
    za, zh = C.alvos_sombra(S["rMM_vs_MV"], S["rVV_vs_MV"], S["freq_129_MM_MV_VV"])
    assert za == pytest.approx(S["z129_sombra"], abs=1e-3) and zh == pytest.approx(S["z_het_sombra"], abs=1e-3)
    assert all(r["dentro"] == "sim" for r in _res("sombra.tsv"))


def test_numeros_dos_textos():
    rel = (D / "RELATORIO.md").read_text(encoding="utf-8")
    for r in _res("razoes.tsv"):
        assert f"{_br(r['OR'])} ({_br(r['IC95_inf'])} a {_br(r['IC95_sup'])})" in rel
    for r in _res("teto.tsv")[1:]:
        assert f"{_br(r['RR_topo1'])} ({_br(r['RR_inf'])} a {_br(r['RR_sup'])})" in rel
        m = [_br(float(r[k]) / 1e6) for k in ("participantes", "part_inf", "part_sup")]
        assert f"{m[0]} ({m[1]} a {m[2]})" in rel and _br(r["AUC"], 3) in rel
    for r in _res("sombra.tsv")[:2]:
        assert f"{_br(r['previsto'], 1)} ({_br(r['IC95_inf'], 1)} a {_br(r['IC95_sup'], 1)}) | {_br(r['observado_no_GWAS'], 1)}" in rel
    fin = (RAIZ / "FINDINGS.md").read_text(encoding="utf-8")
    assert "2.17× (1.96 to 2.87)" in fin
