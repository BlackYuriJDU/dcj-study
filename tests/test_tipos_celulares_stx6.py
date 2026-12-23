"""Protege os números de research/onda2_stx6_tipos_celulares/ (PR #63).

Os arquivos de resultado (resultado_n192.tsv, resultado_n100.tsv, q4_poder.tsv, v1_resultado.tsv) foram gerados
pelos scripts da pasta com o GWAS completo, que não é versionado. Estes testes conferem o que dá para conferir sem
ele: os dados derivados batem com a proveniência, as classes seguem a regra do plano, o ajuste de Benjamini-Hochberg
do sentido do efeito é recalculável a partir dos z, e cada número citado no RELATORIO.md e no FINDINGS.md é o que
está nas tabelas."""
import csv
import hashlib
import math
import re
import statistics
import sys
from decimal import ROUND_HALF_UP, Decimal
from pathlib import Path

import pytest

RAIZ = Path(__file__).resolve().parents[1]
PASTA = RAIZ / "research" / "onda2_stx6_tipos_celulares"
sys.path.insert(0, str(RAIZ / "pipeline" / "lib"))
sys.path.insert(0, str(RAIZ / "pipeline" / "scripts"))
sys.path.insert(0, str(PASTA / "scripts"))
import coloc_tipos_celulares as CT  # noqa: E402
from stats_core import fdr_bh  # noqa: E402

NOMES_PT = {
    "Oligodendrócitos": "Oligodendrocytes",
    "Neurônios excitatórios": "Excitatory_neurons",
    "Neurônios inibitórios": "Inhibitory_neurons",
    "Astrócitos": "Astrocytes",
    "OPCs/COPs": "OPCs_COPs",
    "Células endoteliais": "Endothelial_cells",
    "Micróglia": "Microglia",
}


def _tsv(nome):
    with open(PASTA / nome, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def _resultado(nome="resultado_n192.tsv"):
    return {(r["gene"], r["tipo"]): r for r in _tsv(nome)}


def _num(texto):
    """'0,978' ou '+10,66' ou '−1,61' -> float."""
    return float(texto.replace("**", "").replace("−", "-").replace(",", ".").strip())


def _arred(valor, casas=2):
    """Arredondamento escolar (0,695 -> 0,70), como no texto, sobre o valor escrito na tabela."""
    return float(Decimal(valor).quantize(Decimal(1).scaleb(-casas), rounding=ROUND_HALF_UP))


def _testados(gene="stx6"):
    return {t: r for (g, t), r in _resultado().items() if g == gene and r["n_var"] != "0"}


# ---------------------------------------------------------------- dados e proveniência

def test_dados_derivados_batem_com_o_sha256_da_proveniencia():
    linhas = [l for l in (PASTA / "dados" / "proveniencia_bryois.tsv").read_text().splitlines()
              if l and not l.startswith("#")]
    tabela = list(csv.DictReader(linhas, delimiter="\t"))
    assert len(tabela) == 16
    for r in tabela:
        arquivo = PASTA / "dados" / r["arquivo"]
        assert hashlib.sha256(arquivo.read_bytes()).hexdigest() == r["sha256"], r["arquivo"]
        assert len(arquivo.read_text().splitlines()) == int(r["gravadas"]), r["arquivo"]


def test_erro_padrao_derivado_confere_com_p_e_beta():
    """Coluna 7 = |beta| / |Φ⁻¹(p/2)|, a regra validada em V1."""
    from statistics import NormalDist
    N = NormalDist()
    for arquivo in sorted((PASTA / "dados").glob("bryois_*_stx6.tsv")):
        for linha in arquivo.read_text().splitlines():
            f = linha.split("\t")
            p, beta, se = float(f[4]), float(f[5]), float(f[6])
            assert se == pytest.approx(abs(beta) / -N.inv_cdf(p / 2), rel=1e-9), (arquivo.name, f[0])


def test_v1_passa_nos_criterios_do_plano():
    """PLANO.md: erro mediano ≤ 5% e máximo ≤ 20% em cada conjunto."""
    linhas = [l for l in (PASTA / "v1_resultado.tsv").read_text().splitlines() if l and not l.startswith("V1:")]
    tabela = list(csv.DictReader(linhas, delimiter="\t"))
    assert len(tabela) == 3
    for r in tabela:
        assert float(r["erro_mediano"]) <= 0.05 and float(r["erro_maximo"]) <= 0.20
        assert r["passa"] == "sim"


# ---------------------------------------------------------------- regra de classificação

@pytest.mark.parametrize("nome", ["resultado_n192.tsv", "resultado_n100.tsv"])
def test_classes_seguem_a_regra_do_plano(nome):
    for (gene, tipo), r in _resultado(nome).items():
        if r["n_var"] == "0":
            assert r["classe"] == "não testado pelo Bryois", (gene, tipo)
            continue
        susie = None if r["PP.H4_susie_max"] == "sem CS" else float(r["PP.H4_susie_max"])
        esperada = CT.classificar(float(r["PP.H4_ABF"]), susie, float(r["PP.H3_ABF"]))
        assert r["classe"] == esperada, (gene, tipo)


def test_n_do_eqtl_nao_muda_classes_nem_coloc_susie():
    a, b = _resultado("resultado_n192.tsv"), _resultado("resultado_n100.tsv")
    assert a.keys() == b.keys()
    for k in a:
        assert a[k]["classe"] == b[k]["classe"], k
        assert a[k]["PP.H4_susie_max"] == b[k]["PP.H4_susie_max"], k


def test_so_oligodendrocitos_colocalizam_e_kiaa1614_nao_dispara():
    res = _resultado()
    colocaliza = sorted(k for k, r in res.items() if r["classe"] == "colocaliza")
    assert colocaliza == [("stx6", "Oligodendrocytes")]
    assert res[("kiaa1614", "Oligodendrocytes")]["classe"] == "discordante"


# ---------------------------------------------------------------- sentido do efeito (BH)

def test_bh_do_sentido_no_lider_e_recalculavel():
    z = {t: float(r["z_lider(alelo_risco)"]) for t, r in _testados().items()}
    assert len(z) == 7
    q = fdr_bh([(t, math.erfc(abs(v) / math.sqrt(2))) for t, v in z.items()])
    assert q["Excitatory_neurons"] == pytest.approx(0.011, abs=0.001)
    assert q["Inhibitory_neurons"] == pytest.approx(0.034, abs=0.001)
    abaixo = sorted(t for t, v in q.items() if v < 0.05)
    assert abaixo == ["Excitatory_neurons", "Inhibitory_neurons", "Oligodendrocytes"]
    assert all(z[t] > 0 for t in abaixo)
    p_oligo = math.erfc(z["Oligodendrocytes"] / math.sqrt(2))
    assert f"{p_oligo:.1e}" == "1.6e-26"


# ---------------------------------------------------------------- números citados no texto

def _tabela_relatorio():
    texto = (PASTA / "RELATORIO.md").read_text()
    secao = texto.split("## 3. Tabela", 1)[1].split("## 4.", 1)[0]
    linhas = [l for l in secao.splitlines() if l.startswith("| ") and not l.startswith("| Tipo") and "---" not in l]
    return {c[0]: c for c in ([x.strip() for x in l.strip("|").split("|")] for l in linhas)}


def test_tabela_do_relatorio_bate_com_resultado_e_poder():
    tabela = _tabela_relatorio()
    res = _testados()
    poder = {(r["tipo"], r["lambda"]): float(r["poder(H4susie>=0.8)"]) for r in _tsv("q4_poder.tsv")}
    assert set(NOMES_PT) <= set(tabela) and "Pericitos" in tabela
    for pt, tipo in NOMES_PT.items():
        c, r = tabela[pt], res[tipo]
        assert _num(c[1]) == float(r["PP.H3_ABF"]), pt
        assert _num(c[2]) == float(r["PP.H4_ABF"]), pt
        assert _num(c[3]) == float(r["PP.H4_ABF(p12=5e-6)"]), pt
        assert c[4].replace("*", "") == r["PP.H4_susie_max"].replace(".", ","), pt
        assert _num(c[5]) == float(r["z_lider(alelo_risco)"]), pt
        assert c[6] == r["classe"], pt
        if tipo == "Oligodendrocytes":
            continue
        assert _num(c[7]) == poder[(tipo, "obs")], pt
        assert _num(c[8]) == pytest.approx(poder[(tipo, "6.0")], abs=0.0051), pt


def test_faixas_citadas_no_relatorio():
    texto = (PASTA / "RELATORIO.md").read_text()
    res = _testados()
    poder = _tsv("q4_poder.tsv")
    h4_neg = [float(r["PP.H4_ABF"]) for t, r in res.items() if t != "Oligodendrocytes"]
    assert (round(min(h4_neg), 2), round(max(h4_neg), 2)) == (0.04, 0.59)
    assert "PP.H4 de 0,04 a 0,59" in texto
    obs = [float(r["poder(H4susie>=0.8)"]) for r in poder if r["lambda"] == "obs"]
    assert max(obs) <= 0.12 and "entre 0 e 0,12" in texto
    z6 = [float(r["poder(H4susie>=0.8)"]) for r in poder if r["lambda"] == "6.0"]
    assert (_arred(100 * min(z6), 0), _arred(100 * max(z6), 0)) == (91, 94) and "91–94%" in texto
    z8 = [float(r["poder(H4susie>=0.8)"]) for r in poder if r["lambda"] == "8.0"]
    assert (_arred(100 * min(z8), 0), max(z8)) == (99, 1.0) and "99–100%" in texto
    # coloc.susie com as 295 variantes orientadas pelo painel (erro de alelos achado na conferência cega 08)
    assert "0,996" not in texto and "PP.H4 0,978 (ABF) e 0,957 (coloc.susie)" in texto
    # correlação dos z de STX6 e KIAA1614 nas 353 variantes da janela, citada em Q5
    for tipo, r in (("Oligodendrocytes", "0,85"), ("Excitatory_neurons", "0,24"), ("Astrocytes", "−0,01")):
        a = {l[0]: l[5] / l[6] for l in CT.ler(PASTA / "dados" / f"bryois_{tipo}_stx6.tsv")}
        b = {l[0]: l[5] / l[6] for l in CT.ler(PASTA / "dados" / f"bryois_{tipo}_kiaa1614.tsv")}
        k = sorted(set(a) & set(b))
        assert len(k) == 353
        c = statistics.correlation([a[x] for x in k], [b[x] for x in k])
        assert f"{_arred(c):.2f}".replace(".", ",").replace("-", "−") == r, (tipo, c)
    # o poder é por valor de z simulado, não para "z ≥ 6", e não compara tamanhos de efeito entre tipos
    assert "z ≥ 6" not in texto and "do tamanho do de oligodendrócitos" not in texto
    k = _resultado()[("kiaa1614", "Oligodendrocytes")]
    assert _arred(k["PP.H4_ABF"]) == 0.82 and _arred(k["PP.H4_ABF(p12=5e-6)"]) == 0.70
    assert "PP.H4 0,82 no ABF, 0,70 com p12 = 5e-6" in texto


def test_linha_do_findings_bate_com_o_resultado():
    texto = (RAIZ / "FINDINGS.md").read_text()
    linha = next(l for l in texto.splitlines() if "onda2_stx6_tipos_celulares" in l)
    o = _resultado()[("stx6", "Oligodendrocytes")]
    k = _resultado()[("kiaa1614", "Oligodendrocytes")]
    assert f"PP.H4 {float(o['PP.H4_ABF']):.3f} (ABF), {float(o['PP.H4_susie_max']):.3f} (coloc.susie)" in linha
    assert f"+{float(o['z_lider(alelo_risco)']):.2f}" in linha
    assert "PP.H4 0.04–0.59" in linha and "0–0.12" in linha and "91–94%" in linha
    assert "z = 6" in linha and "99–100% at z = 8" in linha and "z ≥ 6" not in linha
    assert f"PP.H4 {_arred(k['PP.H4_ABF']):.2f}; {_arred(k['PP.H4_ABF(p12=5e-6)']):.2f} at p12" in linha
    assert re.search(r"\| Reproduction \(of Küçükali 2025\)", linha)
