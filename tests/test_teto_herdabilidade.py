"""Testes do teto da estratificação genética sob herdabilidade arbitrária
(research/teto_herdabilidade).

Camadas, todas capazes de falhar quando a implementação está errada:

1. O plano continua congelado (sha256).
2. As quantidades centrais são RECALCULADAS por rotas independentes da do script:
   integral na escala de g (e não na de probabilidade), Monte Carlo, aproximação
   fechada de cauda e ida e volta da conversão para responsabilidade.
3. Cada número citado no RELATORIO.md é comparado com o JSON de resultados.
4. A regra de decisão do plano é conferida contra o número que a dispara.
"""
import hashlib
import importlib.util
import json
import pathlib
import re

import numpy as np
import pytest
from scipy.stats import norm

R = pathlib.Path(__file__).resolve().parents[1]
D = R / "research/teto_herdabilidade"
spec = importlib.util.spec_from_file_location("teto_h2", D / "scripts/teto_h2.py")
M = importlib.util.module_from_spec(spec)
spec.loader.exec_module(M)
J = json.load(open(D / "resultados/teto_h2.json", encoding="utf-8"))
REL = (D / "RELATORIO.md").read_text(encoding="utf-8")
K = J["entradas"]["K_central"]
CURVA = {(r["R2"], r["q"]): r for r in J["E1_curva"]}


# ------------------------------------------------------------------ 1. congelamento
def test_plano_congelado():
    h = hashlib.sha256((D / "PLANO.md").read_bytes()).hexdigest()
    assert h in (D / "CONGELAMENTO.md").read_text(encoding="utf-8"), (
        "PLANO.md mudou depois do congelamento: desvio vai em EMENDAS.md, não no plano")


def test_entradas_sao_as_mesmas_do_teto_prevencao():
    """Os dois cálculos têm de ser comparáveis: mesma prevalência, incidência e ensaio."""
    pub = json.load(open(R / "research/teto_prevencao/resultados/teto.json", encoding="utf-8"))
    assert K == pub["L_central"]
    assert J["entradas"]["incidencia_65_esporadica"] == pub["incidencia_65_esporadica"]
    assert sorted(J["entradas"]["K_faixa"]) == sorted(pub["L_faixa"])
    # mesma fórmula de eventos
    assert M.ensaio(1.0)["eventos"] == pytest.approx(
        pub["cenarios"]["principal (129 + STX6 + GAL3ST1)"]["topos"]["1%"]
           ["ensaio_5a_hr05_65mais"]["eventos"])


# --------------------------------------------------- 2. recálculo por rota independente
@pytest.mark.parametrize("R2,q", [(0.0173, 0.01), (0.05, 0.01), (0.30, 0.01), (0.30, 0.10),
                                  (0.10, 0.001)])
def test_risco_do_estrato_por_integral_em_g(R2, q):
    """Mesma média, integrada em g com densidade normal truncada (o script integra em u)."""
    s, se, T = np.sqrt(R2), np.sqrt(1 - R2), norm.isf(K)
    g = np.linspace(s * norm.isf(q), s * norm.isf(q) + 14 * s, 1_000_001)
    w = norm.pdf(g, scale=s)
    alvo = np.trapezoid(w * norm.cdf((g - T) / se), g) / np.trapezoid(w, g)
    assert M.risco_estrato(R2, q, K) == pytest.approx(alvo, rel=1e-4)


def test_monte_carlo_independente():
    """Simula pessoas e compara RR do 1% e AUC, sem usar nenhuma fórmula do script."""
    rng = np.random.default_rng(7)
    n, R2 = 4_000_000, 0.30
    g = rng.normal(0, np.sqrt(R2), n)
    doente = g + rng.normal(0, np.sqrt(1 - R2), n) > norm.isf(K)
    topo = g >= np.quantile(g, 0.99)
    rr = doente[topo].mean() / doente.mean()
    assert M.risco_estrato(R2, 0.01, K) / K == pytest.approx(rr, rel=0.12)
    a = rng.choice(g[doente], 400_000)
    b = rng.choice(g[~doente], 400_000)
    assert M.auc_limiar(R2, K) == pytest.approx((a > b).mean(), abs=0.01)


@pytest.mark.parametrize("R2", [0.0173, 0.05])
def test_aproximacao_fechada_de_cauda(R2):
    """Quarta rota (EMENDAS 2), válida só com risco minúsculo: sem integração numérica."""
    c = norm.isf(K) / (1 - R2)
    ap = norm.sf(norm.isf(0.01) - c * np.sqrt(R2)) / 0.01
    assert M.risco_estrato(R2, 0.01, K) / K == pytest.approx(ap, rel=0.05)


@pytest.mark.parametrize("R2,L", [(0.02, 3), (0.05, 50), (0.20, 50), (0.50, 50)])
def test_conversao_rr_para_responsabilidade_ida_e_volta(R2, L):
    v = M._ida_e_volta(R2, L, K)
    assert v["R2_recuperada"] == pytest.approx(R2, rel=0.02)


def test_bordas():
    assert M.risco_estrato(0.0, 0.01, K) == K
    assert M.auc_limiar(0.0, K) == pytest.approx(0.5)
    assert M.risco_estrato(0.30, 1.0, K) / K == pytest.approx(1.0, abs=1e-4)
    # com R2 = 1 e K << q, todos os casos caem no estrato de 1%
    assert CURVA[(1.0, 0.01)]["fracao_casos"] == pytest.approx(1.0, abs=1e-6)


def test_escore_discreto_converge_para_o_continuo():
    """A curva é um TETO: muitos loci de mesma R2 convergem para ela (EMENDAS 1)."""
    for R2 in (0.0173, 0.30):
        alvo = M.risco_estrato(R2, 0.01, K) / K
        seq = [M.escore_discreto(R2, L, 0.01, K) for L in (3, 30, 300, 1000)]
        assert abs(seq[-1] - alvo) < abs(seq[0] - alvo)          # converge
        assert seq[-1] == pytest.approx(alvo, rel=0.05)


def test_r2_dos_loci_conhecidos_recalculado():
    """Reconstrói os 27 genótipos do teto_prevencao e reconverte: tem de dar o mesmo R2."""
    pub = json.load(open(R / "research/teto_prevencao/resultados/teto.json", encoding="utf-8"))
    f, rr = M.reconstroi_genotipos(pub)
    assert len(f) == 27 and f.sum() == pytest.approx(1.0) and (f * rr).sum() == pytest.approx(1.0)
    e2 = J["E2_r2_dos_loci_conhecidos"]
    assert M.r2_de_modelo_rr(f, rr, K) == pytest.approx(e2["rota_a_conversao_liability"])
    # o modelo publicado não pode passar do seu próprio RR máximo
    assert e2["rr_1pct_publicado"] < e2["rr_max_modelo_publicado"] < e2["rr_1pct_reproduzido_pela_rota_a"]
    # o códon 129 responde por quase toda a variância
    assert e2["fracao_da_variancia_que_vem_do_129"] == pytest.approx(
        e2["so_codon129_rota_a"] / e2["rota_a_conversao_liability"])
    assert e2["fracao_da_variancia_que_vem_do_129"] > 0.9
    # critério E3 do plano: a AUC tem de bater dentro de 0,01
    assert abs(e2["auc_reproduzida_pela_rota_a"] - e2["auc_publicada"]) <= 0.01


def test_inversao_e_monotonia():
    inv = J["E1_inversao"]
    for q in (0.001, 0.01):
        r2 = inv[f"q={q}"]["R2_viavel_100k"]
        assert M.ensaio(M.risco_estrato(r2, q, K) / K)["n_participantes"] == pytest.approx(
            J["entradas"]["limiar_viabilidade"], rel=1e-3)
    assert inv["q=0.001"]["R2_viavel_100k"] < inv["q=0.01"]["R2_viavel_100k"]
    for q in (0.05, 0.1, 0.25):                 # nem com R2 = 1 cabem em 100 mil
        assert inv[f"q={q}"]["R2_viavel_100k"] is None
        assert inv[f"q={q}"]["n_em_R2_1.0"] > J["entradas"]["limiar_viabilidade"]
    rr = [CURVA[(r2, 0.01)]["rr_medio"] for r2 in J["entradas"]["grade_R2"]]
    assert rr == sorted(rr)                     # RR cresce com R2
    n = [CURVA[(r2, 0.01)]["n_participantes"] for r2 in J["entradas"]["grade_R2"]]
    assert n == sorted(n, reverse=True)         # e o ensaio encolhe


def test_preditor_imperfeito_e_so_reescala_de_R2():
    """Refutação 4: escore que capta rho2 da responsabilidade genética h2 = escore
    perfeito com R2 = rho2*h2. Se isso falhar, o eixo do relatório está errado."""
    p = J["sensibilidades"]["preditor_imperfeito"]
    assert p["h2=0.3,rho2=0.5"]["R2"] == pytest.approx(0.15)
    assert p["h2=0.3,rho2=0.5"]["rr_medio"] == pytest.approx(
        M.risco_estrato(0.15, 0.01, K) / K)
    assert p["h2=1.0,rho2=0.25"]["rr_medio"] == pytest.approx(
        M.risco_estrato(0.25, 0.01, K) / K)


def test_compatibilidade_com_a_descoberta():
    """Resultado 4 (exploratório): recalcula o poder de descoberta por rota própria —
    frequências alélicas em casos e controles a partir das penetrâncias — e confere a
    varredura de poligenia mínima."""
    c = J["validacoes"]["compatibilidade_com_a_descoberta"]
    d = c["R2=0.3,causais=1000,maf=0.3"]
    assert d["loci_esperados"] == pytest.approx(M.poder_descoberta(0.30, 1000, K, p=0.3)["loci_esperados"])
    # efeito por variante cai com a poligenia, e com ele o OR
    ors = [c[f"R2=0.3,causais={mc},maf=0.3"]["or_por_alelo"] for mc in (100, 1000, 10000)]
    assert ors == sorted(ors, reverse=True) and ors[0] > 1.5 > ors[-1] > 1.0
    # 100 variantes causais com R2 = 0,30 teriam sido todas achadas; o GWAS achou 3
    assert c["R2=0.3,causais=100,maf=0.3"]["loci_esperados"] > 90
    assert c["R2=0.3,causais=10000,maf=0.3"]["loci_esperados"] < 3
    mins = J["validacoes"]["causais_minimos_compativeis_com_3_loci"]
    anteriores = 0
    for r2 in ("0.05", "0.1", "0.2", "0.3", "0.5", "0.7"):
        v = mins[r2]["maf=0.3"]
        assert v["minimo"] > anteriores                      # mais R2 exige mais poligenia
        assert v["loci_esperados_no_minimo"] <= 3
        assert not v["nao_monotono"]
        assert M.poder_descoberta(r2 and float(r2), v["minimo"], K, p=0.3)["loci_esperados"] <= 3
        anteriores = v["minimo"]
    assert mins["0.9"]["maf=0.3"]["minimo"] is None          # R2 ~ 0,9 fica excluído
    assert round(mins["0.3"]["maf=0.3"]["minimo"]) == 6248 and "6.248" in REL
    assert round(mins["0.7"]["maf=0.3"]["minimo"]) == 217232 and "217.232" in REL
    assert "exploratório" in REL.lower() and "efeitos iguais" in REL.lower()


def test_poder_descoberta_recusa_r2_sem_residuo():
    with pytest.raises(ValueError):
        M.poder_descoberta(1.0, 1000, K)


# ------------------------------------------------------- 3. o relatório cita o JSON
def _num(s):
    return float(s.replace(".", "").replace(",", ".")) if re.fullmatch(r"[\d.,]+", s) else None


def test_relatorio_tabela_do_teto_bate_com_o_json():
    linhas = [[c.strip() for c in l.strip("|\n").split("|")]
              for l in REL.splitlines() if l.startswith(("| 0,", "| 1,"))]
    linhas = [l for l in linhas if len(l) == 7]          # só a tabela do teto
    assert len(linhas) >= 8
    vistos = 0
    for lin in linhas:
        r2 = _num(lin[0].split()[0])
        d = (J["E1_hoje_r2_dos_loci_conhecidos"]["0.01"] if r2 == 0.0173
             else CURVA.get((r2, 0.01)))
        if d is None:
            continue
        auc = (J["E1_hoje_r2_dos_loci_conhecidos"]["auc"] if r2 == 0.0173
               else J["E3_auc_teto"][str(r2)])
        assert _num(lin[1]) == pytest.approx(auc, abs=0.0005), lin
        assert _num(lin[2]) == pytest.approx(d["rr_medio"], abs=0.05), lin
        assert _num(lin[3].split("em")[1].strip()) == pytest.approx(d["um_em"], abs=0.5), lin
        assert _num(lin[4].rstrip("%")) == pytest.approx(100 * d["fracao_casos"], abs=0.06), lin
        vistos += 1
    assert vistos >= 8


def test_relatorio_resultado_1_bate_com_o_json():
    e2 = J["E2_r2_dos_loci_conhecidos"]
    for alvo, texto in ((e2["rota_a_conversao_liability"], "0,0173"),
                        (e2["so_codon129_rota_a"], "0,0159"),
                        (e2["rr_1pct_publicado"], "2,07"),
                        (e2["rr_max_modelo_publicado"], "2,34"),
                        (e2["rr_1pct_reproduzido_pela_rota_a"], "3,35"),
                        (e2["rr_max_so_codon129"], "1,58"),
                        (e2["rr_1pct_de_escore_normal_com_a_R2_do_129"], "3,20"),
                        (e2["auc_publicada"], "0,632"),
                        (e2["auc_reproduzida_pela_rota_a"], "0,641")):
        assert texto in REL, texto
        assert round(alvo, len(texto.split(",")[1])) == pytest.approx(_num(texto)), (texto, alvo)
    assert "91,5%" in REL
    assert round(100 * e2["fracao_da_variancia_que_vem_do_129"], 1) == 91.5


def test_relatorio_regra_de_decisao_e_o_numero_que_a_dispara():
    n = CURVA[(0.30, 0.01)]["n_participantes"]
    assert n <= J["entradas"]["limiar_viabilidade"]
    assert f"{n:,.0f}".replace(",", ".") in REL          # 86.067
    assert "não é estrutural" in REL
    assert round(J["E1_inversao"]["q=0.01"]["R2_viavel_100k"], 3) == 0.263
    assert round(J["E1_inversao"]["q=0.001"]["R2_viavel_100k"], 3) == 0.129
    assert "0,263" in REL and "0,129" in REL
    # a ressalva do rastreio tem de vir junto, com o número certo
    g = J["E1_hoje_r2_dos_loci_conhecidos"]
    assert round(CURVA[(0.30, 0.01)]["n_participantes"] / 0.01 / 1e6, 1) == 8.6
    assert "8,6" in REL and "genotipar" in REL
    assert round(g["0.01"]["n_genotipados"] / 1e6) == 104 and "104 milhões" in REL


def test_relatorio_sensibilidades_batem():
    s = J["sensibilidades"]
    for chave, texto in ((s["K"][str(J["entradas"]["K_faixa"][0])]["R2_viavel_100k_q0.01"], "0,276"),
                         (s["K"][str(J["entradas"]["K_faixa"][1])]["R2_viavel_100k_q0.01"], "0,251"),
                         (s["ensaio"]["anos=10,hr=0.5"]["R2_viavel_100k_q0.01"], "0,141"),
                         (s["ensaio"]["anos=10,hr=0.7"]["R2_viavel_100k_q0.01"], "0,411")):
        assert round(chave, 3) == pytest.approx(_num(texto)), texto
        assert texto in REL, texto
    assert s["ensaio"]["anos=5,hr=0.7"]["R2_viavel_100k_q0.01"] is None
    for v, t in ((s["preditor_imperfeito"]["h2=0.3,rho2=0.5"]["n_participantes"], "186.738"),
                 (s["preditor_imperfeito"]["h2=0.3,rho2=0.25"]["n_participantes"], "367.525")):
        assert f"{v:,.0f}".replace(",", ".") == t and t in REL


def test_figura_sai_do_json_e_e_citada(tmp_path):
    """A figura não recalcula nada: lê o mesmo JSON. Se o script quebrar, o teste cai."""
    import subprocess
    alvo = tmp_path / "f.png"
    subprocess.run([__import__("sys").executable, "-I",
                    str(D / "scripts/figura_teto.py"), str(alvo)], check=True)
    assert alvo.stat().st_size > 10_000
    assert (D / "resultados/figura_teto.png").exists()
    assert "resultados/figura_teto.png" in REL and "Figura 1" in REL


def test_relatorio_nao_promete_clinica_nem_causalidade():
    baixo = REL.lower()
    assert "não é indicação clínica" in baixo and "recomenda rastreio" in baixo
    assert "declarado no plano" in REL          # R2 = 0,30 não é estimativa
    assert "desconhecido" in baixo
    for proibido in ("causa a doença", "deve ser rastreado", "recomendamos"):
        assert proibido not in baixo
