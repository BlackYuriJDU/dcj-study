"""Protege os números da onda 3: research/onda3_stx6_r8/ (issues #75 e #71) e research/onda3_prnp_vizinhos/ (#77).

As tabelas foram geradas por scripts/analise.py. A de STX6 precisa do GWAS completo, que não é versionado; aqui se
confere o que dá sem ele: os caches batem com a proveniência e cobrem a janela inteira, os z saem de novo dos caches,
Holm, vereditos e classes seguem as regras dos planos, e as tabelas e os números do texto são os dos resultados."""
import csv
import gzip
import hashlib
import importlib.util
import math
import re
import sys
from pathlib import Path
from statistics import NormalDist

import numpy as np
import pytest

RAIZ = Path(__file__).resolve().parents[1]
A, B = RAIZ / "research" / "onda3_stx6_r8", RAIZ / "research" / "onda3_prnp_vizinhos"
N = NormalDist()
JANELA = (180_930_000, 181_132_000)


def _modulo(caminho, nome):
    sys.path.insert(0, str(RAIZ / "pipeline" / "lib"))
    spec = importlib.util.spec_from_file_location(nome, caminho)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


AN = _modulo(A / "scripts" / "analise.py", "onda3_analise")
VZ = _modulo(B / "scripts" / "analise.py", "onda3_vizinhos")
TB = _modulo(A / "scripts" / "tabelas.py", "onda3_tabelas")


def _tsv(p):
    with open(p, encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def _res(nome, pasta=A):
    return _tsv(pasta / "resultados" / nome)


# ------------------------------------------------------------------ dados

def test_caches_stx6_batem_com_a_proveniencia_e_cobrem_a_janela():
    """A cobertura pega o defeito da primeira versão do leitor, que truncava a janela de dois conjuntos."""
    prov = _tsv(A / "dados" / "proveniencia.tsv")
    assert len({r["dataset"] for r in prov}) == len(AN_CONJ()) == 50
    for r in prov:
        b = (A / "dados" / r["arquivo"]).read_bytes()
        assert hashlib.sha256(b).hexdigest() == r["sha256"], r["arquivo"]
        pos = sorted({int(l.split("\t")[0]) for l in b.decode().splitlines()})
        assert len(b.decode().splitlines()) == int(r["linhas"]) and len(pos) > 400, r["arquivo"]
        assert pos[0] - JANELA[0] < 1_000 and JANELA[1] - pos[-1] < 1_000, r["arquivo"]
        assert max(y - x for x, y in zip(pos, pos[1:])) < 5_000, r["arquivo"]
        assert "/eQTL/r8/sumstats/" in r["url"]


def AN_CONJ():
    texto = (A / "scripts" / "obter_r8.py").read_text(encoding="utf-8")
    return set(re.findall(r'"(QTD\d{6})"', texto))


def test_caches_prnp_batem_com_a_proveniencia():
    for r in _tsv(B / "dados" / "proveniencia.tsv"):
        txt = gzip.decompress((B / "dados" / r["arquivo"]).read_bytes()).decode()
        assert hashlib.sha256(txt.encode()).hexdigest() == r["sha256_conteudo"], r["arquivo"]
        assert (len(txt.splitlines()) if txt else 0) == int(r["linhas"])


# ------------------------------------------------------------------ STX6: recálculo e regras

def _z(q, pos38, sinal):
    v = [l.split("\t") for l in (A / "dados" / f"r8_{q}_stx6.tsv").read_text().splitlines()]
    v = [f for f in v if f[0] == str(pos38) and f[1:3] == ["G", "A"]]
    return sinal * float(v[0][5]) / float(v[0][6]) if v else None


def test_z_do_painel_saem_dos_caches():
    vistos = 0
    for r in _res("painel.tsv"):
        for col, fonte, pos, s in (("z_risco", "fonte_risco", 180_992_109, -1), ("z_rs2331902_A", "fonte_rs2331902", 181_025_454, 1)):
            if r[fonte] == "direto":
                assert float(r[col]) == pytest.approx(_z(r["dataset"], pos, s), abs=6e-4), (r["dataset"], col)
                vistos += 1
    assert vistos >= 60


def test_confirmatorios_holm_e_vereditos():
    c = {r["teste"]: r for r in _res("confirmatorios.tsv")}
    p = {r["dataset"]: r for r in _res("painel.tsv")}
    assert float(c["T1"]["z"]) == float(p[AN.T1]["z_risco"])
    assert float(c["T3"]["z"]) == float(p[AN.T3]["z_rs2331902_A"])
    n = [int(p[q]["n"]) for q in AN.T2]
    z2 = sum(math.sqrt(m) * float(p[q]["z_risco"]) for m, q in zip(n, AN.T2)) / math.sqrt(sum(n))
    assert float(c["T2"]["z"]) == pytest.approx(z2, abs=2e-3)
    ps = [N.cdf(float(c[t]["z"])) for t in ("T1", "T2", "T3")]
    for t, a, h in zip(("T1", "T2", "T3"), ps, AN.holm(ps)):
        assert float(c[t]["p_unicaudal"]) == pytest.approx(a, rel=0.02, abs=0)
        assert float(c[t]["p_Holm"]) == pytest.approx(h, rel=0.02, abs=0)
    for t in ("T1", "T2"):
        r = c[t]
        pares = [] if r["coloc_susie"] == "NA" else [tuple(x.split(",")) for x in r["coloc_susie"].split(";")]
        cs = {x.split(",")[0]: x.split(",")[2] == "sim" for x in r["CS_eQTL"].split(";") if "," in x}
        co = {"cs": list(cs), "abf_h3": float(r["abf_H3"]), "abf_h4": float(r["abf_H4"]),
              "pares": [(float(a), float(b), h, any(cs.values()) if len(cs) == 1 else cs.get(h, False)) for a, b, h in pares]}
        assert r["veredito"] == AN.veredito(float(r["p_Holm"]), float(r["b_SD"]), float(r["ep_SD"]), AN.METADE_FAIRFAX[t], co)


def test_holm_e_veredito_em_casos_conhecidos():
    assert AN.holm([0.01, 0.04, 0.03]) == pytest.approx([0.03, 0.06, 0.06])
    vazio = {"cs": [], "pares": [], "abf_h3": 0.1, "abf_h4": 0.9}
    assert AN.veredito(0.01, -0.4, 0.1, 0.235, vazio) == "sentido replica, colocalização compatível (só ABF)"
    assert AN.veredito(0.5, 0.0, 0.05, 0.235, vazio) == "não replica"
    assert AN.veredito(0.5, -0.1, 0.1, 0.235, vazio) == "indeterminado"
    um = {"cs": ["x"], "pares": [(0.05, 0.95, 1, True)], "abf_h3": 0.0, "abf_h4": 0.9}
    assert AN.veredito(0.01, -0.4, 0.1, 0.235, um) == "replica"
    assert AN.veredito(0.01, -0.4, 0.1, 0.235, {**um, "pares": [(0.95, 0.05, 1, False)]}) == "sentido replica por outro sinal"


def test_limite_sem_ld_vale_para_qualquer_r():
    """z² condicional = (z_a − r·z_c)²/(1 − r²) ≥ z_a² − z_c², com igualdade em r = z_c/z_a."""
    for za, zc in ((7.15, 3.8), (-5.6, 4.0), (3.0, -2.9)):
        minimo = min((za - r / 1000 * zc) ** 2 / (1 - (r / 1000) ** 2) for r in range(-999, 1000))
        assert minimo == pytest.approx(za ** 2 - zc ** 2, rel=2e-3)
    for r in _res("limite_sem_ld.tsv"):
        d = float(r["z_alvo"]) ** 2 - float(r["z_pior"]) ** 2
        assert float(r["z_condicional_minimo"]) == pytest.approx(math.sqrt(max(d, 0)), abs=5e-3)
        assert r["passa_4"] == ("sim" if d >= 16 else "não")


def test_s7_microglia_segue_a_regra_do_adendo():
    for r in _res("microglia_ipsc.tsv"):
        p = 2 * N.cdf(-abs(float(r["z_risco"])))
        assert float(r["p_bicaudal"]) == pytest.approx(p, rel=0.02, abs=0)
        if r["dataset"] in AN.MICROGLIA3:
            assert r["passa_Bonferroni3"] == ("sim" if p < 0.05 / 3 else "não")


# ------------------------------------------------------------------ vizinhos de PRNP

def test_vizinhos_de_prnp_recalculados_dos_caches():
    dados = VZ.ler()
    tab = {(r["tecido"], r["gene_id"]): r for r in _res("genes.tsv", B)}
    r0, tr = dados["QTD000166"]
    for (_, g), var in tr.items():
        ef = VZ.efeito(var, int(r0["n_metadata"]))
        r = tab[("cerebelo", g)]
        if ef:
            assert float(r["z_T"]) == pytest.approx(ef[0], abs=6e-4)
            assert float(r["p"]) == pytest.approx(ef[3], rel=0.01, abs=0)
    for (tec, _), r in tab.items():
        if r["gene"] in VZ.VIZINHOS and r["z_T"] != "NA":
            assert r["classe"] == VZ.classe_vizinho(float(r["p"]), float(r["b_SD"]), float(r["ep_SD"]),
                                                    float(r["H3_com_PRNP"]), float(r["H4_com_PRNP"]))


# ------------------------------------------------------------------ caches antigos × release 8

def test_caches_antigos_diferem_do_r8_em_12_de_13_conjuntos():
    """CORRECOES.md, 23/12/2026: o que o projeto chamava de r8 é o release anterior; só o CommonMind é igual."""
    def ler(p):
        return {tuple(f[:3]): float(f[5]) for f in (l.split("\t") for l in p.read_text(encoding="utf-8").splitlines())}
    iguais, n = [], 0
    for pasta in ("pipeline/data", "research/onda2_stx6/dados", "research/onda2_stx6/dados_estimulados"):
        for p in sorted((RAIZ / pasta).glob("eqtl_QTD*_stx6.tsv")):
            novo = A / "dados" / f"r8_{p.name.split('_')[1]}_stx6.tsv"
            if novo.exists():
                x, y = ler(p), ler(novo)
                comuns = set(x) & set(y)
                assert len(comuns) > 400, p.name
                n += 1
                if all(abs(x[k] - y[k]) <= 1e-4 for k in comuns):
                    iguais.append(p.name.split("_")[1])
    assert (n, iguais) == (13, ["QTD000075"])
    assert "Dos 13 conjuntos de STX6 comparados, 12 têm valores diferentes" in (RAIZ / "CORRECOES.md").read_text(encoding="utf-8")


# ------------------------------------------------------------------ relatórios

@pytest.mark.parametrize("pasta", [A, B])
def test_tabelas_dos_relatorios_sao_as_geradas(pasta):
    texto = (pasta / "RELATORIO.md").read_text(encoding="utf-8")
    assert TB.injetar(texto, pasta) == texto


def _n(x, casas=2):
    return f"{float(x):.{casas}f}".replace("-", "−")


def test_numeros_citados_nos_textos():
    """Cada número do texto corrido sai da tabela de resultados (o que está em tabela é coberto pelo teste acima)."""
    c = {r["teste"]: r for r in _res("confirmatorios.tsv")}
    p = {r["dataset"]: r for r in _res("painel.tsv")}
    rel = (A / "RELATORIO.md").read_text(encoding="utf-8")
    fin = (RAIZ / "FINDINGS.md").read_text(encoding="utf-8")
    t1 = c["T1"]
    assert f"z {_n(t1['z'])}, {_n(t1['b_SD'])} SD per risk allele (95% CI {_n(t1['IC95_inf'])} to {_n(t1['IC95_sup'])})" in fin
    assert f"ABF PP.H4 {_n(t1['abf_H4'])}" in fin and _n(t1["abf_H4"]).replace(".", ",") in rel
    assert float(t1["p_Holm"]) == pytest.approx(1.8e-4, rel=0.02) and "1.8×10⁻⁴" in fin and "1,8×10⁻⁴" in rel
    novos = [r for r in p.values() if r["q_BH_risco"] != "NA"]
    passam = [r for r in novos if float(r["q_BH_risco"]) < 0.05]
    assert (len(novos), len(passam)) == (27, 13) and all(float(r["z_risco"]) < 0 for r in passam) and "13 das 27" in rel
    compl = [r["dataset"] for r in novos if r["coloc_susie(H3,H4,hit_eQTL)"] != "NA" and r["CS_eQTL(topo,tam,contem_lider)"].endswith("sim")]
    assert compl == ["QTD001085"] and "PP.H4 0,93" in rel
    lim = {(r["release"], r["comparacao"][:7]): r["z_condicional_minimo"] for r in _res("limite_sem_ld.tsv")}
    assert f"z ≥ {_n(lim[('r8', 'repouso')])}" in fin and _n(lim[("r8", "repouso")]).replace(".", ",") in rel
    rna = next(r for r in _res("plataforma_rs2331902.tsv") if r["grupo"] == "RNA-seq")
    assert f"{_n(rna['b_SD'])} SD ({_n(rna['IC95_inf'])} to {_n(rna['IC95_sup'])})" in fin
    pos = {(r["conjunto"], r["condicionado_em"]): r["z_risco"] for r in _res("pos_plano_condicional.tsv")}
    for k in ("MacroMap LPS 6 h (T1)", "IFNγ 24 h, meta de T2", "Fairfax LPS 2 h (r8)"):
        assert _n(pos[(k, "rs2331902 + 181.002.479")]).replace(".", ",") in rel, k
    it = next(r for r in _res("pos_plano_interacao.tsv") if r["contraste"].startswith("LPS 6 h"))
    assert f"z {_n(it['z_rho0'])} to {_n(it['z_rho0.6'])}" in fin
    g = {(r["tecido"], r["gene"]): r for r in _res("genes.tsv", B) if r["gene"]}
    for tec, gene in (("cerebelo", "PRNP"), ("cerebelo", "SLC23A2"), ("hemisfério cerebelar", "RASSF2"), ("hemisfério cerebelar", "PRND")):
        z = _n(g[(tec, gene)]["z_T"])
        assert z in fin and z.replace(".", ",") in (B / "RELATORIO.md").read_text(encoding="utf-8"), (tec, gene, z)


def test_sensibilidade_ao_sdy():
    """PP.H4 com sdY = 1 e com o estimado: T1 recalculado sem o GWAS completo, e os valores citados nos textos."""
    s = {r["dataset"]: r for r in _res("pos_plano_sdy.tsv")}
    painel = {r["dataset"]: r for r in _res("painel.tsv")}
    assert set(painel) == set(s) - {"QTD000389"}
    assert all(float(s[q]["H4_sdY1"]) == pytest.approx(float(r["abf_H4"]), abs=2e-3) for q, r in painel.items())
    gwas = {(int(r["pos_b37"]), r["ref"], r["alt"]): (float(r["beta_gwas"]), float(r["se_gwas"]))
            for r in _tsv(RAIZ / "pipeline/data/stx6_crosscheck_input.tsv")}
    var = AN.variantes("QTD001193")
    comuns = [(gwas[k], (v["beta"], v["se"])) for (p, a, b), v in var.items() if (k := (p + AN.OFFSET_B38_B37, a, b)) in gwas]
    assert len(comuns) >= 0.95 * int(painel["QTD001193"]["n_var"])
    sd = AN.sdy(var, 188)
    for x, col in ((1.0, "H4_sdY1"), (sd, "H4_sdY_estimado")):
        h4 = AN.C.coloc([c[0] for c in comuns], [c[1] for c in comuns], "cc", "quant", sdY2=x, priors=AN.PRIORS)["pp"][4]
        assert h4 == pytest.approx(float(s["QTD001193"][col]), abs=0.02)
    cruzam = {q for q, r in s.items() if (float(r["H4_sdY1"]) >= 0.8) != (float(r["H4_sdY_estimado"]) >= 0.8)}
    assert cruzam == {"QTD000082", "QTD001151", "QTD000389"}
    rel = (A / "RELATORIO.md").read_text(encoding="utf-8")
    for q in ("QTD001193", "QTD001085", "QTD000082", "QTD001151"):
        assert f"de {_n(s[q]['H4_sdY1'])} a".replace(".", ",") in rel and _n(s[q]["H4_sdY_estimado"]).replace(".", ",") in rel, q
    n = s["QTD000389"]
    o2 = (RAIZ / "research/onda2_stx6/RELATORIO.md").read_text(encoding="utf-8")
    assert f"({_n(n['sdY'])}), o Nedelec Salmonella passa de {_n(n['H4_sdY1'])} a {_n(n['H4_sdY_estimado'])}".replace(".", ",") in o2


def test_eqtl_do_repouso_com_efeitos_aleatorios():
    """O texto diz a média sem supor efeito único, recalculada aqui a partir do painel."""
    rel, fin = (A / "RELATORIO.md").read_text(encoding="utf-8"), (RAIZ / "FINDINGS.md").read_text(encoding="utf-8")
    ea = {r["linha"]: r for r in _res("pos_plano_efeitos_aleatorios.tsv")}
    a, hk = ea["efeitos aleatórios"], ea["efeitos aleatórios, Hartung-Knapp"]
    assert f"{_n(a['b_SD'])} ({_n(a['IC95_inf'])} to {_n(a['IC95_sup'])}) with random effects" in fin and "I² 77%" in fin and "I² 77%" in rel
    assert f"Hartung-Knapp {_n(hk['IC95_inf'])} to +{_n(hk['IC95_sup'])}" in fin and float(hk["IC95_sup"]) > 0 > float(a["IC95_sup"])
    assert "eQTL do repouso é real" not in rel
    pa = {r["dataset"]: r for r in _res("painel.tsv")}
    y, e = (np.array([float(pa[q][c]) for q in AN.RNASEQ]) for c in ("b_rs2331902_SD", "ep_rs2331902_SD"))
    w = 1 / e ** 2
    q = float((w * (y - (w * y).sum() / w.sum()) ** 2).sum())
    v = 1 / (e ** 2 + (q - 5) / (w.sum() - (w ** 2).sum() / w.sum()))
    assert float(a["b_SD"]) == pytest.approx((v * y).sum() / v.sum(), abs=2e-3) and float(a["ep_SD"]) == pytest.approx(v.sum() ** -0.5, abs=2e-3)
