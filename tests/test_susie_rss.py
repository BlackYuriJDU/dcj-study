# -*- coding: utf-8 -*-
"""test_susie_rss.py — SuSiE-RSS e coloc.susie do projeto (issue #10).

Três níveis:
1. peças numéricas contra numpy/scipy (Brent, autodecomposição, correlação);
2. comportamento em dados sintéticos com resposta conhecida (dois sinais
   independentes → dois conjuntos credíveis, cada um com sua causal);
3. a região real de STX6 e KIAA1614 contra a saída versionada do susieR
   0.14.2 + coloc 5.2.3 (pipeline/data/*_coloc_susie_R_output.tsv), e o
   relatório versionado contra o que o script gera.
"""
import csv
import gzip
import math
import random
import re
import sys
from pathlib import Path

import numpy as np
import pytest
from scipy import optimize

BASE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(BASE / "pipeline" / "lib"))
sys.path.insert(0, str(BASE / "pipeline" / "scripts"))
import coloc_abf as C  # noqa: E402
import susie_rss as S  # noqa: E402


# ------------------------------------------------------------ peças numéricas
@pytest.mark.parametrize("f,a,b", [
    (lambda x: (x - 1.3) ** 2, -30.0, 15.0),
    (lambda x: math.cosh(x - 2.0) + 0.1 * x, -5.0, 5.0),
    (lambda x: -math.log(x) + x / 3.0, 1e-6, 10.0),
])
def test_brent_igual_ao_scipy(f, a, b):
    x = S.fmin_brent(f, a, b)
    ref = optimize.minimize_scalar(f, bounds=(a, b), method="bounded",
                                   options={"xatol": 1e-10}).x
    assert abs(x - ref) < 1e-6


def test_autodecomposicao_igual_ao_numpy():
    rng = np.random.default_rng(7)
    X = rng.normal(size=(40, 25))
    A = np.corrcoef(X, rowvar=False)
    vals, vecs = S.autodecomposicao(A.tolist())
    ref = np.linalg.eigvalsh(A)
    assert np.allclose(vals, ref, atol=1e-11)
    V = np.array(vecs)
    assert np.allclose(V @ np.diag(vals) @ V.T, A, atol=1e-11)
    assert np.allclose(V.T @ V, np.eye(25), atol=1e-11)


def test_ld_igual_ao_corrcoef():
    rng = np.random.default_rng(3)
    G = rng.integers(0, 3, size=(12, 80))
    R = S.ld_de_dosagens(G.tolist())
    assert np.allclose(R, np.corrcoef(G), atol=1e-13)


def test_ld_recusa_monomorfica():
    with pytest.raises(ValueError, match="monomórfica"):
        S.ld_de_dosagens([[0, 1, 2, 1], [1, 1, 1, 1]])


# ------------------------------------------------------- sintéticos (resposta)
def _bloco(p, rho):
    return [[1.0 if i == j else rho for j in range(p)] for i in range(p)]


def _dois_blocos(p=10, rho=0.9):
    R = [[0.0] * (2 * p) for _ in range(2 * p)]
    for off in (0, p):
        for i in range(p):
            for j in range(p):
                R[off + i][off + j] = 1.0 if i == j else rho
    return R


def test_dois_sinais_independentes_viram_dois_conjuntos():
    """z esperado (sem ruído) de duas causais em blocos sem LD entre si: o
    SuSiE tem de achar dois conjuntos, cada um com a sua causal."""
    R = _dois_blocos()
    b = [0.0] * 20
    b[3], b[14] = 8.0, -6.0
    z = [sum(R[i][j] * b[j] for j in range(20)) for i in range(20)]
    f = S.run_susie(z, R, 5000)
    assert len(f["sets"]["cs"]) == 2
    cs = [set(c) for c in f["sets"]["cs"]]
    assert any(3 in c for c in cs) and any(14 in c for c in cs)
    assert all(c <= set(range(10)) or c <= set(range(10, 20)) for c in cs)


def test_sem_sinal_nao_ha_conjunto():
    R = _bloco(15, 0.3)
    z = [0.1 * ((-1) ** i) for i in range(15)]
    f = S.run_susie(z, R, 5000)
    assert f["sets"]["cs"] == []
    assert S.coloc_susie(f, f) == []


def test_coloc_susie_usa_combinar_do_coloc_abf():
    """Com um sinal por traço, o par do coloc.susie é exatamente o coloc.abf
    (combine.abf) aplicado aos lbf do efeito — nenhuma fórmula nova."""
    R = _bloco(12, 0.5)
    b = [0.0] * 12
    b[5] = 7.0
    z = [sum(R[i][j] * b[j] for j in range(12)) for i in range(12)]
    f1 = S.run_susie(z, R, 10000)
    f2 = S.run_susie([0.8 * x for x in z], R, 2000)
    (par,) = S.coloc_susie(f1, f2)
    l1 = f1["lbf_variable"][par["idx1"]]
    l2 = f2["lbf_variable"][par["idx2"]]
    assert par["pp"] == C.combinar(l1, l2, 1e-4, 1e-4, 5e-6)
    assert par["pp"][4] > 0.9 and par["hit1"] == par["hit2"] == 5


def test_elbo_nao_diminui():
    R = _dois_blocos(8, 0.7)
    rnd = random.Random(11)
    b = [0.0] * 16
    b[2], b[12] = 5.0, 4.0
    z = [sum(R[i][j] * b[j] for j in range(16)) + rnd.gauss(0, 1) for i in range(16)]
    f = S.run_susie(z, R, 3000)
    assert all(b2 >= b1 - 1e-8 for b1, b2 in zip(f["elbo"], f["elbo"][1:]))


# --------------------------------------------- região real × saída do R real
@pytest.mark.parametrize("gene", ["stx6", "kiaa1614"])
def test_susie_e_coloc_susie_iguais_ao_R(gene):
    """Sinais, conjuntos, PIP, lbf, V, ELBO e PP.H0–H4 de cada par conferidos
    contra susieR 0.14.2 + coloc 5.2.3 (|Δ| ≤ 1e-6). O diagnóstico de LD é
    conferido no workflow do oráculo R (mais lento)."""
    import confere_coloc_susie_R as X
    d = X.conferir(gene, kriging=False)
    assert max(d.values()) < 1e-6


def test_arquivo_de_ld_tem_proveniencia():
    with gzip.open(BASE / "pipeline/data/ld_1000g_eur_stx6.tsv.gz", "rt") as fh:
        cab = [next(fh) for _ in range(4)]
        corpo = fh.read().splitlines()
    assert "ALL.chr1.phase3_shapeit2_mvncall_integrated_v5b" in cab[0]
    assert "superpop=EUR n=503" in cab[1]
    assert len(cab[2].split("=", 1)[1].strip().split(",")) == 503
    assert len(corpo) == 388
    assert all(len(l.split("\t")[5]) == 503 for l in corpo)


def test_readme_de_dados_tem_o_sha256_dos_arquivos_novos():
    import hashlib
    readme = (BASE / "pipeline/data/README.md").read_text(encoding="utf-8")
    linhas = readme.splitlines()
    for nome in ("ld_1000g_eur_stx6.tsv.gz", "stx6_coloc_susie_R_output.tsv",
                 "kiaa1614_coloc_susie_R_output.tsv"):
        sha = hashlib.sha256((BASE / "pipeline/data" / nome).read_bytes()).hexdigest()
        # a linha da tabela que nomeia o arquivo é a que traz o SEU SHA-256
        linha = [l for l in linhas if l.startswith(f"| `{nome}` |")]
        assert len(linha) == 1, f"{nome}: esperada uma linha própria no README"
        assert sha in linha[0], f"SHA-256 de {nome} ausente ou trocado no README"


def test_ld_recusa_linhas_de_tamanhos_diferentes():
    with pytest.raises(ValueError, match="mesmos indivíduos"):
        S.ld_de_dosagens([[0, 1], [0, 1, 2]])


def test_run_susie_recusa_maxit_nao_positivo():
    with pytest.raises(ValueError, match="maxit"):
        S.run_susie([1.0, 2.0], [[1.0, 0.0], [0.0, 1.0]], 100, maxit=0)


def test_conferidor_recusa_nan_e_indices_fora_de_sequencia():
    import confere_coloc_susie_R as X
    with pytest.raises(SystemExit):
        X._perto([0.0, float("nan")], [0.0, 0.0], 1e-6, "teste")
    with pytest.raises(SystemExit):
        X._vet({("gwas", "pip"): {0: 0.1, 2: 0.2}}, "gwas", "pip")


def test_conferidor_recusa_indice_de_par_a_mais(tmp_path, monkeypatch):
    """Uma linha extra (e em sequência) só em idx1 não pode sumir no zip."""
    import confere_coloc_susie_R as X
    orig = X.saida_r("stx6").read_text(encoding="utf-8")
    n_idx1 = sum(1 for l in orig.splitlines() if l.startswith("coloc\tidx1\t"))
    extra = tmp_path / "stx6_extra.tsv"
    extra.write_text(orig.rstrip("\n") + f"\ncoloc\tidx1\t{n_idx1}\t1\n",
                     encoding="utf-8")
    monkeypatch.setattr(X, "saida_r", lambda gene: extra)
    with pytest.raises(SystemExit, match="índices"):
        X.conferir("stx6", kriging=False)


def _diag_do_R(gene):
    """Diagnóstico z × LD lido da saída do R (a conferência estrita
    Python × R está em confere_coloc_susie_R.py; aqui economiza minutos)."""
    import confere_coloc_susie_R as X
    _, tab = X.ler_saida_r(X.saida_r(gene))

    def diag(nome):
        z = X._vet(tab, nome, "z_std_diff")
        lr = X._vet(tab, nome, "logLR")
        return z, lr, X._vet(tab, nome, "lambda_s")[0]
    return {"gwas": diag("gwas"), "eqtl": diag("eqtl")}


def test_relatorio_versionado_e_o_que_o_script_gera(tmp_path, monkeypatch, capsys):
    import coloc_susie_stx6 as M
    fontes = {"STX6": _diag_do_R("stx6"), "KIAA1614": _diag_do_R("kiaa1614")}
    chamadas = []

    def falso(z, autos, n):
        gene = "STX6" if len(chamadas) < 2 else "KIAA1614"
        traco = "gwas" if n == M.N_GWAS else "eqtl"
        chamadas.append(traco)
        zd, lr, lam = fontes[gene][traco]
        zz = S._ajustar_z(z, n)
        sus = [i for i, (a, b) in enumerate(zip(lr, zz)) if a > 2 and abs(b) > 2]
        return {"s": lam, "k": {"z_std_diff": zd, "logLR": lr, "z": zz},
                "suspeitas": sus, "max_abs_zdiff": max(abs(x) for x in zd)}
    monkeypatch.setattr(M, "diagnostico", falso)
    monkeypatch.setattr(M.S, "autodecomposicao", lambda R: None)
    monkeypatch.setattr(M, "REPORTS", tmp_path)
    M.main()
    capsys.readouterr()
    nome = "relatorio_coloc_susie_stx6.md"

    def sem_data(t):
        return re.sub(r"\b20\d\d-\d\d-\d\d\b", "<data>", t)
    gerado = sem_data((tmp_path / nome).read_text(encoding="utf-8"))
    versionado = sem_data((BASE / "pipeline/reports" / nome).read_text(encoding="utf-8"))
    assert gerado == versionado, "relatório defasado: rode coloc_susie_stx6.py"


def test_relatorio_cumpre_o_aceite_da_issue_10():
    txt = (BASE / "pipeline/reports/relatorio_coloc_susie_stx6.md").read_text(
        encoding="utf-8")
    assert "O LD é de painel de referência" in txt
    assert "pode criar sinais que não existem ou esconder sinais" in txt
    assert "### Sinais encontrados pelo SuSiE-RSS" in txt
    assert "### coloc.susie: cada par de sinais" in txt
    assert "### Discordância entre z e LD de referência" in txt
    assert "Colocalização não é mediação" in txt


# ------------------------------- poder para um 2º sinal (prompt 3, pacote 03)
def test_poder_segundo_sinal_relatorio_e_o_que_o_tsv_gera(tmp_path, monkeypatch):
    """O relatório de poder é função do TSV versionado de 2.000 simulações."""
    import poder_segundo_sinal_stx6 as P
    linhas = P.ler_tsv()
    assert len(linhas) == 2 * 5 * 200
    for c in P.CONDICOES:
        for t in P.TS:
            assert sum(r["condicao"] == c and int(r["t"]) == t for r in linhas) == 200
    monkeypatch.setattr(P, "SAIDA_MD", tmp_path / "poder.md")
    P._init()
    P.escrever_md(linhas, 200)
    assert (tmp_path / "poder.md").read_text(encoding="utf-8") == \
        (BASE / "pipeline/reports/relatorio_poder_segundo_sinal_stx6.md").read_text(
            encoding="utf-8")


@pytest.mark.parametrize("cond,t,rep", [("painel", 5, 7), ("bootstrap", 0, 3),
                                        ("bootstrap", 4, 11)])
def test_poder_segundo_sinal_simulacao_e_reprodutivel(cond, t, rep):
    """Semente por (condição, t, repetição): refazer uma simulação dá a mesma
    linha do TSV, em qualquer ordem e número de processos."""
    import poder_segundo_sinal_stx6 as P
    P._init()
    nova = {k: str(v) for k, v in P.simular((cond, t, rep)).items()}
    velha = next(r for r in P.ler_tsv() if r["condicao"] == cond
                 and int(r["t"]) == t and int(r["rep"]) == rep)
    assert nova == velha


def test_poder_ic_exato_confere_com_scipy():
    import poder_segundo_sinal_stx6 as P
    from scipy.stats import binomtest
    for x, n in ((0, 200), (1, 200), (76, 200), (200, 200)):
        ci = binomtest(x, n).proportion_ci(method="exact")
        assert P.ic_exato(x, n) == pytest.approx((ci.low, ci.high), abs=1e-12)


def test_poder_numeros_do_manuscrito_e_guias_saem_do_tsv():
    """Regra de números em prosa: as contagens citadas no manuscrito e nos
    guias são as do TSV (desfecho principal) e as do Claude Science."""
    import poder_segundo_sinal_stx6 as P
    res = {(c, t): x for c, t, n, x, *_ in P.resumir(P.ler_tsv())}
    nosso = ", ".join(str(res[("painel", t)]) for t in P.TS[1:-1]) + \
        f" and {res[('painel', 6)]}"
    cs = ", ".join(str(P.CLAUDE_SCIENCE[("painel", t)][0]) for t in P.TS[1:-1]) + \
        f" and {P.CLAUDE_SCIENCE[('painel', 6)][0]}"
    man = " ".join((BASE / "preprint/manuscrito_preprint.md").read_text(
        encoding="utf-8").split())
    assert f"lead's in {nosso} of 200 runs" in man
    assert f"blind independent run in R (its per-simulation table is versioned) gave {cs}." in man
    assert f"({res[('painel', 5)]} of 200 simulated signals of marginal z = 5" in man
    assert "(one spurious second signal in 200 single-signal runs)" in man
    assert res[("painel", 0)] == 1
    for guia, e in (("docs/en/scientists.md", "and"), ("docs/pt-BR/cientistas.md", "e"),
                    ("docs/es/cientificos.md", "y")):
        txt = (BASE / guia).read_text(encoding="utf-8")
        n2 = ", ".join(str(res[("painel", t)]) for t in P.TS[1:-1]) + \
            f" {e} {res[('painel', 6)]}"
        c2 = ", ".join(str(P.CLAUDE_SCIENCE[("painel", t)][0]) for t in P.TS[1:-1]) + \
            f" {e} {P.CLAUDE_SCIENCE[('painel', 6)][0]}"
        assert n2 in txt and c2 in txt, guia


def test_poder_recusa_nsim_nao_positivo(tmp_path, monkeypatch):
    import poder_segundo_sinal_stx6 as P
    monkeypatch.setattr(P, "SAIDA_TSV", tmp_path / "x.tsv")
    with pytest.raises(SystemExit):
        P.main(["--nsim", "0"])
    assert not (tmp_path / "x.tsv").exists()


def test_susie_recusa_z_infinito():
    with pytest.raises(ValueError, match="infinito"):
        S.susie_rss([float("inf"), 1.0], [[1.0, 0.0], [0.0, 1.0]], 100)


@pytest.mark.parametrize("traco,q,valor,msg", [
    ("coloc", "idx1", "0.5", "não inteiro"),
    ("gwas", "n_cs", "0", "n_cs"),
])
def test_conferidor_recusa_fracao_e_n_cs_errado(tmp_path, monkeypatch, traco, q,
                                                valor, msg):
    import confere_coloc_susie_R as X
    linhas = X.saida_r("stx6").read_text(encoding="utf-8").splitlines()
    alvo = f"{traco}\t{q}\t0\t"
    i = next(k for k, l in enumerate(linhas) if l.startswith(alvo))
    linhas[i] = alvo + valor
    arq = tmp_path / "saida.tsv"
    arq.write_text("\n".join(linhas) + "\n", encoding="utf-8")
    monkeypatch.setattr(X, "saida_r", lambda gene: arq)
    with pytest.raises(SystemExit, match=msg):
        X.conferir("stx6", kriging=False)


def test_contagens_do_claude_science_saem_da_tabela_versionada():
    """CLAUDE_SCIENCE (citado no relatório, manuscrito e guias) é recontado
    da tabela por simulação que a conferência cega produziu, com o desfecho
    principal deste projeto (líder em um conjunto e 2º sinal em outro)."""
    import hashlib
    import poder_segundo_sinal_stx6 as P
    arq = BASE / "pipeline/data/claude_science_p3_simulacoes.csv"
    assert hashlib.sha256(arq.read_bytes()).hexdigest() == \
        "c6b2399dff6889469e5cb8d5f7f4bdb5bf9f455c26db6b8f6f052dca44fb39b6"
    with arq.open(encoding="utf-8") as fh:
        linhas = list(csv.DictReader(fh))
    cond = {"R do painel": "painel", "R bootstrap": "bootstrap"}
    for (c, t), (estrito, recuperada) in P.CLAUDE_SCIENCE.items():
        g = [r for r in linhas if cond[r["LD_no_ajuste"]] == c
             and int(r["z_marginal_2o"]) == t]
        assert len(g) == P.NSIM_CLAUDE_SCIENCE
        if t == 0:
            assert sum(int(r["n_CS"]) >= 2 for r in g) == estrito == recuperada
        else:
            assert sum(r["segundo_detectado"] == "1" for r in g) == recuperada
            assert sum(r["segundo_detectado"] == "1" and r["lead_em_CS"] == "1"
                       for r in g) == estrito


def test_poder_nsim_nao_canonico_nao_substitui_versionados(tmp_path, monkeypatch):
    """--nsim ≠ 200 grava no diretório experimental, nunca nos arquivos
    versionados que manuscrito e guias citam."""
    import poder_segundo_sinal_stx6 as P
    tsv, md = tmp_path / "canon.tsv", tmp_path / "canon.md"
    tsv.write_text("velho", encoding="utf-8")
    md.write_text("velho", encoding="utf-8")
    monkeypatch.setattr(P, "SAIDA_TSV", tsv)
    monkeypatch.setattr(P, "SAIDA_MD", md)
    monkeypatch.setattr(P, "EXPERIMENTAL", tmp_path / "exp")
    P.main(["--nsim", "1", "--proc", "2"])
    assert tsv.read_text(encoding="utf-8") == "velho"
    assert md.read_text(encoding="utf-8") == "velho"
    assert P.ler_tsv(tmp_path / "exp" / "canon.tsv")
    assert (tmp_path / "exp" / "canon.md").read_text(encoding="utf-8").strip()
