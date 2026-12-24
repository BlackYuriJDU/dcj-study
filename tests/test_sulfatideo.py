"""Protege research/sulfatideo_gal3st1/ e research/pleiotropia_neuro/.

Refaz as colocalizações no sangue, as sensibilidades e a MR a partir das tabelas versionadas; confere o coloc.susie do R
com a implementação em Python do repositório, numa janela menor; e compara os números do texto com os resultados."""
import csv
import hashlib
import importlib.util
import json
import re
import sys
from pathlib import Path
from statistics import NormalDist

import numpy as np
import pytest

RAIZ = Path(__file__).resolve().parents[1]
S, P = RAIZ / "research" / "sulfatideo_gal3st1", RAIZ / "research" / "pleiotropia_neuro"
sys.path.insert(0, str(RAIZ / "pipeline" / "lib"))
import susie_rss as SU  # noqa: E402

_spec = importlib.util.spec_from_file_location("sulfatideo_reanalise", S / "scripts" / "reanalise.py")
RE = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(RE)

TEXTO = " ".join((S / "RELATORIO.md").read_text(encoding="utf-8").split())
FINDINGS = (RAIZ / "FINDINGS.md").read_text(encoding="utf-8").splitlines()
ESPECIES = {"total": "total", "sm16_0": "GCST90025134", "sm16_0_oh": "GCST90025135", "sm24_0": "GCST90025136",
            "sm24_0_oh": "GCST90025137", "sm24_1": "GCST90025138", "sm24_1_oh": "GCST90025139", "dihex": "GCST90025193",
            "monohex": "GCST90025203", "trihex": "GCST90025217"}


def _json(p):
    return json.loads(p.read_text(encoding="utf-8"))


def _tsv(p):
    with open(p, encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def _br(x, casas):
    return f"{x:.{casas}f}".replace(".", ",")


def _iguais(a, b, onde=""):
    if isinstance(a, dict):
        assert a.keys() == b.keys(), onde
        for k in a:
            _iguais(a[k], b[k], f"{onde}/{k}")
    elif isinstance(a, list):
        assert len(a) == len(b), onde
        for i, (x, y) in enumerate(zip(a, b)):
            _iguais(x, y, f"{onde}[{i}]")
    elif isinstance(a, float):
        assert a == pytest.approx(b, abs=0, rel=1e-9), onde
    else:
        assert a == b, onde


@pytest.fixture(scope="module")
def novo():
    return RE.tudo()


@pytest.mark.parametrize("pasta", [S, P])
def test_pre_registros_nao_mudaram(pasta):
    h = hashlib.sha256((pasta / "PRE_REGISTRO.md").read_bytes()).hexdigest()
    assert h in (pasta / "CONGELAMENTO.md").read_text(encoding="utf-8")


def test_reanalise_versionada_e_o_recalculo(novo):
    _iguais(json.loads(json.dumps(novo)), _json(S / "resultados" / "reanalise.json"))


def test_colocalizacoes_do_ramo_original_reproduzem(novo):
    for t, arq in ESPECIES.items():
        velho = _json(S / "resultados" / f"coloc_{arq}.json")
        n = novo["coloc"][f"gal3st1:{t}"]
        assert n["n_pares"] == velho["n_pares"] == 1529
        for h in ("PP.H1", "PP.H3", "PP.H4", "PP.H4_p12_1e-6"):
            assert n["publicado"][h] == pytest.approx(velho[h], abs=1.01e-4), (t, h)
    for locus in ("prnp", "stx6"):
        velho = _json(S / "resultados" / f"coloc_{locus}.json")
        assert novo["coloc"][f"{locus}:total"]["publicado"]["PP.H4"] == pytest.approx(velho["PP.H4"], abs=1.01e-4)
        assert novo["coloc"][f"{locus}:total"]["n_pares"] == velho["n_pares"]


def test_direcoes_gravadas_seguem_os_arquivos():
    """O sinal de cada traço na variante do topo sai de novo das tabelas (o do cérebro estava trocado; emenda 3)."""
    arqs = [("gal3st1", t, a) for t, a in ESPECIES.items()] + [("prnp", "total", "prnp"), ("stx6", "total", "stx6"), ("cerebro", "cerebro", "cerebro")]
    for locus, t, arq in arqs:
        v = _json(S / "resultados" / f"coloc_{arq}.json")
        r = next(r for r in RE.tabela(f"pares_{locus}.tsv.gz") if int(r["pos37"]) == v["pos37_top"])
        zs, zt = float(r["beta_scjd"]) / float(r["se_scjd"]), float(r[f"beta_{t}"]) / float(r[f"se_{t}"])
        assert (round(zs, 2), round(zt, 2)) == pytest.approx((v["z_scjd_top"], v["z_traco_top"]), abs=0.011), arq
        assert (zs * zt > 0) == v["direcao_concordante"], arq


def test_cerebro(novo):
    c = novo["coloc"]["cerebro:cerebro"]
    assert c["n_pares"] == _json(S / "resultados" / "coloc_cerebro.json")["n_pares"]
    # O traço não está em desvios-padrão; o prior do coloc está (emenda 4, achado da conferência cega 10)
    certo, velho = c["em_desvios_padrao"], _json(S / "resultados" / "coloc_cerebro.json")
    assert f"PP.H1 = {_br(certo['PP.H1'], 2)}, PP.H4 = {_br(certo['PP.H4'], 3)} (até 24/12 este relatório dizia {_br(velho['PP.H1'], 2)} e {_br(velho['PP.H4'], 4)}" in TEXTO
    assert c["publicado"]["PP.H4"] == pytest.approx(velho["PP.H4"], abs=1.01e-4)
    assert f"um desvio-padrão vale cerca de {_br(c['dp_implicito'], 2)} na escala do arquivo" in TEXTO
    assert certo["PP.H4"] < 0.8 and certo["PP.H1"] < 0.95
    assert f"Em rs2267161 o z do traço é {_br(c['z_rs2267161'], 2)} no alelo que baixa o risco" in TEXTO
    f = next(float(r["freq_alt_eur"]) for (_, p), r in RE.dosagens("ld_1000g_eur_gal3st1.tsv.gz").items() if p == RE.MISSENSE)
    assert min(f, 1 - f) == pytest.approx(c["freq_ea_rs2267161"], abs=0.05)
    # |z| esperado com n = 1.016 para um efeito do tamanho do sulfatídeo total e para um de 0,03 DP
    ep = 1 / (2 * f * (1 - f) * 1016) ** 0.5
    b = abs(novo["wald_cis"]["rs2267158"]["beta_sulfatideo"])
    assert f"efeito de {_br(b, 2)}" in TEXTO and b / ep == pytest.approx(4.3, abs=0.1) and 0.032 / ep == pytest.approx(0.7, abs=0.05)


def test_conclusao_da_colocalizacao_nao_depende_do_arredondamento(novo):
    for t in ESPECIES:
        c = novo["coloc"][f"gal3st1:{t}"]
        compartilha = t.startswith(("total", "sm")) and t != "sm24_1"
        for v in (c["publicado"], c["z_do_p"]):
            assert (v["PP.H4"] >= 0.8) == compartilha, t
            assert (v["PP.H4_p12_1e-6"] >= 0.8) == compartilha, t
    tot = novo["coloc"]["gal3st1:total"]
    assert f"PP.H4 = {_br(tot['publicado']['PP.H4'], 3)} ({_br(tot['publicado']['PP.H4_p12_1e-6'], 3)} em p12 = 1e-6)" in TEXTO
    assert f"({tot['z_do_p']['n_pares']:,} pares), o PP.H4 fica em".replace(",", ".", 1) in TEXTO
    assert f"{_br(tot['z_do_p']['PP.H4'], 4)} ({_br(tot['z_do_p']['PP.H4_p12_1e-6'], 4)} em p12 = 1e-6)" in TEXTO


def test_coloc_susie_do_r_contra_a_implementacao_em_python():
    """Janela de 60 kb em torno dos dois sinais; no R a janela é inteira, por isso a tolerância de 0,02."""
    ld = RE.dosagens("ld_1000g_eur_gal3st1.tsv.gz")
    L = [r for r in RE.tabela("pares_gal3st1.tsv.gz") if ("22", r["pos37"]) in ld
         and min(abs(int(r["pos37"]) - int(p)) for p in (RE.LIDER, RE.SEGUNDO)) <= 60_000]
    G = np.array([RE.vetor(ld["22", r["pos37"]]) * (1 if ld["22", r["pos37"]]["alt"] == r["ea"] else -1) for r in L])
    LD = np.corrcoef(G).tolist()
    f1 = SU.run_susie([float(r["beta_scjd"]) / float(r["se_scjd"]) for r in L], LD, 17679)
    f2 = SU.run_susie([RE.z_do_p(float(r["beta_total"]), float(r["p_total"])) for r in L], LD, RE.N_LIPIDIO)
    assert [{L[i]["pos37"] for i in c} for c in f1["sets"]["cs"]] == [{RE.LIDER, RE.MISSENSE}]
    py = {L[r["hit2"]]["pos37"]: r["pp"] for r in SU.coloc_susie(f1, f2, p12=1e-5)}
    R = {r["hit_traco"]: r for r in _tsv(S / "resultados" / "coloc_susie.tsv") if r["traco"] == "total"}
    assert set(py) == set(R) == {RE.LIDER, RE.SEGUNDO}
    for p, pp in py.items():
        assert pp[4] == pytest.approx(float(R[p]["PP.H4"]), abs=0.02)
    assert py[RE.LIDER][4] > 0.99 and py[RE.SEGUNDO][3] > 0.8


def test_coloc_susie_no_texto():
    linhas = _tsv(S / "resultados" / "coloc_susie.tsv")
    assert all(r["convergiu"] == "TRUE" and float(r["lambda"]) < 0.03 for r in linhas)
    scjd = next(r for r in linhas if r["traco"] == "scjd")
    assert scjd["conjuntos"].startswith("30950360(n=2,") and ";" not in scjd["conjuntos"]
    a, b = [r for r in linhas if r["traco"] == "total"]
    assert f"PP.H4 = {_br(float(a['PP.H4']), 4)} contra o risco ({_br(float(a['PP.H4_p12_1e6']), 4)} em p12 = 1e-6)" in TEXTO
    assert f"PP.H3 = {_br(float(b['PP.H3']), 2)} e PP.H4 = {_br(float(b['PP.H4']), 4)}" in TEXTO
    esp = [float(r["PP.H4"]) for r in linhas if r["traco"] not in ("scjd", "total") and r["PP.H4"] and float(r["PP.H4"]) > 0.5]
    assert len(esp) == 5 and f"com PP.H4 de {_br(min(esp), 4)} a {_br(max(esp), 4)}" in TEXTO
    assert next(r for r in linhas if r["traco"] == "sm24_1")["conjuntos"] == "nenhum"


def test_mr_e_o_que_a_derruba(novo):
    pre, usada = novo["mr"]["r2<0.001"], novo["mr"]["r2<0.01"]
    velho = _json(S / "resultados" / "mr_genomica.json")
    assert usada["todos"]["beta"] == pytest.approx(velho["IVW"]["beta"], abs=1e-4)
    assert {f"{d['chr']}:{d['pos37']}" for d in velho["instrumentos"]} == set(usada["instrumentos"])
    t = pre["todos"]
    assert (t["n"], f"IVW {_br(t['beta'], 3)} (ep {_br(t['se'], 3)}), p = {_br(t['p'], 4)}" in TEXTO) == (7, True)
    assert f"Sem o chr4 (UGT8), p = {_br(usada['sem_um_cromossomo']['4']['p'], 3)}" in TEXTO
    par, par_pre = usada["sem_dois_cromossomos"]["4+17"], pre["sem_dois_cromossomos"]["4+17"]
    assert f"Sem o chr4 e sem o chr17, p = {_br(par['p'], 2)} ({_br(par_pre['p'], 2)} com a poda pré-registrada)" in TEXTO
    assert f"sobra {_br(par['beta'], 3)} (ep {_br(par['se'], 3)})" in TEXTO
    assert usada["palindromicos"] == pre["palindromicos"] == ["17:37400025"]
    v = novo["mr"]["palindromico_por_ld"]
    assert v["vizinhas"] == v["mesmo_sinal"] > 0 and v["wald_min"] < v["wald"] < v["wald_max"]
    assert f"as {v['vizinhas']} vizinhas não palindrômicas com r² ≥ 0,95" in TEXTO
    assert f"({_br(v['wald_min'], 2)} a {_br(v['wald_max'], 2)}, contra {_br(v['wald'], 2)} nele)" in TEXTO
    assert f"its {v['vizinhas']} close proxies all agree" in next(x for x in FINDINGS if x.startswith("| Outside GAL3ST1"))
    l = next(x for x in FINDINGS if x.startswith("| Outside GAL3ST1"))
    assert f"IVW {t['beta']:.3f} (SE {t['se']:.3f}), p = {t['p']:.4f}, {t['n']} instruments" in l
    assert f"Without the UGT8 instrument p = {pre['sem_um_cromossomo']['4']['p']:.3f}" in l and f"p = {par_pre['p']:.2f}" in l
    assert "Hypothesis" in l
    ugt8 = next(d for d in velho["instrumentos"] if d["chr"] == "4")
    assert f"Wald ratio +{ugt8['wald']:.3f}, SE {ugt8['wald_se']:.3f}, p = 0.006" in l
    assert 2 * NormalDist().cdf(-abs(ugt8["wald"] / ugt8["wald_se"])) == pytest.approx(0.006, abs=5e-4)


def test_fita_das_variantes_da_mr():
    comp, mesma, trocada = str.maketrans("ACGT", "TGCA"), 0, 0
    for d in _tsv(S / "dados" / "mr_pares.tsv"):
        a, b = {d["ea_exp"], d["oa_exp"]}, {d["ea_out"], d["oa_out"]}
        if a in ({"A", "T"}, {"C", "G"}):
            continue
        mesma += a == b
        trocada += a != b and {x.translate(comp) for x in a} == b
    assert trocada == 0 and f"as {mesma} variantes não palindrômicas" in TEXTO


def test_segundo_sinal_e_wald_em_cis(novo):
    w = novo["wald_cis"]
    a, b, d = w["rs2267158"], w["rs1040422_segundo_sinal"], w["diferenca_lider_menos_segundo"]
    assert (f"A razão de Wald é {_br(a['wald'], 2)} (ep {_br(a['wald_se'], 2)}) na líder e {_br(b['wald'], 2)} "
            f"(ep {_br(b['wald_se'], 2)}) no segundo sinal; a diferença dá z = {_br(d['z'], 2)}, p = {_br(d['p'], 3)}") in TEXTO
    j = w["ajustados_um_pelo_outro"]
    assert (f"dá {_br(j['wald'][0], 2)} (ep {_br(j['wald_se'][0], 2)}) contra {_br(j['wald'][1], 2)} (ep {_br(j['wald_se'][1], 2)}), "
            f"p = {_br(j['p'], 3)} (emenda 4)") in TEXTO
    assert b["r2_com_lider"] < 0.01 and b["p_scjd"] > 0.8 and w["rs2267161"]["r2_com_lider"] > 0.9
    cis = _json(S / "resultados" / "mr_cis.json")["instrumentos"][0]
    assert cis["pos37"] == int(RE.LIDER) and "razão de Wald com rs2267158 (F = 110)" in TEXTO


def test_genes_vizinhos_no_texto():
    v = {r["gene"]: r for r in _tsv(S / "dados" / "vizinhos_kucukali.tsv")}
    perto = {g: r for g, r in v.items() if g != "INPP5J"}
    testados = {g: float(r["maior_PP.H4"]) for g, r in perto.items() if int(r["conjuntos_testados"])}
    assert (len(perto), len(testados)) == (15, 14) and max(testados.values()) < 0.8
    assert "Dos 15 genes codificantes com nome a até 250 kb da líder (Ensembl, GRCh37), 14 foram testados e nenhum chega a 0,8" in TEXTO
    ordem = sorted(testados, key=testados.get, reverse=True)
    assert ordem[:2] == ["MTFP1", "RNF215"]
    assert f"MTFP1 na micróglia ({_br(testados['MTFP1'], 2)}) e RNF215 no córtex frontal ({_br(testados['RNF215'], 2)})" in TEXTO
    assert f"chega a {_br(float(v['INPP5J']['maior_PP.H4']), 2)} num conjunto" in TEXTO
    assert f"nenhum dos {v['GAL3ST1']['conjuntos_testados']} conjuntos (maior PP.H4 = {_br(testados['GAL3ST1'], 3)}" in TEXTO
    dep = [r for r in _tsv(RAIZ / "research/comparacao_kucukali_2025/dados/deposito_loci.tsv") if r["gene"] == "GAL3ST1"]
    assert len(dep) == 13 and max(float(r["PP.H4"]) for r in dep) == pytest.approx(testados["GAL3ST1"], abs=1e-4)


def test_texto_sem_os_erros_corrigidos_na_emenda_3():
    assert "no promotor de GAL3ST1" not in TEXTO and "Ninguém tinha testado" not in TEXTO
    assert "rs2267161 (F = 110)" not in TEXTO and "276" not in TEXTO
    assert "Colocalização não é mediação" in TEXTO and "10.1093/brain/awaf032" in TEXTO
    l = next(x for x in FINDINGS if x.startswith("| The sCJD risk signal at GAL3ST1"))
    assert "not mediation" in l and "Küçükali 2025" in l and "Blind-checked ([`verificacao/10`]" in l
    c = _json(S / "resultados" / "reanalise.json")["coloc"]["cerebro:cerebro"]["em_desvios_padrao"]
    assert f"indeterminate (PP.H1 {c['PP.H1']:.2f}, PP.H4 {c['PP.H4']:.3f})" in l


def test_pleiotropia_tabela_do_nulo():
    """Cada linha da tabela contra as 100 permutações gravadas."""
    texto = (P / "RELATORIO.md").read_text(encoding="utf-8")
    nomes = {"Alzheimer": "AD", "Parkinson": "PD", "ELA": "ALS", "Corpos de Lewy": "DLB", "PSP": "PSP",
             "Atrofia de múltiplos sistemas": "MSA", "Altura (controle negativo)": "HEIGHT"}
    vistos = 0
    for ln in texto.splitlines():
        c = [x.strip().strip("*") for x in ln.strip("|").split("|")]
        if len(c) != 8 or c[0] not in nomes:
            continue
        vistos += 1
        res, perm = (_json(P / "resultados" / f"{q}_{nomes[c[0]]}.json" if q == "permutacao" else P / "resultados" / f"{nomes[c[0]]}_{q}.json")
                     for q in ("resumo", "permutacao"))
        for i, crit in ((1, "forte"), (4, "fraco")):
            obs = res[f"cond_{crit}"]["novos"]
            assert int(c[i]) == obs, (c[0], crit)
            m = re.match(r"([\d,]+) \(([\d,]+)\)", c[i + 1])
            assert float(m[1].replace(",", ".")) == pytest.approx(perm[f"novos_{crit}_media"], abs=0.006)
            assert float(m[2].replace(",", ".")) == pytest.approx(perm[f"novos_{crit}_p95"], abs=0.006)
            nulo = [x[f"novos_{crit}"] for x in perm["por_perm"]]
            assert len(nulo) == 100
            p = (1 + sum(x >= obs for x in nulo)) / 101
            assert float(c[i + 2].replace(",", ".")) == pytest.approx(p, abs=0.006), (c[0], crit)
            assert p > 0.05
        assert int(c[7]) == res["conj"]["loci"]
    assert vistos == 7


def test_pleiotropia_nenhuma_colocalizacao():
    h4 = {}
    for a in sorted((P / "resultados").glob("coloc_*.tsv")):
        for r in _tsv(a):
            h4[a.stem[6:], r["rsid"]] = float(r["PP.H4"])
    assert len({k[0] for k in h4}) == 6 and max(h4.values()) < 0.8
    l = next(x for x in FINDINGS if x.startswith("| No pleiotropy between"))
    assert f"(max {max(h4.values()):.2f})" in l and "empirical p 0.11–1.0" in l
