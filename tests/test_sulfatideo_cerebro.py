"""Protege research/sulfatideo_cerebro/ e o artigo do sulfatídeo (preprint/sulfatideo/manuscript.md).

Refaz das tabelas versionadas os efeitos nas líderes, as colocalizações com a imagem e com os eQTL e a condicional de UGT8;
confere o coloc.susie do R com a implementação em Python, em janelas menores; e compara os números dos textos com os resultados."""
import csv
import hashlib
import importlib.util
import json
import re
import sys
from decimal import ROUND_HALF_UP, Decimal
from pathlib import Path

import numpy as np
import pytest

RAIZ = Path(__file__).resolve().parents[1]
C, G, P = (RAIZ / "research" / n for n in ("sulfatideo_cerebro", "sulfatideo_gal3st1", "pleiotropia_neuro"))
sys.path.insert(0, str(RAIZ / "pipeline" / "lib"))
import susie_rss as SU  # noqa: E402


def _modulo(nome, arq):
    spec = importlib.util.spec_from_file_location(nome, arq)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


RI = _modulo("sulfatideo_reanalise_imagem", C / "scripts" / "reanalise_imagem.py")
RE = _modulo("sulfatideo_reanalise_b", G / "scripts" / "reanalise.py")
ICVF, MD = RI.TRACOS[:4], RI.TRACOS[4:]
NOMES = {"gal3st1": "GAL3ST1", "ugt8": "UGT8", "fads": "FADS1/2", "prnp": "PRNP"}


def _json(p):
    return json.loads(p.read_text(encoding="utf-8"))


def _tsv(p):
    with open(p, encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def _corrido(p):
    return " ".join(p.read_text(encoding="utf-8").replace("\n> ", "\n").split())


TEXTO, ARTIGO = _corrido(C / "RELATORIO.md"), _corrido(RAIZ / "preprint" / "sulfatideo" / "manuscript.md")
FINDINGS = (RAIZ / "FINDINGS.md").read_text(encoding="utf-8").splitlines()


def _br(x, casas):
    return f"{x:.{casas}f}".replace(".", ",")


def _en(x, casas, sinal=False):
    return (f"{x:+.{casas}f}" if sinal else f"{x:.{casas}f}").replace("-", "−")


@pytest.fixture(scope="module")
def novo():
    return RI.tudo()


@pytest.fixture(scope="module")
def gal():
    return _json(G / "resultados" / "reanalise.json")   # test_sulfatideo.py garante que é o recálculo


@pytest.fixture(scope="module")
def susie():
    return {n: _tsv(C / "resultados" / f"coloc_susie_imagem_{n}.tsv") for n in ("gal3st1", "ugt8", "fads")}


def _faixa(d, locus, lado, h):
    v = [x[lado][h] for k, x in d.items() if k.startswith(f"{locus}:")]
    return min(v), max(v)


def _tem(texto, *frases):
    faltam = [f for f in frases if f not in texto]
    assert not faltam, faltam


# ------------------------------------------------------------------ dados e recálculo
def test_plano_nao_mudou():
    h = hashlib.sha256((C / "PRE_REGISTRO.md").read_bytes()).hexdigest()
    assert h in (C / "CONGELAMENTO.md").read_text(encoding="utf-8")


def test_recortes_sao_os_da_proveniencia():
    linhas = [x.split("\t") for x in (C / "dados" / "proveniencia_imagem.tsv").read_text(encoding="utf-8").splitlines()]
    vistos = 0
    for x in linhas:
        if x[0] in NOMES:
            arq = C / "dados" / f"pares_imagem_{x[0]}.tsv.gz"
            assert hashlib.sha256(arq.read_bytes()).hexdigest() == x[-1], x[0]
            L = RI.tabela(arq)
            assert [len(L), *(sum(bool(r[f"beta_{g}"]) for r in L) for g in RI.TRACOS)] == [int(v) for v in x[1:-1]]
            vistos += 1
    assert vistos == 4 and {x[0] for x in linhas} >= set(RI.TRACOS)


@pytest.mark.parametrize("locus", ["gal3st1", "prnp"])
def test_sangue_e_risco_iguais_aos_da_outra_frente(locus):
    """As duas frentes extraíram a sCJD e o sulfatídeo total por conta própria."""
    a, b = RI.pares(locus), RE.tabela(f"pares_{locus}.tsv.gz")
    assert len(a) == len(b)
    por = {(r["pos37"], r["ea"], r["oa"]): r for r in b}
    for r in a:
        s = por[r["pos37"], r["ea"], r["oa"]]
        for c in ("beta_scjd", "se_scjd", "p_scjd", "beta_total", "se_total", "p_total"):
            assert float(r[c]) == float(s[c]), (r["pos37"], c)


def test_reanalise_versionada_e_o_recalculo(novo):
    assert json.loads(json.dumps(novo)) == _json(C / "resultados" / "reanalise_imagem.json")


def test_resultados_originais_reproduzem(novo):
    """Os 56 PP e os 32 z de 21 a 23/12, contra recortes baixados de novo. As palindrômicas ambíguas ainda entravam."""
    n = maior = 0
    for arq in sorted((C / "resultados").glob("coloc_*_*.json")):
        _, tipo, locus, quem = arq.stem.split("_", 3)
        fonte = novo["coloc_com_ambiguas"] if quem.startswith("GCST") else novo["eqtl"]
        v, w = _json(arq), fonte[f"{locus}:{quem}"]["sulfatideo" if tipo == "exp" else "risco"]
        maior = max(maior, *(abs(v[h] - w[h]) for h in ("PP.H0", "PP.H1", "PP.H2", "PP.H3", "PP.H4", "PP.H4_p12_1e-6")))
        n += 1
    assert n == 56 and maior < 0.0141
    for locus, v in novo["lideres"].items():
        o = _json(C / "resultados" / f"lider_{locus}.json")
        assert v["pos37"] == o["pos37"] and v["alelo"] == o["alelo_de_referencia"]
        assert v["z"] == {"total": o["sulfatideo"]["z"], "scjd": o["risco_scjd"]["z"], **{g: o["imagem"][g]["z"] for g in RI.TRACOS}}
    o, c = _json(C / "resultados" / "condicional_ugt8.json"), novo["condicional_ugt8"]
    assert c["total"]["maior_z_condicional"] == o["max_abs_z_cond_a"] and c["GCST90004329"]["maior_z_condicional"] == o["max_abs_z_cond_b"]


def test_palindromicas_ambiguas_saem_e_quase_nao_pesam(novo):
    n = {k: sum(RI.ambigua(r) for r in RI.pares(k)) for k in NOMES}
    emendas = _corrido(C / "EMENDAS.md")
    assert f"({n['gal3st1']} em GAL3ST1, {n['ugt8']} em UGT8, {n['fads']} em FADS1/2 e {n['prnp']} em PRNP)" in emendas
    d = max(abs(novo["coloc"][k][l][h] - novo["coloc_com_ambiguas"][k][l][h]) for k in novo["coloc"] for l in ("sulfatideo", "risco")
            for h in ("PP.H0", "PP.H1", "PP.H2", "PP.H3", "PP.H4", "PP.H4_p12_1e-6"))
    assert round(d, 3) == 0.012
    _tem(emendas, "qualquer PP é 0,012")
    _tem(ARTIGO, "no posterior probability moves by more than 0.012")


# ------------------------------------------------------------------ coloc.susie
def test_coloc_susie_lido_pela_regra_da_emenda_5(susie):
    for L in susie.values():
        assert all(r["convergiu"] == "TRUE" and max(float(r["lambda_exp"]), float(r["lambda_img"])) < 0.03 for r in L)
    comum = {"30950360", "30953295"}
    lider = {l: [r for r in susie["gal3st1"] if r["exposicao"] == l and {r["hit_exp"], r["hit_img"]} <= comum] for l in ("risco", "sulfatideo")}
    for l, L in lider.items():
        assert [r["traco"] for r in L] == list(RI.TRACOS) and all(float(r["PP.H4"]) >= 0.8 and float(r["PP.H4_p12_1e6"]) >= 0.8 for r in L)
        assert all(re.match(r"3095(0360|3295)\(n=2,", r["conjuntos_img"]) for r in L)
    h = {l: sorted(float(r["PP.H4"]) for r in L) for l, L in lider.items()}
    h6 = min(float(r["PP.H4_p12_1e6"]) for L in lider.values() for r in L)
    _tem(TEXTO, f"vai de {_br(h['risco'][0], 4)} a {_br(h['risco'][-1], 4)} contra o risco e de {_br(h['sulfatideo'][0], 4)} a "
                f"{_br(h['sulfatideo'][-1], 4)} contra o sulfatídeo ({_br(h6, 3)} ou mais em p12 = 1e-6)")
    _tem(ARTIGO, f"pairs with the risk set at PP.H4 {h['risco'][0]:.4f}–{h['risco'][-1]:.4f} and with the main sulfatide set at "
                 f"{h['sulfatideo'][0]:.4f}–{h['sulfatideo'][-1]:.4f}", "at least 0.998 when several signals per trait are allowed")
    assert min(h["risco"][0], h["sulfatideo"][0]) >= 0.998
    outros = [r for r in susie["gal3st1"] if not {r["hit_exp"], r["hit_img"]} <= comum]
    assert max(float(r["PP.H4"]) for r in outros) < 0.02
    extra = [r for r in outros if r["exposicao"] == "risco"]
    assert [r["traco"] for r in extra] == ["GCST90004330", "GCST90004345"] and round(max(float(r["PP.H4"]) for r in extra), 3) == 0.007
    _tem(TEXTO, "pureza baixa (0,67 e 0,52)", "PP.H4 de até 0,007 contra o risco")
    _tem(ARTIGO, "not shared with risk (PP.H4 at most 0.007)")
    assert {r["conjuntos_img"] for r in susie["ugt8"]} == {"nenhum"} and {r["conjuntos_exp"].split(",")[0] for r in susie["ugt8"]} == {"115463103(n=9"}
    _tem(TEXTO, "conjunto crível de 9 variantes; a imagem não tem nenhum")
    com = [r for r in susie["fads"] if r["conjuntos_img"] != "nenhum"]
    assert len(susie["fads"]) == 6 and [r["traco"] for r in com] == ["GCST90004345"]
    f = com[0]
    assert abs(int(f["hit_img"]) - int(f["hit_exp"])) == pytest.approx(90_000, abs=500)
    _tem(TEXTO, f"a 90 kb da líder do sulfatídeo, e é outro sinal: PP.H3 = {_br(float(f['PP.H3']), 3)}, PP.H4 = {_br(float(f['PP.H4']), 4)}")
    _tem(ARTIGO, f"90 kb from the sulfatide lead and distinct from it (PP.H3 {float(f['PP.H3']):.3f}, PP.H4 {float(f['PP.H4']):.4f})",
         "five of the six imaging traits have no credible set in the window")


@pytest.mark.parametrize("locus,traco,centros,n_img", [*(("gal3st1", g, ("30950360",), 1) for g in RI.TRACOS), ("fads", "GCST90004330", ("61604814",), 0),
                                                       ("fads", "GCST90004345", ("61604814", "61694563"), 1)])
def test_coloc_susie_do_r_contra_a_implementacao_em_python(susie, locus, traco, centros, n_img):
    """Só as variantes a até 40 kb dos picos; no R a janela é inteira, por isso a tolerância."""
    ld = {r["pos_b37"]: r for r in RI.tabela(G / "dados" / "ld_1000g_eur_gal3st1.tsv.gz" if locus == "gal3st1" else C / "dados" / f"ld_1000g_eur_{locus}.tsv.gz")}
    L = [r for r in RI.pares(locus) if r["pos37"] in ld and r[f"beta_{traco}"] and not RI.ambigua(r)
         and min(abs(int(r["pos37"]) - int(p)) for p in centros) <= 40_000]
    X = np.array([[int(c) for c in ld[r["pos37"]]["dosagens"]] for r in L], float)
    X = np.array([x if r["ea"] == ld[r["pos37"]]["alt"] else 2 - x for x, r in zip(X, L)])
    v = X.std(1) > 0
    X, L = X[v], [r for r, k in zip(L, v) if k]
    LD = np.corrcoef(X).tolist()
    a = SU.run_susie([RE.z_do_p(float(r["beta_total"]), float(r["p_total"])) for r in L], LD, RE.N_LIPIDIO)
    b = SU.run_susie([RI.z(r, traco) for r in L], LD, 20_860)
    assert len(b["sets"]["cs"] or []) == n_img
    if locus == "gal3st1":
        assert [{L[i]["pos37"] for i in c} for c in b["sets"]["cs"]] == [{"30950360", "30953295"}]
    if n_img:
        alvo = next(r for r in susie[locus] if r["exposicao"] == "sulfatideo" and r["traco"] == traco)
        py = max(SU.coloc_susie(a, b, p12=1e-5), key=lambda r: r["pp"][4])["pp"]
        assert py[4] == pytest.approx(float(alvo["PP.H4"]), abs=0.02) and py[3] == pytest.approx(float(alvo["PP.H3"]), abs=0.05)


# ------------------------------------------------------------------ relatório
def test_tabela_das_lideres(novo):
    vistos = 0
    for ln in (C / "RELATORIO.md").read_text(encoding="utf-8").splitlines():
        c = [x.strip().strip("*") for x in ln.strip("|").split("|")]
        locus = next((k for k, n in NOMES.items() if c[0] == n and len(c) == 10), None)
        if locus:
            v = novo["lideres"][locus]
            assert c[1] == v["rsid"]
            assert [float(x.replace(",", ".")) for x in c[2:]] == pytest.approx(list(v["z"].values()), abs=0.005), locus
            vistos += 1
    assert vistos == 4
    z = {k: novo["lideres"][k]["z"] for k in NOMES}
    for k in ("gal3st1", "ugt8"):
        assert all(z[k][g] < 0 for g in ICVF) and all(z[k][g] > 0 for g in MD)
    assert all(z["fads"][g] > 0 for g in ICVF) and all(z["fads"][g] < 0 for g in MD)
    assert max(abs(z["prnp"][g]) for g in RI.TRACOS) <= 1.0


def test_faixas_das_colocalizacoes_no_relatorio(novo):
    d = novo["coloc"]

    def fx(locus, lado, h, casas=3):
        a, b = _faixa(d, locus, lado, h)
        return f"{_br(a, casas)} a {_br(b, casas)}"
    for lado in ("sulfatideo", "risco"):
        a, b = _faixa(d, "gal3st1", lado, "PP.H4_p12_1e-6")
        assert all(round(x, 3) == 0.999 for x in _faixa(d, "gal3st1", lado, "PP.H4"))
        _tem(TEXTO, f"**PP.H4 0,999 nos seis** ({_br(a, 3)}–{_br(b, 3)}")
    _tem(TEXTO, f"| UGT8 | {fx('ugt8', 'sulfatideo', 'PP.H4')}, com PP.H1 de {fx('ugt8', 'sulfatideo', 'PP.H1', 2)} | "
                f"{fx('ugt8', 'risco', 'PP.H4')}, com PP.H0 de {fx('ugt8', 'risco', 'PP.H0', 2)} |",
         f"| PRNP | {fx('prnp', 'sulfatideo', 'PP.H4')}, com PP.H0 ~0,90 | {fx('prnp', 'risco', 'PP.H4')}, com PP.H1 ~0,96 |")
    genu, corpo = (d[f"fads:{g}"]["sulfatideo"]["PP.H4"] for g in ("GCST90004329", "GCST90004330"))
    resto = [d[f"fads:{g}"]["sulfatideo"]["PP.H4"] for g in RI.TRACOS if g not in ("GCST90004329", "GCST90004330")]
    _tem(TEXTO, f"| FADS1/2 | {_br(genu, 2)} (genu) e {_br(corpo, 2)} (corpo), direção invertida; {_br(min(resto), 2)} a {_br(max(resto), 2)} nos outros | "
                f"{fx('fads', 'risco', 'PP.H4')} |")


def test_ugt8_condicional_e_eqtl_no_relatorio(novo):
    c = novo["condicional_ugt8"]
    mesmos = [g for g in RI.TRACOS if c[g]["pos37_bruto"] == 115534729]
    assert mesmos == [g for g in RI.TRACOS if g != "GCST90004063"] and {c[g]["r_do_topo_bruto_com_lider"] for g in mesmos} == {0.26}
    icvf, md = sorted(c[g]["maior_z_bruto"] for g in ICVF), c["GCST90004230"]["maior_z_bruto"]
    cond = sorted(c[g]["z_condicional_do_topo_bruto"] for g in mesmos)
    _tem(TEXTO, f"um |z| de {_br(c['total']['maior_z_condicional'], 2)} perto", f"|z| de {_br(icvf[0], 2)} a {_br(icvf[-1], 2)} no ICVF e {_br(md, 2)} no MD",
         f"de {_br(cond[0], 2)} a {_br(cond[-1], 2)} depois de condicionar na líder")
    _tem(ARTIGO, f"|z| {icvf[0]:.2f} to {icvf[-1]:.2f} for ICVF and {md:.2f} for MD in the forceps minor, {cond[0]:.2f} to {cond[-1]:.2f} after conditioning")
    assert md < 5.45   # abaixo de 5e-8
    e = novo["eqtl"]
    o, p = e["gal3st1:Oligodendrocytes"], e["gal3st1:OPCs_COPs"]
    assert max(x[l]["PP.H4"] for x in e.values() for l in ("risco", "sulfatideo")) < 0.8
    _tem(TEXTO, f"PP.H4 {_br(o['risco']['PP.H4'], 3)} em oligodendrócitos e {_br(p['risco']['PP.H4'], 3)} em OPCs/COPs, com PP.H1 de "
                f"{_br(p['risco']['PP.H1'], 2)} a {_br(o['risco']['PP.H1'], 2)}", f"z do eQTL é {_br(o['z_eqtl_na_lider'], 2)} e {_br(p['z_eqtl_na_lider'], 2)}")
    _tem(ARTIGO, f"PP.H4 {o['risco']['PP.H4']:.3f} in oligodendrocytes and {p['risco']['PP.H4']:.3f} in OPCs/COPs with PP.H1 "
                 f"{p['risco']['PP.H1']:.2f}–{o['risco']['PP.H1']:.2f}", f"is {_en(o['z_eqtl_na_lider'], 2)} and {_en(p['z_eqtl_na_lider'], 2)}")
    maior = max(e[f"ugt8:{x}"]["maior_z_eqtl"] for x in RI.CELULAS)
    _tem(TEXTO, f"eQTL em toda a janela é {_br(maior, 1)}")
    _tem(ARTIGO, f"largest eQTL |z| anywhere in the window is {maior:.1f}")


# ------------------------------------------------------------------ artigo e FINDINGS
def test_artigo_sangue_e_cerebro(gal):
    c = gal["coloc"]
    t, cer = c["gal3st1:total"]["publicado"], c["cerebro:cerebro"]
    _tem(ARTIGO, f"shared causal variant (PP.H4 {t['PP.H4']:.3f}; {t['PP.H4_p12_1e-6']:.3f} at p12 = 10⁻⁶)", f"with PP.H3 {t['PP.H3']:.3f}")
    esp = [c[f"gal3st1:{s}"]["publicado"]["PP.H4"] for s in ("sm16_0", "sm16_0_oh", "sm24_0", "sm24_0_oh", "sm24_1_oh")]
    _tem(ARTIGO, f"(PP.H4 {min(esp):.4f}–{max(esp):.3f})", f"d18:1/24:1 without hydroxylation (PP.H4 {c['gal3st1:sm24_1']['publicado']['PP.H4']:.3f}")
    m, d, tri = (c[f"gal3st1:{s}"]["publicado"]["PP.H4"] for s in ("monohex", "dihex", "trihex"))
    _tem(ARTIGO, f"do not colocalize ({min(m, d, tri):.4f}–{max(m, d, tri):.4f})", f"PP.H4 {m:.4f} (trait", f"dihexosylceramide {d:.4f}", f"trihexosylceramide {tri:.4f}")
    p, s = c["prnp:total"], c["stx6:total"]
    _tem(ARTIGO, f"PP.H4 {p['publicado']['PP.H4']:.3f} at *PRNP* ({p['n_pares']:,} pairs) and {s['publicado']['PP.H4']:.3f} at *STX6* ({s['n_pares']} pairs)")
    e = cer["em_desvios_padrao"]
    _tem(ARTIGO, f"PP.H1 is {e['PP.H1']:.2f} and PP.H4 {e['PP.H4']:.3f}", f"brain z is {_en(cer['z_rs2267161'], 2)}",
         f"gave PP.H4 {cer['publicado']['PP.H4']:.4f} instead of {e['PP.H4']:.3f}", f"deviation is about {cer['dp_implicito']:.2f}")
    a, b = [r for r in _tsv(G / "resultados" / "coloc_susie.tsv") if r["traco"] == "total"]
    _tem(ARTIGO, f"PP.H4 {float(a['PP.H4']):.4f} ({float(a['PP.H4_p12_1e6']):.4f} at p12 = 10⁻⁶)", f"(PP.H3 {float(b['PP.H3']):.2f}, PP.H4 {float(b['PP.H4']):.4f})")
    k = _json(G / "resultados" / "condicional.json")
    _tem(ARTIGO, f"maximum |z| of {k['max_abs_z_cond_a']} across {k['n_testadas_a']:,} variants", f"conditional z {k['max_abs_z_cond_b']}")
    w = gal["wald_cis"]
    x, y, dif, j = w["rs2267158"], w["rs1040422_segundo_sinal"], w["diferenca_lider_menos_segundo"], w["ajustados_um_pelo_outro"]
    _tem(ARTIGO, f"{x['wald']:.2f} (SE {x['wald_se']:.2f}) at the lead against {_en(y['wald'], 2)} (SE {y['wald_se']:.2f}) at the second signal, a difference of "
                 f"z = {dif['z']} (p = {dif['p']:.3f}); with each signal adjusted for the other, {j['wald'][0]:.2f} (SE {j['wald_se'][0]:.2f}) against "
                 f"{_en(j['wald'][1], 2)} (SE {j['wald_se'][1]:.2f}), p = {j['p']:.3f}")


def test_artigo_randomizacao_mendeliana(gal):
    a, b, v = gal["mr"]["r2<0.001"], gal["mr"]["r2<0.01"], gal["mr"]["palindromico_por_ld"]
    x, y, p4, p417 = a["todos"], b["todos"], "4", "4+17"
    um, dois = "sem_um_cromossomo", "sem_dois_cromossomos"
    _tem(ARTIGO, f"estimate of {x['beta']:.3f} (SE {x['se']:.3f}; p = {x['p']:.4f}), an odds ratio of {np.exp(x['beta']):.2f}",
         f"Cochran's Q is {x['Q']:.2f} (p = {x['Q_p']:.2f}) and the MR-Egger intercept {a['egger']['intercepto']:.3f} (SE {a['egger']['intercepto_se']:.3f})",
         f"{y['beta']:.3f} (SE {y['se']:.3f}; p = {y['p']:.4f}), weighted median 0.269, Q {y['Q']:.2f} (p = {y['Q_p']:.2f}",
         f"Egger intercept {b['egger']['intercepto']:.3f} (SE {b['egger']['intercepto_se']:.3f})",
         f"(inverse-variance weighted {x['beta']:.3f}, SE {x['se']:.3f}, p = {x['p']:.4f}, seven instruments; Egger intercept {a['egger']['intercepto']:.3f}, SE {a['egger']['intercepto_se']:.3f})",
         f"to p = {a[um][p4]['p']:.3f} ({b[um][p4]['p']:.3f} at r² < 0.01)", f"takes it to p = {a[dois][p417]['p']:.2f} ({b[dois][p417]['p']:.2f})")
    assert (x["n"], y["n"], len(a[dois]) + 6) == (7, 8, 21)
    outros = [r["p"] for k, r in a[dois].items() if "4" in k.split("+") and k != p417]
    assert len(outros) == 4 and max(r["p"] for r in a[dois].values()) == a[dois][p417]["p"]
    _tem(ARTIGO, f"the other four pairs that include chromosome 4 give p from {min(outros):.3f} to {max(outros):.2f}")
    fora = [r["beta"] for r in a[um].values()]
    _tem(ARTIGO, f"stays positive ({min(fora):.3f} to {max(fora):.3f})", f"all {v['vizinhas']} non-palindromic variants with r² ≥ 0.95 to it have "
                 f"Wald ratios of the same sign and size ({v['wald_min']:.2f} to {v['wald_max']:.2f})")
    mr = {d["chr"]: d for d in _json(G / "resultados" / "mr_genomica.json")["instrumentos"] if d["chr"] in ("4", "17")}
    _tem(ARTIGO, f"(Wald ratio +{mr['4']['wald']:.3f}, SE {mr['4']['wald_se']:.3f}", f"(+{mr['17']['wald']:.3f}, SE {mr['17']['wald_se']:.3f}")
    cis = _json(G / "resultados" / "mr_cis.json")["instrumentos"][0]
    _tem(ARTIGO, f"({cis['wald']:.3f}, SE {cis['wald_se']:.3f})")


def test_artigo_imagem(novo):
    z, d = {k: novo["lideres"][k]["z"] for k in NOMES}, novo["coloc"]
    g, u, f = z["gal3st1"], z["ugt8"], z["fads"]
    _tem(ARTIGO, f"ICVF falls (z {', '.join(_en(g[t], 2) for t in ICVF)}) and mean diffusivity rises (z {', '.join(_en(g[t], 2, True) for t in MD)})",
         f"ICVF, z {_en(max(g[t] for t in ICVF), 1)} to {_en(min(g[t] for t in ICVF), 1)}) and raises mean diffusivity (z {_en(min(g[t] for t in MD), 1, True)}, {_en(max(g[t] for t in MD), 1, True)})",
         f"(ICVF z {_en(max(u[t] for t in ICVF), 2)} to {_en(min(u[t] for t in ICVF), 2)}, MD {_en(u[MD[0]], 2, True)}, {_en(u[MD[1]], 2, True)})",
         f"raises sulfatide (z {_en(f['total'], 1, True)}) and has no risk effect (z {_en(f['scjd'], 2)})",
         f"(ICVF z {_en(min(f[t] for t in ICVF), 2, True)} to {_en(max(f[t] for t in ICVF), 2, True)}, MD {_en(f[MD[0]], 2)}, {_en(f[MD[1]], 2)})")
    (a, b), (e, r) = (_faixa(d, "gal3st1", l, "PP.H4_p12_1e-6") for l in ("sulfatideo", "risco"))
    _tem(ARTIGO, f"PP.H4 0.999 both against circulating sulfatide ({a:.3f}–{b:.3f} at p12 = 10⁻⁶) and against risk ({e:.3f}–{r:.3f})")
    (a, b), (e, r) = (_faixa(d, "ugt8", "sulfatideo", h) for h in ("PP.H4", "PP.H1"))
    _tem(ARTIGO, f"(PP.H4 {a:.3f}–{b:.3f}, PP.H1 {e:.2f}–{r:.2f})")
    _tem(ARTIGO, "in the corpus callosum ({:.2f} and {:.2f})".format(*(d[f"fads:{t}"]["sulfatideo"]["PP.H4"] for t in ("GCST90004329", "GCST90004330"))))


def test_findings_das_quatro_linhas(novo):
    l = {k: next(x for x in FINDINGS if x.startswith(k)) for k in (
        "| The same GAL3ST1 signal", "| The white-matter pattern of GAL3ST1 is not confirmed", "| In imaging, the UGT8 locus", "| Both genes of the sulfatide pathway")}
    a, b, c, e = l.values()
    z, d = {k: novo["lideres"][k]["z"] for k in NOMES}, novo["coloc"]
    _tem(a, "PP.H4 ≥ 0.998", "not mediation", "Not blind-checked yet", "z −7.7 to −9.3")
    _tem(b, "failure to confirm, not evidence of a reversal", f"(z {_en(z['fads']['scjd'], 2)})", "PP.H3 0.994", "PP.H4 is {:.2f} and {:.2f}".format(
        *(d[f"fads:{t}"]["sulfatideo"]["PP.H4"] for t in ("GCST90004329", "GCST90004330"))))
    (p, q), (r, s) = (_faixa(d, "ugt8", "sulfatideo", h) for h in ("PP.H4", "PP.H1"))
    _tem(c, "Hypothesis", f"PP.H4 {p:.3f}–{q:.3f} with PP.H1 {r:.2f}–{s:.2f}", "(\\|z\\| 3.55 to 4.39)")
    _tem(e, "PP.H4 {:.3f} and {:.3f}".format(*(novo["eqtl"][f"gal3st1:{t}"]["risco"]["PP.H4"] for t in RI.CELULAS)))


def test_artigo_sem_as_frases_retiradas():
    corpo = ARTIGO.split("## 7. What was pre-specified")[0]
    _tem(ARTIGO, "Colocalization is not mediation", "No one with formal training in statistical genetics has reviewed this work", "it is not human review")
    for frase in ("does not predict", "PP.H4 0.0061", "cannot be checked by allele", "more than one signal in the window", "reading fails"):
        assert frase not in corpo, frase


def test_guia_do_revisor(novo, gal):
    guia, c, m = _corrido(RAIZ / "REVIEW.md"), gal["coloc"], gal["mr"]["r2<0.001"]["todos"]
    t = c["gal3st1:total"]["publicado"]
    img = [novo["coloc"][f"gal3st1:{g}"][l]["PP.H4"] for g in RI.TRACOS for l in ("sulfatideo", "risco")]
    assert len(img) == 12 and {round(x, 3) for x in img} == {0.999}
    _tem(guia, f"(PP.H4 {t['PP.H4']:.3f} with default priors, {t['PP.H4_p12_1e-6']:.3f} with p12 = 10⁻⁶", "six UK Biobank imaging GWAS (PP.H4 0.999)",
         f"({m['beta']:.3f}, SE {m['se']:.3f}, seven instruments)", f"(PP.H4 {c['cerebro:cerebro']['em_desvios_padrao']['PP.H4']:.3f})")
    assert m["n"] == 7


def test_artigo_pleiotropia():
    h4 = [float(r["PP.H4"]) for a in (P / "resultados").glob("coloc_*.tsv") for r in _tsv(a)]
    _tem(ARTIGO, f"no candidate reaches PP.H4 ≥ 0.8 (maximum {max(h4):.2f})")


# ------------------------------------------------------------------ figura, referências e declarações do artigo
def test_figura_regional_sai_dos_recortes():
    """As duas variantes lideram risco, sulfatídeo e ICVF; o lipídio de controle não tem sinal nelas. O PNG citado existe."""
    F = _modulo("sulfatideo_figura", C / "scripts" / "figura_regional.py")
    risco, total, icvf, mono = (d for _, d in F.paineis())
    for d in (risco, total, icvf):
        assert set(sorted(d, key=d.get)[-2:]) == {F.LIDER, F.MISSENSE} and max(d, key=d.get) == F.LIDER
        assert d[F.LIDER] > -np.log10(5e-8)
    assert max(mono.values()) < 3 and mono[F.LIDER] < 0.5
    r2 = F.r2_com_a_lider()
    assert r2[F.MISSENSE] == pytest.approx(0.958 ** 2, abs=0.002) and r2[F.segundo_sinal()] < 0.01
    assert abs(F.segundo_sinal() - F.LIDER) == pytest.approx(236_000, abs=500)
    genes = {g["gene"]: g for g in RI.tabela(C / "dados" / "genes_gal3st1_b37.tsv")}
    assert int(genes["GAL3ST1"]["inicio"]) - F.LIDER == 262
    assert int(genes["GAL3ST1"]["inicio"]) < F.MISSENSE < int(genes["GAL3ST1"]["fim"])
    sem_ld = {p for p in risco if p not in r2}
    legenda, png = re.search(r"!\[(\*\*Figure 1\.\*\*.+?)\]\((\S+)\)", ARTIGO).groups()
    assert "(Figure 1)" in ARTIGO and (RAIZ / "preprint" / "sulfatideo" / png).read_bytes()[:4] == b"\x89PNG"
    assert "two unnamed gene models are omitted" in legenda and f"the {len(sem_ld)} variants absent from that panel are grey" in legenda
    assert all(sem_ld >= {p for p in d if p not in r2} for d in (total, icvf, mono))


def test_precisao_do_estudo_no_cerebro():
    """Seção 2.6 e 3.5: erro-padrão em desvios-padrão e o que ele deixa ver."""
    r = next(x for x in RI.tabela(G / "dados" / "pares_cerebro.tsv.gz") if x["rsid"] == "rs2267161")
    s = next(x for x in RI.tabela(G / "dados" / "pares_gal3st1.tsv.gz") if x["rsid"] == "rs2267161")
    lead = next(x for x in RI.tabela(G / "dados" / "pares_gal3st1.tsv.gz") if x["pos37"] == "30950360")
    assert {lead[f"se_{t}"] for t in ("total", "monohex", "dihex", "trihex")} == {"0.02"} and r["ea"] == s["ea"]
    z, f = float(r["beta_cerebro"]) / float(r["se_cerebro"]), float(r["freq_ea_cerebro"])
    ep = 1 / np.sqrt(2 * f * (1 - f) * (1016 + z * z))
    b, total, especie = z * ep, float(s["beta_total"]), float(s["beta_sm24_1"])
    _tem(ARTIGO, f"standard error at rs2267161 is {ep:.3f}", f"blood sulfatide ({-total:.2f}) would give |z| ≈ {-total / ep:.1f}",
         f"({-especie:.3f}) would give |z| ≈ {-especie / ep:.1f} and be missed",
         f"brain effect is {_en(b, 2)} (95% CI {_en(b - 1.96 * ep, 2)} to {_en(b + 1.96 * ep, 2)})",
         f"({_en(total, 2)} for the same allele)", f"species in blood ({_en(especie, 3)})")


def test_referencias_em_ordem_e_declaracoes_do_pci():
    corpo, refs = ARTIGO.split("## 9. References")
    ordem = []
    for grupo in re.findall(r"\[(\d+(?:,\d+)*(?:, citing \d+)?)\](?!\()", corpo):
        ordem += [int(n) for n in re.findall(r"\d+", grupo) if int(n) not in ordem]
    itens = [int(n) for n in re.findall(r"(?:^| )(\d{1,2})\. (?=[A-Z1])", refs)]
    assert ordem == sorted(ordem) == itens == list(range(1, 26))
    assert refs.count("doi:10.") == 24  # a 23 é a simulação de métodos, ainda sem DOI
    # A correção da seção 3.7: o GWAS público da proteína GAL3ST1 existe, e a camada segue sem teste
    # aqui. Os números são os do registro citado (GWAS Catalog GCST90090264 e Nat Commun 2022), não
    # há como recalculá-los deste repositório; o teste prende a frase e o depósito de [2].
    _tem(corpo, "a serum *GAL3ST1* protein GWAS is public (GCST90090264 [16]",
         "aptamer measurement in 5,353 of 5,368 elderly Icelanders",
         "the deposit of [2] carries no *GAL3ST1* protein result either",
         "Contrary to what versions 1 and 2 of this article said")
    deposito = _tsv(RAIZ / "research" / "comparacao_kucukali_2025" / "dados" / "deposito_loci.tsv")
    assert {r["gene"] for r in deposito if r["tipo"] == "pQTL"} == {"STX6", "PRNP"}
    assert {r["tipo"] for r in deposito if r["gene"] == "GAL3ST1"} == {"eQTL", "cteQTL"}
    _tem(corpo, "## 6. Data, scripts, code, and supplementary information availability", "**Acknowledgements.**", "**Funding.**",
         "**Conflict of interest disclosure.** The author declares that they comply with the PCI rule of having no financial conflicts of interest",
         "**Use of AI.**", "no image was generated by AI")
    siglas = corpo.split("*Abbreviations.*")[1].split("\n\n")[0]
    _tem(siglas, *(f"{s}, " for s in ("eQTL", "FDR", "GWAS", "ICVF", "LD", "MD", "OPCs/COPs", "PSP", "SE", "TBSS", "TWAS")), "PP.H0 to PP.H4, ")


def _pc(v):
    """Porcentagem com uma casa, arredondando 0,5 para cima, como faz o artigo da simulação."""
    return f"{(Decimal(str(v)) * 100).quantize(Decimal('0.1'), rounding=ROUND_HALF_UP)}"


def test_ressalva_de_ld_alto_do_item_7():
    """Item 7 da seção 5: r² refeito dos 503 genomas do painel e as taxas de falsa colocalização
    lidas do resumo da simulação de métodos, não copiadas no texto do teste."""
    ld = RE.dosagens("ld_1000g_eur_gal3st1.tsv.gz")
    g1, g2 = (RE.vetor(ld["22", p]) for p in (RE.LIDER, RE.MISSENSE))
    r2 = np.corrcoef(g1, g2)[0, 1] ** 2
    resumo = _json(RAIZ / "research" / "simulacao_metodos" / "resultados" / "resumo.json")
    abf, susie = resumo["abf_grade"]["criterio1"], resumo["susie"]["criterio1"]["susie_5e6"]
    a8, a95 = (abf["1e5"]["por_faixa"][f] for f in ("0.8", "0.95"))
    b8, b95 = (abf["1e6"]["por_faixa"][f] for f in ("0.8", "0.95"))
    s8, s95 = (susie["por_faixa"][f] for f in ("0.8", "0.95"))
    ancora = next(c for c in resumo["susie"]["celulas"] if c["hip"] == 3 and c["faixa"] == "0.8"
                  and (c["l1"], c["l2"], c["n2"]) == (5.78, 14.43, 4000))
    taxa = {p: {m: ancora[p][m]["p80"]["taxa"] for m in ("abf", "susie")} for p in ("1e5", "5e6")}
    # A célula pior de cada faixa é a que a Tabela 1 publica como máximo.
    for c in (a8, a95, b8, b95, s8, s95):
        assert c["p90_max"] == c["pior"]["p90"]["taxa"] == round(c["pior"]["p90"]["x"] / c["pior"]["p90"]["n"], 4)
    _tem(ARTIGO,
         f"r² = {r2:.2f} between them in the same {len(g1)} European genomes used throughout",
         f"exceeded 0.9 in up to {_pc(a8['p90_max'])}% of the {a8['pior']['p90']['n']:,} regions of a cell at r² near 0.8",
         f"up to {_pc(a95['p90_max'])}% at r² near 0.95 (`coloc.abf`, p12 = 10⁻⁵, worst of {a8['celulas']} cells;",
         f"up to {_pc(b8['p90_max'])}% and {_pc(b95['p90_max'])}% at p12 = 10⁻⁶)",
         f"up to {_pc(s8['p90_max'])}% and {_pc(s95['p90_max'])}% of the {s8['pior']['p90']['n']} regions of a cell with `coloc.susie`",
         f"(p12 = 5 × 10⁻⁶, worst of {s8['celulas']} cells)",
         f"expected z of {ancora['l1']} and {ancora['l2']} spans the signals here",
         f"passed 0.8 in {_pc(taxa['1e5']['abf'])}% of {ancora['n']} regions with `coloc.abf`"
         f" and {_pc(taxa['1e5']['susie'])}% with `coloc.susie`",
         f"({_pc(taxa['5e6']['abf'])}% and {_pc(taxa['5e6']['susie'])}% at p12 = 5 × 10⁻⁶)",
         "it neither estimates nor bounds the error rate at this locus")
    # O prior do texto principal é o da célula citada em primeiro lugar.
    assert "p12 = 10⁻⁵" in ARTIGO.split("per-variant priors")[1].split("Windows")[0]
