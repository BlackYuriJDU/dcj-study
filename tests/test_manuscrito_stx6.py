"""Cada número do manuscrito curto de STX6 × mieloides (preprint/stx6_mieloide/manuscript.md) vem de um
arquivo de resultado versionado. O teste lê o valor no arquivo, formata como no texto e exige o texto no
manuscrito. Se uma análise mudar, o teste falha até o manuscrito ser atualizado."""
import csv
import math
from decimal import ROUND_HALF_UP, Decimal
from pathlib import Path

import pytest

BASE = Path(__file__).resolve().parents[1]
MS = BASE / "preprint" / "stx6_mieloide" / "manuscript.md"
R = BASE / "research" / "onda2_stx6"
N = R / "nota" / "resultados"


def tsv(p):
    linhas = [l for l in Path(p).read_text(encoding="utf-8").splitlines() if l and not l.startswith("#")]
    return list(csv.DictReader(linhas, delimiter="\t"))


def secao(p, titulo, cabecalho):
    """Tabela da seção '## titulo' que começa na linha cujo 1º campo é `cabecalho`."""
    out, dentro = [], False
    for l in Path(p).read_text(encoding="utf-8").splitlines():
        if l.startswith("## "):
            dentro = l.startswith("## " + titulo)
            continue
        if dentro and l.strip():
            out.append(l)
    i = next(k for k, l in enumerate(out) if l.split("\t")[0] == cabecalho)
    fim = next((k for k in range(i + 1, len(out)) if len(out[k].split("\t")) != len(out[i].split("\t"))),
               len(out))
    return list(csv.DictReader(out[i:fim], delimiter="\t"))


def arred(x, nd=2):
    """Arredonda meio para cima pelo valor decimal escrito (0,835 → 0,84), como no texto."""
    return str(Decimal(str(x)).quantize(Decimal(1).scaleb(-nd), rounding=ROUND_HALF_UP))


def menos(x, nd=2):
    """Formata com o sinal de menos tipográfico do texto."""
    return arred(x, nd).replace("-", "−")


@pytest.fixture(scope="module")
def texto():
    return " ".join(MS.read_text(encoding="utf-8").split())  # quebras de linha viram espaço


def linha(rows, campo, contem):
    return next(r for r in rows if contem in r[campo])


def test_grade_lps2h_e_cerebro(texto):
    a = tsv(N / "a_resumo.tsv")
    lps = linha(a, "conjunto", "LPS 2 h")
    faixa = f"{float(lps['PP.H4_min']):.2f}–{float(lps['PP.H4_max']):.2f}"
    assert faixa == "0.82–0.98" and faixa in texto
    assert lps["config_sem_CS"] == "0/24" and lps["classe_plano"] == "robusta"
    cer = [r for r in a if r["estado"] == "cérebro"]
    fc = f"{min(float(r['PP.H4_min']) for r in cer):.2f}–{max(float(r['PP.H4_max']) for r in cer):.2f}"
    assert f"three brain datasets ({fc})" in texto
    naive = [r for r in a if r["estado"] == "naive" and r["PP.H4_max"] != "—"]
    assert max(float(r["PP.H4_max"]) for r in naive) <= 0.10 and "PP.H4 was at most 0.10" in texto
    assert len([r for r in a if r["estado"] == "naive"]) == 8 and "8 resting myeloid" in texto
    ifn = linha(a, "conjunto", "IFNγ 24 h")
    assert f"{float(ifn['PP.H4_min']):.3f}–{float(ifn['PP.H4_max']):.2f}" in texto
    ala = [r for r in a if "Alasoo" in r["conjunto"] and r["estado"] == "estimulado"]
    assert max(float(r["PP.H4_max"]) for r in ala) <= 0.21 and "≤ 0.21" in texto


def test_poder_fairfax(texto):
    c = linha(tsv(N / "c_resumo.tsv"), "conjunto", "LPS 2 h")
    assert c["cenario"] == "S1"
    p = float(c["fracao_H4susie>=0.8"])
    lo, hi = c["IC95_Wilson"].split("–")
    assert f"in {arred(p)} of replicates (95% CI {arred(lo)}–{arred(hi)})" in texto
    assert f"simulated power of {arred(p)}" in texto


def test_z_no_lider_e_interacao(texto):
    d = tsv(N / "d_interacao.tsv")
    lps = linha(d, "contraste", "LPS 2 h")
    ifn = linha(d, "contraste", "IFNγ")
    assert f"z = {menos(float(lps['z_estim']))}" in texto
    assert f"Fairfax LPS 2 h (z = {menos(float(lps['z_int(rho=0)']))})" in texto
    # Discussão: z no líder do GWAS em repouso (Fairfax naive)
    assert f"(Fairfax z = {menos(float(lps['z_naive']))};" in texto
    assert f"Fairfax IFNγ (z = {menos(float(ifn['z_int(rho=0)']))})" in texto
    estim = [float(r["z_estim"]) for r in d]
    assert max(estim) < 0
    assert f"z {menos(max(estim))} to {menos(min(estim))}" in texto
    # Bonferroni exato para 8 testes bilaterais
    z8 = 2.7344
    assert abs(math.erfc(z8 / math.sqrt(2)) * 8 - 0.05) < 1e-3 and "(2.73)" in texto


def test_condicional_5c(texto):
    c = secao(R / "resultado_condicional.tsv", "Parte C:", "versão")
    comum = [r for r in c if r.get("versão") == "comum"]
    lps = next(r for r in comum if "LPS 2 h" in r["comparação"])
    ifn = next(r for r in comum if "IFNγ" in r["comparação"])
    assert f"{float(lps['dif_std']):.2f} SD" in texto and "0.36 SD" in texto
    assert f"p = {float(lps['p_BH']):.3f}" in texto
    assert f"(p = {float(ifn['p']):.2f})" in texto


def test_sonda(texto):
    linhas = (N / "e_sonda.tsv").read_text().splitlines()
    cab = linhas[0].split()
    ini, fim = cab[-1].split(":")[1].split("-")
    assert f"chr1:{int(ini):,}–{int(fim):,}" in texto
    vs = tsv(N / "e_sonda.tsv")
    assert f"contains {len(vs)} known variants" in texto
    mafs = [float(x) for r in vs for x in (r["maf_1000g_eur"], r["maf_1000g_all"]) if x != ""]
    assert max(mafs) < 0.01 and f"{max(mafs):.4f}" in texto


def test_replicacao_kh(texto):
    f = tsv(N / "f_kh.tsv")
    l90 = linha(f, "conjunto", "KH_lps90")
    l6 = linha(f, "conjunto", "KH_lps6h")
    ct = linha(f, "conjunto", "KH_ctrl")
    z90 = float(l90["z_eqtl_lider_GWAS_alelo_risco"])
    p90 = math.erfc(abs(z90) / math.sqrt(2))
    assert f"z = {menos(z90)}, p = {p90:.3f}" in texto
    assert f"It was {menos(float(l6['z_eqtl_lider_GWAS_alelo_risco']))} at 6 h and " \
           f"{menos(float(ct['z_eqtl_lider_GWAS_alelo_risco']))} at rest" in texto
    assert f"chr1:{int(l90['lider_eQTL_b37']):,}" in texto and f"r = {float(l90['r_lideres']):.3f}" in texto
    assert l90["CS_eQTL_topo(tamanho,contem_lider_GWAS)"] == "—" and l90["veredito_plano"] == "sem resposta"
    assert "falhou" in l6["veredito_plano"]
    i = linha(tsv(N / "f_kh_interacao.tsv"), "contraste", "KH_lps90")
    assert f"(z = {menos(float(i['z_int_rho0']))})" in texto
    pw = tsv(N / "f_poder_kh.tsv")[0]
    assert f"power we estimated before reading the data was {float(pw['fracao_H4susie>=0.8']):.2f}" in texto
    assert f"n = 134 was {menos(-float(pw['lambda_lider']))}" in texto
    o = linha(tsv(N / "f_kh_orientacao.tsv"), "conjunto_KH", "KH_ctrl")
    assert f"gave z = {menos(float(o['z_KH_em_180994590']))} against {menos(float(o['z_Fairfax_em_180994590']))}" \
        in texto


def test_diagnostico_alelos(texto):
    linhas = (N / "f_kh_diag_alelos.tsv").read_text().splitlines()
    blocos = [l.split("\t") for l in linhas[1:] if l.split("\t")[1] in ("ALT", "MENOR")]
    alt = [float(b[2]) for b in blocos if b[1] == "ALT"]
    men = [float(b[2]) for b in blocos if b[1] == "MENOR"]
    assert f"from {min(alt):.2f}–{max(alt):.2f} to {min(men):.2f}–{max(men):.2f}" in texto
    # λ citado do LPS 6 h
    assert f"(λ = {men[-1]:.2f})" in texto


def test_achados_da_revisao(texto):
    pw = tsv(N / "f_poder_kh.tsv")[0]
    assert f"in {arred(pw['fracao_sem_CS_eQTL'])} of replicates" in texto
    c = linha(tsv(N / "f_kh_condicional.tsv"), "conjunto", "KH_lps90")
    assert f"stays at {menos(float(c['z_condicional_alelo_risco']))}" in texto
    d = (N / "f_kh_diag_alelos.tsv").read_text()
    quach = next(l for l in d.splitlines() if "QTD000409" in l).split("\t")
    assert f"(Quach, r = {arred(quach[2])} over 267 variants)" in texto
    i = linha(tsv(N / "f_kh_interacao.tsv"), "contraste", "KH_lps90")
    assert f"it is z = {menos(float(i['z_int_padronizado_rho0(pós-plano)']))}" in texto
    bloco = [l for l in d.splitlines() if "bloco_do_lider" in l]
    assert all(float(l.split("\t")[2].split(" vs ")[1]) > float(l.split("\t")[2].split(" vs ")[0]) for l in bloco)
    assert "only the 21 variants" in texto and all("n_bloco=21" in l for l in bloco)
    pan = [l for l in (BASE / "research/onda2_stx6/dados_kh/eqtl_KH_lps90_stx6.tsv").read_text().splitlines()
           if l.split("\t")[3] == "rs11586493"]
    assert arred(pan[0].split("\t")[7]) == "0.57" and "about 0.57" in texto


def test_conferencia_cega_07(texto):
    """Poder da conferência cega do Kim-Hellmuth (verificacao/07) contra o do repositório, como citado na
    declaração de uso de IA."""
    v = BASE / "verificacao" / "07-stx6-kim-hellmuth" / "resultados" / "07_poder_simulacao_n134.csv"
    deles = next(csv.DictReader(v.open(encoding="utf-8")))
    nosso = tsv(N / "f_poder_kh.tsv")[0]
    s_deles, a_deles = arred(deles["poder_susie_H4_0_8"]), arred(deles["poder_abf_H4_0_8"])
    s_nosso = arred(nosso["fracao_H4susie>=0.8"])
    a_nosso = arred(nosso["fracao_H4abf>=0.8"])
    assert "different simulation design" in texto and "separate scenarios, not a match" in texto
    assert f"power {s_deles} vs {s_nosso} for coloc.susie and {a_deles} vs {a_nosso} for coloc.abf" in texto
    # configurações da conferência: principal (sem as ambíguas, SD 1) e com todas as variantes
    res = BASE / "verificacao" / "07-stx6-kim-hellmuth" / "resultados"
    l6 = {r["sem_ambiguas"]: r for r in csv.DictReader((res / "06_susie_coloc_por_condicao.csv").open(encoding="utf-8"))
          if r["condicao"] == "lps6h"}
    princ, todas = l6["TRUE"], l6["FALSE"]
    n_todas_nosso = int(linha(tsv(N / "f_kh.tsv"), "conjunto", "KH_lps6h")["n_var"])
    sdy = [r for r in csv.DictReader((res / "06b_coloc_abf_sensibilidade_sdY.csv").open(encoding="utf-8"))
           if r["condicao"] == "lps6h"]
    assert arred(sdy[0]["H4"]) == arred(princ["abf_H4"])  # o 06b usa o conjunto sem as ambíguas
    assert (f"which the check computed on its {princ['n_var']}-variant set and we on all {n_todas_nosso}"
            in texto)
    assert f"drops the {int(todas['n_var']) - int(princ['n_var'])} variants of uncertain orientation" in texto
    assert (f"6 h it gives λ {arred(princ['lambda'], 3)}, coloc.abf H4 {arred(princ['abf_H4'])} and no eQTL"
            in texto) and princ["n_CS_eqtl"] == "0"
    assert todas["susie_eqtl"].startswith("fallback prior fixo")
    assert f"fixed prior and reported {todas['n_CS_eqtl']} credible sets" in texto
    assert f"with λ {arred(todas['lambda'])} we read neither" in texto
    # a limitação liga a sonda comum à hibridização cruzada, no próprio item das Limitações
    lim = texto.split("Limitations", 1)[1]
    item = next(i for i in lim.split(" - ") if "same probe" in i)
    assert "cross-hybridization" in item and "Quach, LPS 6 h" in item


def test_seguimento_com_o_release_8(texto):
    """§3.7: os números vêm de research/onda3_stx6_r8, e os da grade não são chamados de release 8."""
    r = BASE / "research" / "onda3_stx6_r8" / "resultados"
    s = texto.split("### 3.7", 1)[1].split("## 4.", 1)[0]
    assert "from eQTL Catalogue release 8" not in texto and "`sumstats/` folder, which precedes release 8" in texto
    painel = tsv(r / "painel.tsv")
    fx = {x["condicao"]: x for x in painel if x["estudo"] == "Fairfax"}
    h = {k: fx[k]["coloc_susie(H3,H4,hit_eQTL)"].split(",") for k in ("LPS 2 h", "repouso")}
    assert (f"PP.H4 = {arred(h['LPS 2 h'][1])} after 2 h of LPS (z = {menos(fx['LPS 2 h']['z_risco'])}) "
            f"and PP.H3 = {arred(h['repouso'][0])} at rest") in s
    t1 = linha(tsv(r / "confirmatorios.tsv"), "teste", "T1")
    n = next(x["n"] for x in painel if x["estudo"] == "MacroMap" and x["condicao"] == "LPS 6 h")
    assert f"2025; n = {n})" in s and f"RNA-seq; n = {n})" in texto
    assert (f"(z = {menos(t1['z'])}; {menos(t1['b_SD'])} SD, 95% CI {menos(t1['IC95_inf'])} to {menos(t1['IC95_sup'])}; "
            f"one-sided Holm-corrected p = {float(t1['p_Holm']) * 1e4:.1f} × 10⁻⁴)") in s
    assert f"lower *STX6* (z = {menos(t1['z'])}), but no credible set" in texto and t1["CS_eQTL"] == "nenhum"
    assert f"single-variant PP.H4 was {arred(t1['abf_H4'])}, below" in s
    meio = next(x for x in tsv(r / "poder.tsv") if x["teste"] == "T1" and x["fracao_do_Fairfax"] == "0.5")
    assert f"threshold was {arred(meio['poder_coloc_H4_0.8'])}." in s
    k = {(x["condicao"], x["codificacao_do_repositorio"]): arred(x["correlacao_z"]).replace("-", "−")
         for x in tsv(r / "kh_orientacao.tsv")}
    assert (f"at {k['LPS 90 min', 'alelo menor']} (LPS 90 min) and {k['LPS 6 h', 'alelo menor']} (LPS 6 h) under the coding "
            f"we inferred, against {k['LPS 90 min', 'ALT']} and {k['LPS 6 h', 'ALT']} under the alternative") in s
    assert f"At rest the correlation is {k['repouso', 'alelo menor']}, just below the 0.8" in s
    assert f"documented alleles (n = {next(x['n'] for x in painel if x['estudo'] == 'Kim-Hellmuth')})" in s


def test_verificacao_07_frequencias_da_sonda():
    """Nota do verificacao/README.md: quantas variantes da sonda têm frequência relatada (conferência 07)."""
    v = BASE / "verificacao" / "07-stx6-kim-hellmuth" / "resultados" / "02_variantes_dbSNP_na_sonda.csv"
    rows = list(csv.DictReader(v.open(encoding="utf-8")))
    com = [r for r in rows if r["MAF_global"] or r["max_MAF_europeu"]]
    leia = " ".join((BASE / "verificacao" / "README.md").read_text(encoding="utf-8").split())
    assert f"None of the {len(rows)} has a frequency above 0" in leia
    assert all(float(r["max_MAF_europeu"] or 0) == 0 for r in rows)
    assert f"{ {2: "Two"}[len(com)]} have a reported frequency" in leia
    assert all(r["rsid"] in leia for r in com)
    assert f"the other {len(rows) - len(com)} have none" in leia


def test_segunda_sonda(texto):
    """§3.8 e resumo: cada número da segunda sonda vem de nota/sonda2/resultados (PLANO_G.md)."""
    G = R / "nota" / "sonda2" / "resultados"
    s = texto.split("### 3.8", 1)[1].split("## 4.", 1)[0]
    resumo = texto.split("## Abstract", 1)[1].split("## 1. ", 1)[0]
    a1, a2 = tsv(N / "a_resumo.tsv"), tsv(G / "a_resumo.tsv")
    d1, d2 = tsv(N / "d_interacao.tsv"), tsv(G / "d_interacao.tsv")
    classe = {"robusta": "robust", "sem resposta": "no answer"}

    def frag(r):
        nula = float(r["PP.H4_max"]) < 0.8
        return classe.get(r["classe_plano"]) or ("fragile (null)" if nula else "fragile")
    for nome, q in (("Rest", "QTD000081"), ("LPS 2 h", "QTD000083"), ("IFNγ 24 h", "QTD000082"), ("LPS 24 h", "QTD000084")):
        l = [c.strip().replace("**", "") for c in s.split(f"| {nome} |", 1)[1].split("|")[:4]]
        r1, r2 = linha(a1, "conjunto", q), linha(a2, "conjunto", q)
        col = "z_naive" if nome == "Rest" else "z_estim"
        chave = "LPS 2 h" if nome == "Rest" else nome
        assert l[0] == f"{menos(linha(d1, 'contraste', chave)[col])} / {menos(linha(d2, 'contraste', chave)[col])}"
        assert l[2] == f"{arred(r2['PP.H4_min'])}–{arred(r2['PP.H4_max'])} ({r2['config_sem_CS']})"
        assert l[1].endswith(f"({r1['config_sem_CS']})") and l[3] == f"{frag(r1)} → {frag(r2)}"
    lps = linha(a2, "conjunto", "QTD000083")
    ifn = linha(a2, "conjunto", "QTD000082")
    # regra do PLANO_G: não robusta no LPS 2 h → resumo e conclusão dizem que depende da sonda
    assert lps["classe_plano"] != "robusta" and "the evidence depends on the microarray probe" in resumo
    assert f"PP.H4 {arred(lps['PP.H4_min'])}–{arred(lps['PP.H4_max'])} in 18 settings" in resumo and lps["config_sem_CS"] == "6/24"
    assert ifn["classe_plano"] == "robusta" and f"({arred(ifn['PP.H4_min'])}–{arred(ifn['PP.H4_max'])} in all 24)" in resumo
    g = [r for r in tsv(G / "a_grade.tsv") if "QTD000083" in r["conjunto"]]
    assert {(r["cobertura"], r["pureza_min"]) for r in g if r["PP.H4"] == "—"} == {("0.99", "0.5")}
    assert {r["p12"] for r in g if r["PP.H4"] != "—" and float(r["PP.H4"]) < 0.8} == {"1e-06"}
    assert all(r["lider_GWAS_em_CS_eQTL"] == "sim" for r in g if r["PP.H4"] != "—")
    c = tsv(G / "c_resumo_s1.tsv")
    p, i = linha(c, "conjunto", "QTD000083"), linha(c, "conjunto", "QTD000082")
    lo, hi = p["IC95_Wilson"].split("–")
    assert f"in only {arred(p['fracao_H4susie>=0.8'])} of replicates (95% CI {arred(lo)}–{arred(hi)})" in s
    assert f"(simulated power {arred(p['fracao_H4susie>=0.8'])})" in resumo and f"power was {arred(i['fracao_H4susie>=0.8'])}" in s
    b = linha(tsv(G / "b_condicional.tsv"), "conjunto", "QTD000082")
    assert float(b["r(lider_GWAS,lider_eQTL)"]) == 1 and "(r = 1.000)" in s
    zi = [float(r["z_int(rho=0)"]) for r in d2]
    assert max(map(abs, zi)) < 3 and f"IFNγ, z = {menos(min(zi))}" in s
    com = [r for r in secao(G / "condicional_5c.tsv", "Parte C:", "versão") if r.get("versão") == "comum"]
    cl, ci = (next(r for r in com if k in r["comparação"]) for k in ("LPS 2 h", "IFNγ"))
    assert f"({arred(cl['dif_std'])} SD, Benjamini–Hochberg p = {arred(cl['p_BH'], 3)})" in s and float(cl["p_BH"]) > 0.05
    assert f"({arred(ci['dif_std'])} SD, p = {arred(ci['p_BH'], 3)})" in s and f"({arred(cl['dif_std'])} SD; p = {arred(cl['p_BH'], 3)})" in resumo
    r8 = {(r["estudo"], r["condicao"]): r for r in tsv(G / "r8_painel.tsv")}
    h4 = {k: max(float(x.split(",")[1]) for x in r8["Fairfax", k]["coloc_susie(H3,H4,hit_eQTL)"].split(";")) for k in ("LPS 2 h", "IFNγ 24 h")}
    assert f"was {arred(h4['LPS 2 h'])} after 2 h of LPS and {arred(h4['IFNγ 24 h'])} after IFNγ" in s
    kh = {k: r8["Kim-Hellmuth", k] for k in ("LPS 90 min", "LPS 6 h", "repouso")}
    assert (f"90 min of LPS (z = {menos(kh['LPS 90 min']['z_risco'])}) and after 6 h (z = {menos(kh['LPS 6 h']['z_risco'])}), as the plan "
            f"predicted, and also at rest (z = {menos(kh['repouso']['z_risco'])})") in s
    assert all(r["CS_eQTL(topo,tam,contem_lider)"] == "nenhum" and r["n"] == "96" for r in kh.values()) and "(n = 96)" in s
    pos = [(int(x) for x in (f / "e_sonda.tsv").read_text().splitlines()[0].split(":")[1].split("-")) for f in (N, G)]
    (_, fim1), (ini2, fim2) = map(tuple, pos)
    assert f"{ini2 - fim1 - 1} nucleotides from the main probe (chr1:{ini2:,}–{fim2:,}" in s
    vs = tsv(G / "e_sonda.tsv")
    assert f"Of the {len(vs)} known variants" in s and not any(v["maf_1000g_eur"] or v["maf_1000g_all"] for v in vs)


def test_segunda_sonda_bate_com_o_r():
    linhas = tsv(R / "nota" / "sonda2" / "resultados" / "confere_R.tsv")
    assert len(linhas) == 48 and all(r["PP.H4_R"] == r["PP.H4_py"] and r["n_CS_eQTL_R"] == r["n_CS_eQTL_py"] for r in linhas)


def test_segunda_sonda_recalculada_dos_dados():
    """O coloc.susie padrão do LPS 2 h, refeito a partir de dados_sonda2, bate com a grade. O GWAS da janela vem de um recorte
    versionado (o arquivo inteiro não está no CI); os arquivos da sonda conferem com a proveniência."""
    import gzip
    import hashlib
    import sys
    sys.path.insert(0, str(R / "nota"))
    import comum as K
    pasta = R / "dados_sonda2"
    for modo, n in (("r7", 4), ("r8", 8)):
        prov = tsv(pasta / f"proveniencia_{modo}.tsv")
        assert len(prov) == n
        for p in prov:
            dados = (pasta / p["arquivo"]).read_bytes()
            assert p["sonda"] == "ILMN_1777915" and hashlib.sha256(dados).hexdigest() == p["sha256"]
            assert len(dados.decode().splitlines()) == int(p["linhas"])
    with gzip.open(BASE / "research" / "sulfatideo_gal3st1" / "dados" / "pares_stx6.tsv.gz", "rt") as f:
        ini, fim = K.REGIAO_B37
        gw = [{"pos": int(r["pos37"]), "efeito": r["ea"], "outro": r["oa"], "beta": float(r["beta_scjd"]), "se": float(r["se_scjd"]),
               "eaf": 0.5, "p": 1.0} for r in csv.DictReader(f, delimiter="\t") if ini <= int(r["pos37"]) <= fim]
    antes = K.DIRS, K._GW
    K.DIRS, K._GW = [pasta], K.H.indexar_gwas(gw)
    try:
        d = K.carregar("QTD000083")
        f1, f2 = (K.S.run_susie(z, d["R"], n) for z, n in ((d["z1"], K.N_GWAS), (d["z2"], d["n"])))
        r = max(K.S.coloc_susie(f1, f2, 1e-4, 1e-4, 5e-6), key=lambda x: x["pp"][4])
    finally:
        K.DIRS, K._GW = antes
    g = next(x for x in tsv(R / "nota" / "sonda2" / "resultados" / "a_grade.tsv") if "QTD000083" in x["conjunto"]
             and (x["L"], x["cobertura"], x["pureza_min"], x["p12"]) == ("10", "0.95", "0.5", "5e-06"))
    assert len(d["chaves"]) == int(g["n_var"]) == 359
    assert f"{r['pp'][4]:.3f}" == g["PP.H4"] and f"{r['pp'][3]:.3f}" == g["PP.H3"]
    i = d["i_lider"]
    assert abs(d["z2"][i]) == pytest.approx(4.27, abs=0.005) and d["z1"][i] * d["z2"][i] < 0
