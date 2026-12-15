"""Censo PR 2 — GSE214373: recalcula o primário a partir dos arquivos versionados,
confere o texto do relatório e os sha256 do plano e da assinatura congelada.

A análise usa scipy/statsmodels (versões de requirements.txt). Welch, MDE e permutação
são conferidos por uma segunda implementação (numpy + biblioteca padrão), o
estat.py do PR 1, lido sem alteração.
"""
import csv
import gzip
import hashlib
import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest

RAIZ = Path(__file__).resolve().parents[1]
CENSO = RAIZ / "research" / "censo"
BASE = CENSO / "GSE214373"

SHA_PLANO = "c843ceeecba4d6f2a71663d57cb1509a9f026add6700185d22ae577eb5d5fd16"
SHA_ASSINATURA = "bb76a1918c78a80ecf5d9c7b7c19ffdec6cbc0841a426aae3e6d718fb5105104"


def _carrega(caminho, nome):
    spec = importlib.util.spec_from_file_location(nome, caminho)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


analise = _carrega(BASE / "scripts" / "analise.py", "censo_gse214373_analise")
estat1 = _carrega(CENSO / "GSE124571" / "scripts" / "estat.py", "censo_gse124571_estat_rota2")


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def fmt(v, nd):
    return f"{v:.{nd}f}".replace(".", ",").replace("-", "−")


@pytest.fixture(scope="module")
def recalculo():
    return analise.analisa()


@pytest.fixture(scope="module")
def relatorio():
    return (BASE / "RELATORIO.md").read_text(encoding="utf-8")


def test_plano_e_assinatura_sha256():
    assert sha(CENSO / "planos" / "GSE214373.md") == SHA_PLANO
    assert SHA_PLANO in (CENSO / "PLANO.md").read_text(encoding="utf-8")
    assert sha(CENSO / "GSE124571" / "resultados" / "assinatura_congelada.tsv") == SHA_ASSINATURA
    assert sha(CENSO / "GSE124571" / "assinatura_trafego_vesicular.tsv") == SHA_ASSINATURA
    assert analise.SHA_PLANO == SHA_PLANO and analise.SHA_ASSINATURA == SHA_ASSINATURA


def test_dados_versionados_conferem_com_manifesto():
    with open(BASE / "dados" / "MANIFESTO.tsv", newline="") as fh:
        linhas = list(csv.DictReader(fh, delimiter="\t"))
    assert len(linhas) == 6
    for r in linhas:
        p = BASE / "dados" / r["arquivo"]
        assert r["versionado"] == "sim"
        assert p.stat().st_size == int(r["bytes"]) <= 10 * 1024 * 1024
        assert sha(p) == r["sha256"], r["arquivo"]


def test_resultados_versionados_iguais_ao_recalculo(recalculo):
    out, _, _, _ = recalculo
    salvo = json.loads((BASE / "resultados" / "resultados.json").read_text(encoding="utf-8"))
    for k in ("diff", "ic_inf", "ic_sup", "p", "p_perm", "d"):
        assert salvo["primario"][k] == pytest.approx(out["primario"][k], abs=1e-12)
    assert salvo["escores"] == pytest.approx(out["escores"], abs=1e-12)


def test_desenho_e_unidade(recalculo):
    out, _, amostras, _ = recalculo
    assert (out["n_sCJD"], out["n_controle"]) == (5, 9)
    assert len({a["coluna"] for a in amostras}) == 14          # doadores distintos
    assert out["miniml"]["n_sample"] == 14
    assert out["qc"]["sexo_discordantes"] == []
    assert out["qc"]["mesma_ordem_csv_e_gsm"] is False          # vínculo por nome, não posição


def test_primario_recalculado(recalculo):
    out, _, _, usados = recalculo
    p = out["primario"]
    assert out["n_assinatura"] == 111 and out["n_usados"] == 110 == len(usados)
    assert (out["n_up_usados"], out["n_down_usados"]) == (93, 17)
    assert out["ausentes"] == ["FLJ20489"]
    assert len(out["via_sinonimo"]) == 10
    assert p["diff"] == pytest.approx(0.857, abs=5e-4)
    assert p["ic_inf"] < 0 < p["ic_sup"]
    assert p["validado"] is False                     # regra de decisão do plano
    assert p["n_perm"] == 2002
    assert out["mde_dp"] == pytest.approx(1.70, abs=0.01)   # plano: ~1,7 DP
    assert p["tost_atingivel"] is False and p["tost_p"] > 0.05


def test_segunda_rota_estatistica(recalculo):
    out, _, amostras, _ = recalculo
    s = np.array([out["escores"][a["coluna"]] for a in amostras])
    g = np.array([a["condition"] == "sCJD" for a in amostras])
    w = estat1.welch(s[g], s[~g])
    p = out["primario"]
    for k in ("diff", "ic_inf", "ic_sup", "p"):
        assert w[k] == pytest.approx(p[k], abs=1e-6), k
    assert estat1.permutacao_exata(s[g], s[~g])[0] == pytest.approx(p["p_perm"], abs=1e-12)
    assert estat1.mde_t_ind(5, 9) == pytest.approx(out["mde_dp"], abs=1e-3)
    assert estat1.bh([out["familia"][t]["p"] for t in analise.TERMOS]) == pytest.approx(
        [out["familia"][t]["q"] for t in analise.TERMOS], abs=1e-12)


def test_relatorio_traz_os_numeros_recalculados(recalculo, relatorio):
    out, _, _, _ = recalculo
    p = out["primario"]
    esperados = [
        f"+{fmt(p['diff'], 3)} (d = {fmt(p['d'], 2)})",
        f"[{fmt(p['ic_inf'], 3)}; {fmt(p['ic_sup'], 3)}]",
        f"p = {fmt(p['p'], 4)} (Welch)", f"p = {fmt(p['p_perm'], 4)} (permutação exata)",
        f"MDE = {fmt(out['mde_dp'], 3)} DP", f"TOST dá p = {fmt(p['tost_p'], 3)}",
        "**Usados: 110 (93 up, 17 down).**",
    ]
    for t in analise.TERMOS:
        r = out["familia"][t]
        esperados.append(f"[{fmt(r['ic_inf'], 3)}; {fmt(r['ic_sup'], 3)}] | {fmt(r['p'], 4)} | {fmt(r['q'], 4)}")
    sens = out["sensibilidades"]
    esperados += [
        f"Δ = **{fmt(sens['s1_so_up']['diff'], 3)}**",
        f"Δ = +{fmt(sens['s2_ponderado']['diff'], 3)}; IC 95% [{fmt(sens['s2_ponderado']['ic_inf'], 3)}; "
        f"{fmt(sens['s2_ponderado']['ic_sup'], 3)}]",
        f"+{fmt(sens['s3_ajuste_sexo']['coef'], 3)}, com IC 95% [{fmt(sens['s3_ajuste_sexo']['ic_inf'], 3)}; "
        f"{fmt(sens['s3_ajuste_sexo']['ic_sup'], 3)}]",
        f"r = {fmt(out['qc']['escore_deseq2_corr_pearson'], 3)}",
        f"genes down fica {fmt(sens['s1_so_up']['diff'] - p['diff'], 3).lstrip('−')} menor em sCJD",
    ]
    faltam = [e for e in esperados if e not in relatorio]
    assert not faltam, faltam
    assert "**Rótulo: `extensao`, validação externa conforme o plano**" in relatorio
    assert "Este relatório não afirma que a assinatura se replica." in relatorio
    assert "**Não atendida.**" in relatorio


def test_relatorio_numeros_secundarios(recalculo, relatorio):
    """Números impressos que a primeira versão do teste não conferia (revisão independente, achado 6)."""
    out, _, _, _ = recalculo
    p, sens, qc = out["primario"], out["sensibilidades"], out["qc"]
    s1, s2, s3 = sens["s1_so_up"], sens["s2_ponderado"], sens["s3_ajuste_sexo"]
    esperados = [
        f"t = {fmt(p['t'], 3)}; gl = {fmt(p['gl'], 2)}",
        f"DP combinado = {fmt(p['sd_combinado'], 3)}",
        f"({fmt(p['mde_escala'], 3)} em unidades de escore)",
        f"IC 95% [{fmt(s1['ic_inf'], 3)}; {fmt(s1['ic_sup'], 3)}]; p = {fmt(s1['p'], 4)}",
        f"p = {fmt(s2['p'], 4)}; d = {fmt(s2['d'], 2)}",
        f"e p = {fmt(s3['p'], 4)}",
        f"{qc['n_genes_correlacao']:,} genes com CPM ≥ 1".replace(",", "."),
        f"é {fmt(qc['corr_max'], 3)} ({qc['corr_max_par'][0]} × {qc['corr_max_par'][1]})",
        f"mediana de {fmt(qc['corr_mediana'], 3)}",
        f"dá d = {fmt(qc['escore_deseq2_d'], 2)}",
        f"p = {fmt(p['p_perm_t_welch_descritivo'], 4)} (calculado na revisão; só descritivo)",
    ]
    for t in analise.TERMOS:
        r = out["familia"][t]
        esperados.append(f"| +{fmt(r['diff'], 3)} | [{fmt(r['ic_inf'], 3)}")
    sc = out["escores"]
    sCJD = sorted((k for k in sc if k.startswith("5")), key=lambda k: -sc[k])
    esperados.append("sCJD " + "; ".join(f"{k} {fmt(sc[k], 3)}" for k in sCJD) + ".")
    ctl = [v for k, v in sc.items() if not k.startswith("5")]
    esperados.append(f"Controles: de {fmt(min(ctl), 3)} a {fmt(max(ctl), 3)}.")
    faltam = [e for e in esperados if e not in relatorio]
    assert not faltam, faltam


def test_emenda1_covariaveis_do_manifesto(recalculo, relatorio):
    out, _, _, _ = recalculo
    cv = out["covariaveis_manifesto"]
    assert cv["doadores_no_manifesto"] == 14 and cv["grupo_concorda"] and cv["sexo_concorda"]
    assert (cv["sCJD"]["idade_min"], cv["sCJD"]["idade_max"]) == (67, 77)
    assert (cv["controle"]["idade_min"], cv["controle"]["idade_max"]) == (69, 103)
    assert (cv["sCJD"]["pmi_h_min"], cv["sCJD"]["pmi_h_max"]) == (96, 240)
    assert (cv["controle"]["pmi_h_min"], cv["controle"]["pmi_h_max"]) == (26, 168)
    assert cv["sCJD"]["codon129"] == ["MM"]
    r = out["sensibilidades"]["s3_ajuste_sexo_idade"]
    assert r["gl"] == 10
    assert f"+{fmt(r['coef'], 3)}, com IC 95% [{fmt(r['ic_inf'], 3)}; {fmt(r['ic_sup'], 3)}] e p = {fmt(r['p'], 4)}" in relatorio
    # a emenda foi commitada antes do cálculo: o texto declara a ordem
    assert "## Emenda 1 (2026-12-15), commitada antes de calcular o resultado afetado" in relatorio
    assert "**Declarado antes do cálculo.**" in relatorio
    # segunda rota da regressão: statsmodels OLS
    import statsmodels.api as sm
    sc = out["escores"]
    man = analise.le_manifesto_214374()
    _, _, amostras, _ = recalculo
    y = np.array([sc[a["coluna"]] for a in amostras])
    X = sm.add_constant(np.column_stack([[a["condition"] == "sCJD" for a in amostras],
                                         [a["sex"] == "M" for a in amostras],
                                         [float(man[a["coluna"]]["Age"]) for a in amostras]]).astype(float))
    f = sm.OLS(y, X).fit()
    assert f.params[1] == pytest.approx(r["coef"], abs=1e-10)
    assert f.pvalues[1] == pytest.approx(r["p"], abs=1e-10)
    assert f.conf_int()[1] == pytest.approx([r["ic_inf"], r["ic_sup"]], abs=1e-10)


def test_d1_manifesto_214374_explica_o_desenho():
    with gzip.open(BASE / "dados" / "GSE214374_sample_manifest.csv.gz", "rt", encoding="utf-8-sig") as fh:
        linhas = list(csv.DictReader(fh))
    cont = {}
    for r in linhas:
        cont[(r["Experimental group"], r["Sex"])] = cont.get((r["Experimental group"], r["Sex"]), 0) + 1
    assert len(linhas) == 26
    assert cont[("Post-mortem sCJD", "M")] == 4 and cont[("Post-mortem sCJD", "F")] == 6
    assert cont[("Post-mortem control", "M")] == 5 and cont[("Post-mortem control", "F")] == 5
    assert sum(v for (g, _), v in cont.items() if g.startswith("Biopsy")) == 6


def test_relatorio_limites_e_linguagem(relatorio):
    for trecho in ("**Assinatura derivada de uma única série**",
                   "**90 dos 111 genes vêm do termo GO \"exossomo extracelular\"**",
                   "**Tecido e plataforma diferentes:**", "## O que reproduz", "## O que não reproduz",
                   "## O que não dá para avaliar", "nunca \"nulo forte\"",
                   "**Nada aqui é causal, mecanístico ou clínico.**"):
        assert trecho in relatorio, trecho
    baixo = relatorio.lower()
    for termo in ("causa ", "medeia", "mediado por", "assinatura foi validada", "replica a assinatura",
                  "biomarcador", "replicação em dado independente"):
        assert termo not in baixo, termo


def test_atlas_por_amostra(recalculo):
    with open(BASE / "ATLAS.tsv", newline="") as fh:
        linhas = list(csv.DictReader(fh, delimiter="\t"))
    with open(CENSO / "ATLAS_METADADOS.tsv", newline="") as fh:
        assert list(linhas[0].keys()) == next(csv.reader(fh, delimiter="\t"))
    assert len(linhas) == 14
    assert sum(r["condition"] == "sCJD" for r in linhas) == 5
    assert all(r["donor_id"] == r["independence_group"] for r in linhas)
    assert {r["sex"] for r in linhas} == {"M", "F"}
    assert all(r["age"].isdigit() for r in linhas)                # idade do manifesto (Emenda 1)


def test_d1_desenho_texto_vs_amostras(recalculo):
    out, _, amostras, _ = recalculo
    texto = " ".join(out["desenho_serie"])
    assert "We selected 10 individuals" in texto and "(N = 10)" in texto
    sexo = {(a["condition"], a["sex"]) for a in amostras}
    cont = {k: sum((a["condition"], a["sex"]) == k for a in amostras) for k in sexo}
    assert cont == {("sCJD", "M"): 1, ("sCJD", "F"): 4, ("control", "M"): 5, ("control", "F"): 4}


def test_d1_complexidade_biblioteca(recalculo):
    out, _, _, _ = recalculo
    c = out["qc"]["complexidade"]
    assert out["qc"]["genes_detectados_mediana"] == {"sCJD": 34201.0, "controle": 42489.0}
    assert c["56093"]["frac_top3"] == pytest.approx(0.6226, abs=1e-4)
    assert c["56093"]["bruto_sobre_deseq2"] < 0.06
    assert min(v["bruto_sobre_deseq2"] for k, v in c.items() if k != "56093") > 0.5
    corr = out["qc"]["corr_mediana_por_doador"]
    assert min(corr, key=corr.get) == "53846"


def test_d1_ids_sao_genes():
    with gzip.open(BASE / "dados" / "GSE214373_raw_counts.csv.gz", "rt") as fh:
        next(fh)
        ids = [l.split(",", 1)[0].strip('"') for l in fh]
    assert len(ids) == 61906
    assert all(i.startswith("ENSG") for i in ids)
