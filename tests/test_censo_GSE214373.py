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
    assert len(linhas) == 5
    assert not any("214374" in r["arquivo"] for r in linhas)   # Emenda 1 revertida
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
    assert p["tost_passou"] is False and p["tost_p"] > 0.05          # o TOST não passou nos dados
    assert p["mde_menor_que_delta"] is False                         # e tem pouco poder (MDE > Δ)
    assert "tost_atingivel" not in p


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
        esperados.append(f"| {r['n_genes']} ({r['n_up']}/{r['n_down']}) |")
    f = out["familia"]
    esperados.append(f"endossomo {f['endossomo']['n_genes']} ({f['endossomo']['n_up']} up, {f['endossomo']['n_down']} down); "
                     f"lisossomo {f['lisossomo']['n_genes']} ({f['lisossomo']['n_up']} up, {f['lisossomo']['n_down']} down); "
                     f"exossomo extracelular {f['exossomo_extracelular']['n_genes']} "
                     f"({f['exossomo_extracelular']['n_up']} up, {f['exossomo_extracelular']['n_down']} down)")
    esperados.append(f"IC de {fmt(s1['ic_inf'], 2)} a {fmt(s1['ic_sup'], 2)}")
    esperados.append(f"IC de {fmt(p['ic_inf'], 2)} a {fmt(p['ic_sup'], 2)}")
    esperados.append(f"o TOST dá p = {fmt(p['tost_p'], 3)}")
    sc = out["escores"]
    sCJD = sorted((k for k in sc if k.startswith("5")), key=lambda k: -sc[k])
    esperados.append("sCJD " + "; ".join(f"{k} {fmt(sc[k], 3)}" for k in sCJD) + ".")
    ctl = [v for k, v in sc.items() if not k.startswith("5")]
    esperados.append(f"Controles: de {fmt(min(ctl), 3)} a {fmt(max(ctl), 3)}.")
    faltam = [e for e in esperados if e not in relatorio]
    assert not faltam, faltam


def test_emenda1_revertida(recalculo, relatorio):
    """Decisão do mantenedor (2026-12-15): nenhum arquivo de GSE214374 neste PR; sensibilidade 3 = grupo + sexo."""
    out, _, _, _ = recalculo
    assert not (BASE / "dados" / "GSE214374_sample_manifest.csv.gz").exists()
    assert sorted(out["sensibilidades"]) == ["s1_so_up", "s2_ponderado", "s3_ajuste_sexo"]
    assert out["sensibilidades"]["s3_ajuste_sexo"]["covariaveis"] == ["sexo (GEO)"]
    assert "covariaveis_manifesto" not in out
    assert "## Emenda 1 (2026-12-15) — revertida por decisão do mantenedor" in relatorio
    assert "**O mantenedor decidiu reverter (2026-12-15).**" in relatorio
    # CI-1: a frase errada da primeira versão está corrigida e registrada
    assert 'A primeira versão deste relatório dizia "não existem por amostra no GEO", o que estava errado' in relatorio
    assert "- Idade, intervalo post-mortem (PMI), RIN e lote **não** existem por amostra nesta série." in relatorio
    assert "Idade e PMI não ajustados" in relatorio and "70,4 anos nos sCJD e de 83,7 nos controles" in relatorio
    textos = {"RELATORIO.md": relatorio,
              "ACHADOS.md": (BASE / "ACHADOS.md").read_text(encoding="utf-8"),
              "ATLAS.tsv": (BASE / "ATLAS.tsv").read_text(encoding="utf-8")}
    for nome, texto in textos.items():
        for proibido in ("+0,964", "2,099", "0,0876", "67–77", "69–103", "96–240", "26–168",
                         "71,6", "83,3", "120 h", "57 h", "codon129", "códon 129"):
            assert proibido not in texto, (nome, proibido)


def test_componentes_por_doador(recalculo, relatorio):
    out, _, amostras, _ = recalculo
    c = out["componentes_por_doador"]
    s = out["escores"]
    for a in amostras:
        k = a["coluna"]
        assert s[k] == pytest.approx(c[k]["media_z_up"] - c[k]["media_z_down"], abs=1e-12)
    up_s = [v["media_z_up"] for k, v in c.items() if k.startswith("5") and k != "56093"]
    up_c = [v["media_z_up"] for k, v in c.items() if not k.startswith("5")]
    assert min(c, key=lambda k: c[k]["media_z_up"]) == "56093"
    assert f"(componente up = {fmt(c['56093']['media_z_up'], 3)})" in relatorio
    assert (f"vai de {fmt(min(up_s), 3)} a {fmt(max(up_s), 3)}, e nos controles de "
            f"{fmt(min(up_c), 3)} a {fmt(max(up_c), 3)}") in relatorio


def test_mde_sensibilidade3_segunda_rota(recalculo, relatorio):
    """MDE do coeficiente do grupo no MQO (revisão do CodeRabbit, PR 44), por outra rota:
    TTestPower do statsmodels com nobs = gl + 1 tem o mesmo gl e ncp = e·sqrt(nobs)."""
    from statsmodels.stats.power import TTestPower
    out, _, amostras, _ = recalculo
    r = out["sensibilidades"]["s3_ajuste_sexo"]
    X = np.column_stack([np.ones(len(amostras)),
                         [a["condition"] == "sCJD" for a in amostras],
                         [a["sex"] == "M" for a in amostras]]).astype(float)
    gl = X.shape[0] - X.shape[1]
    assert gl == r["gl"] == 11
    c = np.linalg.inv(X.T @ X)[1, 1]
    e = TTestPower().solve_power(effect_size=None, nobs=gl + 1, alpha=0.05, power=0.80, alternative="two-sided")
    assert r["mde_dp_residual"] == pytest.approx(e * np.sqrt(gl + 1) * np.sqrt(c), rel=1e-5)
    assert r["mde_dp_residual"] > out["mde_dp"]        # o ajuste por sexo custa poder neste desenho
    assert r["mde_escala"] == pytest.approx(r["mde_dp_residual"] * r["dp_residual"], rel=1e-12)
    assert (f"é {fmt(r['mde_dp_residual'], 3)} DP residual (t não central; esse valor depende só do desenho). "
            f"Em unidades de escore, com o DP residual estimado do modelo ({fmt(r['dp_residual'], 3)}), "
            f"dá {fmt(r['mde_escala'], 3)}.") in relatorio
    assert "**não passou**: o TOST dá p = " in relatorio
    assert "não é atingível" not in relatorio and "inalcançável" not in relatorio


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
    assert all(r["age"] == "NA" for r in linhas)                  # idade fora do escopo (Emenda 1 revertida)


def test_d1_desenho_texto_vs_amostras(recalculo, relatorio):
    out, _, amostras, _ = recalculo
    texto = " ".join(out["desenho_serie"])
    assert "We selected 10 individuals" in texto and "(N = 10)" in texto
    assert "mean age for sCJD = 70.4 years" in texto and "mean age for controls = 83.7 years" in texto
    sexo = {(a["condition"], a["sex"]) for a in amostras}
    cont = {k: sum((a["condition"], a["sex"]) == k for a in amostras) for k in sexo}
    assert cont == {("sCJD", "M"): 1, ("sCJD", "F"): 4, ("control", "M"): 5, ("control", "F"): 4}
    assert "Sexo (GEO): sCJD 1 M / 4 F; controles 5 M / 4 F." in relatorio
    assert "(male = 4 sCJD and 5 controls; female = 6 sCJD and 5 controls)" in texto
    assert "biopsy samples from sCJD patients" in texto and "(N = 3)" in texto
    achados = (BASE / "ACHADOS.md").read_text(encoding="utf-8")
    assert "(M 4 sCJD / 5 controles; F 6 / 5), com idades médias de 70,4 e 83,7 anos, mais 3 + 3 biópsias" in achados
    assert "**5 sCJD (1 M / 4 F) + 9 controles (5 M / 4 F)**" in achados


def test_d1_complexidade_biblioteca(recalculo, relatorio):
    out, _, _, _ = recalculo
    c = out["qc"]["complexidade"]
    assert out["qc"]["genes_detectados_mediana"] == {"sCJD": 34201.0, "controle": 42489.0}
    assert c["56093"]["frac_top3"] == pytest.approx(0.6226, abs=1e-4)
    assert c["56093"]["bruto_sobre_deseq2"] < 0.06
    assert min(v["bruto_sobre_deseq2"] for k, v in c.items() if k != "56093") > 0.5
    corr = out["qc"]["corr_mediana_por_doador"]
    assert min(corr, key=corr.get) == "53846"
    # números impressos no ACHADOS.md (segunda revisão independente, achado N9)
    achados = (BASE / "ACHADOS.md").read_text(encoding="utf-8")
    det = {k: v["genes_detectados"] for k, v in c.items()}
    sc = [v for k, v in det.items() if k.startswith("5")]
    ct = [v for k, v in det.items() if not k.startswith("5")]
    br = lambda n: f"{n:,}".replace(",", ".")
    r56 = c["56093"]["bruto_sobre_deseq2"]
    outros_top3 = [v["frac_top3"] for k, v in c.items() if k != "56093"]
    outros_fator = [v["bruto_sobre_deseq2"] for k, v in c.items() if k != "56093"]
    outros_corr = [v for k, v in corr.items() if k != "53846"]
    for trecho in (f"sCJD {br(min(sc))}–{br(max(sc))}", f"controles {br(min(ct))}–{br(max(ct))}",
                   f"tem {fmt(100 * c['56093']['frac_top3'], 1)}% das contagens em 3 loci",
                   "(" + ", ".join(c["56093"]["top3_ids"]) + ";",
                   f"nos demais, {round(100 * min(outros_top3))}–{round(100 * max(outros_top3))}%",
                   f"é {fmt(r56, 3)}, contra {fmt(min(outros_fator), 2)}–{fmt(max(outros_fator), 2)}",
                   f"({fmt(corr['53846'], 3)}; nos outros, {fmt(min(outros_corr), 2)}–{fmt(max(outros_corr), 2)})",
                   f"cerca de {round(min(outros_fator) / r56)} a {round(max(outros_fator) / r56)} vezes"):
        assert trecho in achados, trecho
    esc = out["escores"]
    assert max(esc, key=esc.get) == "53846"
    assert f"É também o maior escore da assinatura ({fmt(esc['53846'], 3)})" in achados
    md = out["qc"]["genes_detectados_mediana"]
    for trecho in (f"mediana de {br(int(md['sCJD']))} contra {br(int(md['controle']))}",
                   f"56093 tem {round(100 * c['56093']['frac_top3'])}% das contagens em 3 loci",
                   f"DESeq2 de {fmt(r56, 3)}, contra {fmt(min(outros_fator), 2)}–{fmt(max(outros_fator), 2)}",
                   f"correlação mediana com os demais doadores ({fmt(corr['53846'], 3)})"):
        assert trecho in relatorio, trecho


def test_d1_ids_sao_genes():
    with gzip.open(BASE / "dados" / "GSE214373_raw_counts.csv.gz", "rt") as fh:
        next(fh)
        ids = [l.split(",", 1)[0].strip('"') for l in fh]
    assert len(ids) == 61906
    assert f"As {len(ids):,} linhas".replace(",", ".") in (BASE / "ACHADOS.md").read_text(encoding="utf-8")
    assert all(i.startswith("ENSG") for i in ids)
