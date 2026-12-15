# -*- coding: utf-8 -*-
"""Censo, Trilho B, exploração 1 (research/censo/expl_componentes): recalcula tudo.

O script de análise roda de novo sobre os arquivos versionados. O teste exige o mesmo
resultados.json, as regras de leitura do plano e os números escritos no RELATORIO.md
e no ACHADOS.md, cada um no seu contexto.
"""
import hashlib
import importlib.util
import json
import math
import re
from pathlib import Path

import numpy as np
import pytest

RAIZ = Path(__file__).resolve().parents[1]
BASE = RAIZ / "research" / "censo" / "expl_componentes"
SCRIPT = BASE / "scripts" / "analise.py"
RES = BASE / "resultados" / "resultados.json"
PLANO_SHA = "5d0fb1c85f21bbabe621baff24b51954d7e3c0774cc66d34a7d721d08c6c6c8c"


def fmt(v, nd, sinal=False):
    s = f"{v:+.{nd}f}" if sinal else f"{v:.{nd}f}"
    return s.replace("-", "−").replace(".", ",")


def ic(d, nd=3):
    return f"[{fmt(d['ic_inf'], nd)}; {fmt(d['ic_sup'], nd)}]"


@pytest.fixture(scope="module")
def mod():
    spec = importlib.util.spec_from_file_location("censo_expl1_teste", SCRIPT)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


@pytest.fixture(scope="module")
def r(mod):
    return mod.analisa()


@pytest.fixture(scope="module")
def rel():
    return (BASE / "RELATORIO.md").read_text(encoding="utf-8")


@pytest.fixture(scope="module")
def ach():
    return (BASE / "ACHADOS.md").read_text(encoding="utf-8")


def linha(txt, inicio):
    ls = [l for l in txt.splitlines() if l.startswith(inicio)]
    assert len(ls) == 1, f"esperada uma linha começando por {inicio!r}, achei {len(ls)}"
    return ls[0]


def _iguais(a, b, caminho=""):
    if isinstance(a, dict):
        assert set(a) == set(b), caminho
        for k in a:
            _iguais(a[k], b[k], f"{caminho}.{k}")
    elif isinstance(a, list):
        assert len(a) == len(b), caminho
        for i, (x, y) in enumerate(zip(a, b)):
            _iguais(x, y, f"{caminho}[{i}]")
    elif isinstance(a, float):
        assert math.isclose(a, b, rel_tol=1e-9, abs_tol=1e-12), caminho
    else:
        assert a == b, caminho


def test_plano_congelado():
    assert hashlib.sha256((BASE / "PLANO.md").read_bytes()).hexdigest() == PLANO_SHA


def test_resultados_recalculados(r):
    _iguais(r, json.loads(RES.read_text(encoding="utf-8")))
    assert r["plano_sha256"] == PLANO_SHA


def test_reproducao_dos_prs_2_e_3b_e_parada(mod):
    """A parada do plano dispara se um componente não bater com o resultados.json."""
    pr3b = mod._carrega("censo_expl1_teste_pr3b", mod.SCRIPT_S)
    pr2 = pr3b.pr2
    c = mod.conjunto_s(pr3b)
    comp = mod.componentes(pr2, c, pr2.le_gene_info(), pr2.le_assinatura())
    res = json.loads(mod.RES_S.read_text(encoding="utf-8"))
    mod.confere_reproducao(c, comp, res)
    comp["down"] = comp["down"].copy()
    comp["down"][0] += 1e-6
    with pytest.raises(mod.Parada):
        mod.confere_reproducao(c, comp, res)


def test_emenda_a_mqo_igual_ao_do_pr2(mod):
    """mqo_grupo tem as mesmas fórmulas de ols_grupo, no desenho em que este rodou no PR 3b
    (S2: escore ~ grupo + sexo + idade, 10 × 10 post-mortem)."""
    pr3b = mod._carrega("censo_expl1_teste_pr3b_2", mod.SCRIPT_S)
    man = pr3b.le_manifesto()
    res = json.loads(mod.RES_S.read_text(encoding="utf-8"))
    pm = res["doadores_post_mortem"]
    y = np.array([res["escores"][d] for d in pm])
    g = np.array([man[d]["sCJD"] for d in pm], float)
    covs = [np.array([man[d]["sexo"] == "M" for d in pm], float),
            np.array([man[d]["idade"] for d in pm], float)]
    a = pr3b.pr2.ols_grupo(y, g, covs)
    b = mod.mqo_grupo(y, g, covs)
    for k in ("coef", "ic_inf", "ic_sup", "p", "gl"):
        assert math.isclose(a[k], b[k], rel_tol=1e-12), k
    assert math.isclose(b["coef"], res["sensibilidades"]["s2_ajuste_sexo_idade"]["coef"], rel_tol=1e-9)


def test_q1_regra_de_leitura(r, rel, ach):
    s, b = r["S"]["q1"], r["B"]["q1"]
    sem = s["escore"]["sem_53846"]
    assert sem["ic_inf"] > 0
    assert "a concordância do PR 3b não depende só de 53846" in rel
    assert f"vai de {fmt(sem['ic_inf'], 3)} a {fmt(sem['ic_sup'], 3)} e não inclui 0" in rel
    assert f"o menor limite inferior do IC é {fmt(s['escore']['loo_ic_inf_min'], 3)}" in rel
    assert s["escore"]["loo_ic_inf_min"] > 0
    # 53846 é o doador que mais move a diferença do escore nos dois conjuntos
    for q in (s, b):
        base = q["escore"]["todos"]["diff"]
        mov = {d: abs(v["diff"] - base) for d, v in q["escore"]["loo"].items()}
        assert max(mov, key=mov.get) == "53846"
    for nome, q in (("B", b), ("S", s)):
        for k in ("escore", "up", "down"):
            t, x = q[k]["todos"], q[k]["sem_53846"]
            l = linha(rel, f"| {nome} | {k} |")
            assert f"{fmt(t['diff'], 3, True)} {ic(t)}" in l
            assert f"{fmt(x['diff'], 3, True)} {ic(x)}" in l
            assert f"{fmt(q[k]['loo_diff_min'], 3)} a {fmt(q[k]['loo_diff_max'], 3)}" in l
            assert f"{fmt(q[k]['loo_ic_inf_min'], 3)} a {fmt(q[k]['loo_ic_inf_max'], 3)}" in l
    a2 = linha(ach, "  - Sem 53846, o escore fica em")
    assert f"{fmt(sem['diff'], 3, True)} {ic(sem)}" in a2
    assert f"entre {fmt(s['escore']['loo_ic_inf_min'], 3)} e {fmt(s['escore']['loo_ic_inf_max'], 3)}" in a2


def _q2q3(r, nome, rel):
    q2, q3 = r[nome]["q2"], r[nome]["q3"]
    sp = q2["spearman_down_complexidade"]
    m2 = q2["mqo_down"]
    l = linha(rel, f"| {nome} | ρ = {fmt(sp['rho'], 3)} (p = {fmt(sp['p_descritivo'], 3)}; n = {sp['n']}) |")
    assert f"{fmt(m2['antes']['coef'], 3)} {ic(m2['antes'])}" in l
    assert f"{fmt(m2['depois']['coef'], 3)} {ic(m2['depois'])}" in l
    assert l.endswith(f"| {fmt(m2['razao_depois_antes'], 2)} |")
    m3 = q3["mqo_down_neuronio"]
    l3 = linha(rel, f"| {nome} | {fmt(m3['antes']['coef'], 3)} {ic(m3['antes'])} |")
    assert f"{fmt(m3['depois']['coef'], 3)} {ic(m3['depois'])}" in l3
    assert l3.endswith(f"| {fmt(m3['razao_depois_antes'], 2)} |")
    spx = q3["spearman_down_proxy"]
    lx = [x for x in rel.splitlines() if x.startswith(f"| {nome} | ρ = {fmt(spx['neuronio']['rho'], 3)}")]
    assert len(lx) == 1
    for t in ("astrocito", "microglia", "oligodendrocito"):
        assert f"{fmt(spx[t]['rho'], 3)} (p = {fmt(spx[t]['p_descritivo'], 3)})" in lx[0]
    return q2, q3, m2, m3


def test_q1_down_s_instavel(r, rel, ach):
    """Revisão §4: o componente down em S perde o IC ao retirar três doadores."""
    loo = r["S"]["q1"]["down"]["loo"]
    cruzam = sorted(d for d, v in loo.items() if v["ic_inf"] < 0 < v["ic_sup"])
    assert cruzam == ["51446", "52935", "56943"]
    assert all(v["ic_sup"] < 0 for d, v in loo.items() if d not in cruzam)
    sups = "; ".join(fmt(loo[d]["ic_sup"], 3) for d in cruzam)
    assert (f"passa a incluir 0 ao retirar {cruzam[0]}, {cruzam[1]} ou {cruzam[2]} "
            f"(limites superiores {sups})") in rel
    assert f"O IC também passa a incluir 0 ao retirar {cruzam[0]}, {cruzam[1]} ou {cruzam[2]}." in rel
    assert f"o IC passa a incluir 0 ao retirar {cruzam[0]}, {cruzam[1]} ou {cruzam[2]}." in ach


def _q4_loo(q):
    """Mudança do Pearson bulk × núcleos ao retirar cada doador, por componente."""
    out = {}
    for k in ("up", "down"):
        b, s = q[k]["bulk"], q[k]["snrna"]
        ds = list(b)
        base = np.corrcoef([b[d] for d in ds], [s[d] for d in ds])[0, 1]
        out[k] = {x: np.corrcoef([b[d] for d in ds if d != x], [s[d] for d in ds if d != x])[0, 1] - base
                  for x in ds}
    return out


def test_q4_56093_o_que_mais_muda(r, rel, ach):
    loo = _q4_loo(r["q4"])
    for k in ("up", "down"):
        assert max(loo[k], key=lambda d: abs(loo[k][d])) == "56093"
    outros = max(v for k in loo for d, v in loo[k].items() if d != "56093")
    baixa = {k: min(loo[k], key=loo[k].get) for k in loo}
    assert baixa == {"up": "67104", "down": "53846"}
    assert (f"+{fmt(loo['up']['56093'], 3)} no up e +{fmt(loo['down']['56093'], 3)} no down. "
            f"Nenhum outro doador aumenta qualquer das duas em mais de {fmt(outros, 3)}. Alguns a reduzem: "
            f"retirar 53846 baixa a do down em {fmt(-loo['down']['53846'], 3)}, e retirar 67104 baixa a do up "
            f"em {fmt(-loo['up']['67104'], 3)}.") in rel
    assert (f"Nenhum outro doador aumenta as correlações dos componentes em mais de {fmt(outros, 3)}; "
            f"retirar 53846 baixa a do down em {fmt(-loo['down']['53846'], 3)}.") in ach


def test_emenda_b_e_limites(mod, rel):
    man = (RAIZ / "research/censo/GSE214373/dados/MANIFESTO.tsv").read_text(encoding="utf-8")
    assert mod.SHA[mod.CONTAGENS_B] in man
    for p, h in mod.SHA.items():
        assert hashlib.sha256(Path(p).read_bytes()).hexdigest() == h, p
    pr3b = (RAIZ / "research/censo/GSE214374/RELATORIO.md").read_text(encoding="utf-8")
    assert "AUC = 0,91" in pr3b and "(AUC 0,91, PR 3b)" in rel
    for termo in ("idade, PMI e sexo", "Plataforma e tecido", "GSE124571"):
        assert termo in rel


def test_q2_q3_bulk(r, rel, ach):
    q2, q3, m2, m3 = _q2q3(r, "B", rel)
    assert m2["nao_se_separa"] and m3["nao_se_separa"]          # regra de leitura do plano
    assert "**B:** o componente down não se separa da complexidade nestes dados" in rel
    assert "**B:** o componente down não se separa do proxy de neurônio nestes dados" in rel
    rho_n = q3["spearman_down_proxy"]["neuronio"]["rho"]
    assert q3["spearman_down_proxy"]["neuronio"]["p_descritivo"] < 0.001
    assert f"(ρ = {fmt(rho_n, 3)})" in rel
    l = linha(ach, "  - Spearman entre o componente down e o proxy de neurônio")
    assert f"ρ = {fmt(rho_n, 3)}" in l
    assert f"ρ = {fmt(q2['spearman_down_complexidade']['rho'], 3)}." in l
    l = linha(ach, "  - O coeficiente de grupo no down cai de")
    assert (f"de {fmt(m3['antes']['coef'], 3)} para {fmt(m3['depois']['coef'], 3)} com o proxy de neurônio"
            f" e para {fmt(m2['depois']['coef'], 3)} com a complexidade") in l


def test_q2_q3_snrna(r, rel, ach):
    q2, q3, m2, m3 = _q2q3(r, "S", rel)
    assert not m2["nao_se_separa"] and not m3["nao_se_separa"]
    assert "**S:** a complexidade não explica sozinha o componente down" in rel
    assert f"fica em {fmt(m2['razao_depois_antes'], 2)} do original, mas o IC passa a incluir 0" in rel
    assert m2["depois"]["ic_inf"] < 0 < m2["depois"]["ic_sup"]
    assert "**S:** o proxy de neurônio não explica sozinho o componente down" in rel
    assert f"fica em {fmt(m3['razao_depois_antes'], 2)} do original e o IC continua excluindo 0" in rel
    assert m3["depois"]["ic_sup"] < 0
    l = linha(ach, "  - Com o proxy de neurônio, o coeficiente do down fica em")
    assert f"{fmt(m3['depois']['coef'], 3)} {ic(m3['depois'])}" in l
    assert f"{fmt(m2['depois']['coef'], 3)} {ic(m2['depois'])}" in l


def test_q3_marcadores(r, rel):
    for nome in ("B", "S"):
        reg = r[nome]["q3"]["marcadores"]
        assert reg["astrocito"]["fora"] == {"ALDH1L1": "na_assinatura"}
        assert len(reg["astrocito"]["usados"]) == 4
        for t in ("neuronio", "microglia", "oligodendrocito"):
            assert len(reg[t]["usados"]) == 5 and not reg[t]["fora"]
    assert "ALDH1L1 está na assinatura congelada e saiu" in rel


def test_q4_ensaios(r, rel, ach):
    q = r["q4"]
    assert q["n"] == 14
    for k in ("up", "down", "escore"):
        t, s = q[k]["todos"], q[k]["sem_56093"]
        l = linha(rel, f"| {k} | {fmt(t['pearson'], 3)} |")
        assert l == (f"| {k} | {fmt(t['pearson'], 3)} | {fmt(s['pearson'], 3)} | "
                     f"{fmt(t['spearman'], 3)} | {fmt(s['spearman'], 3)} |")
    # o escore reproduz a concordância publicada no PR 3b
    pr3b = json.loads((RAIZ / "research/censo/GSE214374/resultados/resultados.json").read_text())
    assert math.isclose(q["escore"]["todos"]["pearson"], pr3b["concordancia_pr2"]["pearson_r"], abs_tol=1e-6)  # PR 3b usou o TSV do PR 2, com 6 casas
    up, dw = q["up"], q["down"]
    frase = (f"a correlação de Pearson do up sobe de {fmt(up['todos']['pearson'], 3)} para "
             f"{fmt(up['sem_56093']['pearson'], 3)}, e a do down sobe de {fmt(dw['todos']['pearson'], 3)} "
             f"para {fmt(dw['sem_56093']['pearson'], 3)}")
    assert frase in rel
    l = linha(ach, "- **O que diz:** nos 14 doadores em comum")
    assert (f"de {fmt(up['todos']['pearson'], 3)} para {fmt(up['sem_56093']['pearson'], 3)} no componente up"
            f" e de {fmt(dw['todos']['pearson'], 3)} para {fmt(dw['sem_56093']['pearson'], 3)} no down") in l
    assert (f"de {fmt(q['escore']['todos']['pearson'], 3)} para "
            f"{fmt(q['escore']['sem_56093']['pearson'], 3)}") in l
    pr2_ach = (RAIZ / "research/censo/GSE214373/ACHADOS.md").read_text(encoding="utf-8")
    assert "62,3% das contagens em 3 loci" in pr2_ach and "62,3% das contagens em 3 loci" in rel


def test_relatorio_todo_decimal_recalculado(r, rel, ach):
    """Todo número decimal do relatório e dos achados vem do resultados.json ou é fixo do plano."""
    vals = set()

    def junta(x):
        if isinstance(x, dict):
            for v in x.values():
                junta(v)
        elif isinstance(x, list):
            for v in x:
                junta(v)
        elif isinstance(x, float):
            for nd in (2, 3):
                vals.add(fmt(abs(x), nd))
    junta(r)
    pr3b = json.loads((RAIZ / "research/censo/GSE214374/resultados/resultados.json").read_text())
    junta(pr3b["primario"])
    junta({k: {d: float(v) for d, v in x.items()} for k, x in _q4_loo(r["q4"]).items()})
    fixos = {"62,3", "0,001", "0,91"}   # 0,91: AUC do PR 3b, conferida em test_emenda_b_e_limites   # D1-2 do PR 2 (conferido em test_q4_ensaios); limiar de "p < 0,001"
    texto = rel.split("## Execução", 1)[1] + ach
    for n in re.findall(r"\d+,\d+", texto):
        assert n in vals or n in fixos, n


def test_linguagem(rel, ach):
    t = (rel + ach).lower()
    for proibido in ("causa ", "causal ", "mediação", "medeia", "tratamento", "diagnóstico", "paciente"):
        if proibido in ("causal ",):
            assert "não é causal" in t or "nenhuma das duas leituras é causal" in t
            continue
        assert proibido not in t, proibido
    assert "`hipotese`" in rel and "`hipotese`" in ach
