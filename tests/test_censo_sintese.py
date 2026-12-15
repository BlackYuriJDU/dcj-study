"""Censo PR 4 (síntese): confere SINTESE.md, IMPACTO.md e o registro do Trilho B
contra os arquivos versionados dos PRs de dataset. Não usa rede."""
import csv
import gzip
import hashlib
import json
import re
import statistics
from collections import Counter
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
CENSO = BASE / "research" / "censo"
SINTESE = (CENSO / "SINTESE.md").read_text(encoding="utf-8")
IMPACTO = (CENSO / "IMPACTO.md").read_text(encoding="utf-8")


def fmt(v, nd):
    s = f"{abs(v):.{nd}f}".replace(".", ",")
    return ("−" if v < 0 else "") + s


def fmt_sinal(v, nd):
    return ("+" if v >= 0 else "") + fmt(v, nd)


def res(acc):
    return json.loads((CENSO / acc / "resultados" / "resultados.json").read_text(encoding="utf-8"))


def catalogo():
    return json.loads((CENSO / "CATALOGO.json").read_text(encoding="utf-8"))["entradas"]


def linhas_impacto():
    rows = []
    for ln in IMPACTO.splitlines():
        if ln.startswith("| IMP-"):
            cel = [c.strip() for c in ln.strip().strip("|").split(" | ")]
            assert len(cel) == 8, ln[:80]
            rows.append(dict(zip(["id", "tipo", "estado", "achado", "fonte", "teste", "rota", "alcance"], cel)))
    return rows


def test_cobertura_do_catalogo():
    ent = catalogo()
    cl = Counter(e["classe"] for e in ent)
    assert len(ent) == 26 and (cl["A"], cl["B"], cl["C"]) == (7, 9, 10)
    assert f"**{len(ent)} entradas**" in SINTESE
    assert f"classe A {cl['A']}, B {cl['B']}, C {cl['C']}" in SINTESE
    a = {e["id"]: e for e in ent if e["classe"] == "A"}
    analisados = sorted(i for i, e in a.items() if e["status"] == "plano_pre_registrado")
    assert analisados == ["GSE124571", "GSE214373", "GSE214374"]
    assert all((BASE / a[i]["relatorio"]).exists() for i in analisados)
    antes = sorted(i for i, e in a.items() if e["status"] == "ja_analisado_no_repo")
    assert antes == sorted(["GSE160208", "GSE156994", "GSE140069", "GCST90001389"])
    assert "4 já analisadas no repositório antes do censo" in SINTESE
    c = [e for e in ent if e["classe"] == "C"]
    st = Counter(e["status"] for e in c)
    assert (st["fora_de_escopo_especie"], st["comparador_genetico"], st["sem_dataset"], st["inviavel_recursos"]) == (4, 4, 1, 1)
    especie = sorted(e["id"] for e in c if e["status"] == "fora_de_escopo_especie")
    assert especie == sorted(["GSE90977", "GSE198063", "GSE184767", "PXD050656"])
    assert "4 de outra espécie: GSE90977, GSE198063, GSE184767 e PXD050656" in SINTESE
    readme = (CENSO / "README.md").read_text(encoding="utf-8")
    assert f"**A {cl['A']} / B {cl['B']} / C {cl['C']}**" in readme


def test_resultados_por_dataset():
    p1 = res("GSE124571")["primario"]
    assert (f"Δ = {fmt(p1['diff'], 3)} log2, IC 95% [{fmt(p1['ic_inf'], 3)}; {fmt(p1['ic_sup'], 3)}], "
            f"p = {fmt(p1['p'], 4)}; MDE = {fmt(p1['mde_d'], 3)} DP") in SINTESE
    assert p1["reproduz"] is True and p1["ic_sup"] < 0
    assert f"o d observado ({fmt(p1['d_observado'], 2)})" in SINTESE and abs(p1["d_observado"]) < p1["mde_d"]
    f1 = res("GSE124571")["familia"]
    assert f"q = {fmt(f1['VPS26A']['q_bh'], 3)} e {fmt(f1['VPS29']['q_bh'], 3)}" in SINTESE
    assert all(v["q_bh"] > 0.05 for v in f1.values())
    r2 = res("GSE214373")
    p2 = r2["primario"]
    assert (f"Δ = {fmt_sinal(p2['diff'], 3)}, IC 95% [{fmt(p2['ic_inf'], 3)}; {fmt(p2['ic_sup'], 3)}], "
            f"p = {fmt(p2['p'], 4)}; MDE = {fmt(p2['mde_dp'], 3)} DP; TOST não passou") in SINTESE
    assert p2["ic_inf"] < 0 < p2["ic_sup"] and p2["tost_passou"] is False
    r3 = res("GSE214374")
    p3 = r3["primario"]
    assert (f"Δ = {fmt_sinal(p3['diff'], 3)}, IC 95% [{fmt(p3['ic_inf'], 3)}; {fmt(p3['ic_sup'], 3)}], "
            f"p = {fmt(p3['p'], 4)}; MDE = {fmt(r3['mde_dp'], 3)} DP") in SINTESE
    assert p3["ic_inf"] > 0
    s2 = r3["sensibilidades"]["s2_ajuste_sexo_idade"]
    assert (f"{fmt_sinal(s2['coef'], 3)}, IC 95% [{fmt(s2['ic_inf'], 3)}; {fmt(s2['ic_sup'], 3)}]; "
            f"MDE = {fmt(s2['mde_dp_residual'], 3)} DP") in SINTESE
    assert s2["ic_inf"] < 0 < s2["ic_sup"]
    assert f"correlacionam r = {fmt(r3['concordancia_pr2']['pearson_r'], 3)} nesses {r3['concordancia_pr2']['n']}" in SINTESE
    comuns = r3["concordancia_pr2"]["n"]
    assert len(r2["doadores"]) == comuns == 14
    assert f"dos quais {comuns} são os mesmos {len(r2['doadores'])} cérebros de GSE214373" in SINTESE
    # componente up não detectado nos dois PRs
    for r, chave in ((r2, "s1_so_up"), (r3, "s1_so_up")):
        s1 = r["sensibilidades"][chave]
        assert s1["ic_inf"] < 0 < s1["ic_sup"]
    assert r2["n_up_usados"] == r3["n_up_usados"] == 93 and r3["n_down_usados"] == 17
    assert "O componente up (93 genes) não foi detectado nos PRs 2 e 3b" in SINTESE
    assert "a maior parte da diferença vem dos 17 genes down" in SINTESE


def test_desenho_de_gse214373_descreve_gse214374():
    """IMP-004: o overall_design de GSE214373 bate com os doadores post-mortem de GSE214374."""
    with gzip.open(CENSO / "GSE214373" / "dados" / "GSE214373_series_matrix.txt.gz", "rt", encoding="utf-8") as fh:
        desenho = " ".join(ln for ln in fh if ln.startswith("!Series_overall_design"))
    assert "male = 4 sCJD and 5 controls; female = 6 sCJD and 5 controls" in desenho
    assert "mean age for sCJD = 70.4 years, SD = 8.6" in desenho
    assert "mean age for controls = 83.7 years, SD = 8.6" in desenho
    with open(CENSO / "GSE214374" / "ATLAS.tsv", newline="", encoding="utf-8") as fh:
        pm = [r for r in csv.DictReader(fh, delimiter="\t") if "tipo=post_mortem" in r["covariates"]]
    sexo = Counter((r["condition"], r["sex"]) for r in pm)
    assert (sexo[("sCJD", "M")], sexo[("control_nao_sCJD", "M")]) == (4, 5)
    assert (sexo[("sCJD", "F")], sexo[("control_nao_sCJD", "F")]) == (6, 5)
    idade = {c: [int(r["age"]) for r in pm if r["condition"] == c] for c in ("sCJD", "control_nao_sCJD")}
    assert round(statistics.mean(idade["sCJD"]), 1) == 70.4
    assert round(statistics.mean(idade["control_nao_sCJD"]), 1) == 83.7
    ps = {c: statistics.pstdev(v) for c, v in idade.items()}
    am = {c: statistics.stdev(v) for c, v in idade.items()}
    assert (f"o manifesto dá {fmt(ps['sCJD'], 1)} nos sCJD e {fmt(ps['control_nao_sCJD'], 1)} nos controles "
            f"(DP populacional; {fmt(am['sCJD'], 1)} e {fmt(am['control_nao_sCJD'], 1)} com n − 1)") in IMPACTO


def test_impacto_fontes_testes_e_estados():
    rows = linhas_impacto()
    assert [r["id"] for r in rows] == [f"IMP-{i:03d}" for i in range(1, 15)]
    est = Counter("verificado" if r["estado"].startswith("**verificado") else r["estado"] for r in rows)
    assert est == Counter({"verificado": 1, "candidato": 13})
    assert "**Resumo:** 14 itens: 1 `verificado` (IMP-001) e 13 `candidato`" in IMPACTO
    tipos = {"incoerencia_dado", "padrao_robusto", "ativo_reutilizavel", "teto_de_evidencia",
             "correcao_interna", "achado_exploratorio"}
    for r in rows:
        assert set(t.strip() for t in r["tipo"].split("+")) <= tipos, r["id"]
        # arquivo:linha aponta para o título do achado ou para a linha citada do catálogo
        for caminho, n in re.findall(r"`([\w./-]+\.md):(\d+)`", r["fonte"]):
            p = (CENSO / caminho).resolve()
            assert p.exists(), (r["id"], caminho)
            linha = p.read_text(encoding="utf-8").splitlines()[int(n) - 1]
            assert linha.startswith(("## ", "| ")), (r["id"], caminho, n, linha[:60])
        for arq, nome in re.findall(r"`(tests/[\w.]+\.py)(?:::(\w+))?", r["teste"]):
            texto = (BASE / arq).read_text(encoding="utf-8")
            if nome:
                assert f"def {nome}(" in texto, (r["id"], arq, nome)
        if r["estado"].startswith("**verificado"):
            for campo in ("fonte", "teste", "rota", "alcance"):
                assert r[campo] not in ("—", "") and not r[campo].startswith(("Não há", "Parcial")), (r["id"], campo)
            assert re.search(r"sha256 `[0-9a-f]{64}`", r["fonte"]) and re.search(r"sha256 `[0-9a-f]{64}`", r["rota"])


def test_sha256_citados_conferem():
    """Todo sha256 citado no IMPACTO.md é de um arquivo versionado ou está registrado num manifesto/triagem."""
    conhecidos = set()
    for p in CENSO.rglob("*"):
        if p.is_file() and ("dados" in p.parts or "resultados" in p.parts):
            conhecidos.add(hashlib.sha256(p.read_bytes()).hexdigest())
    registros = "".join(p.read_text(encoding="utf-8") for p in CENSO.glob("*/dados/MANIFESTO.tsv"))
    registros += (CENSO / "TRIAGEM_FINAL.md").read_text(encoding="utf-8")
    citados = set(re.findall(r"\b[0-9a-f]{64}\b", IMPACTO))
    assert citados
    for h in citados:
        assert h in conhecidos or h in registros, h
    # o pseudobulk e a assinatura são versionados: o hash tem de ser o do arquivo
    for rel, h in (("GSE214374/dados/GSE214374_pseudobulk_contagens.tsv.gz",
                    "b9818457a10ca83c73012e43435849a9ce599520ce40537f92aad299d355abb2"),
                   ("GSE124571/resultados/assinatura_congelada.tsv",
                    "bb76a1918c78a80ecf5d9c7b7c19ffdec6cbc0841a426aae3e6d718fb5105104")):
        assert hashlib.sha256((CENSO / rel).read_bytes()).hexdigest() == h and h in IMPACTO


def test_registro_trilho_b_consolidado():
    texto = (CENSO / "ACHADOS_NAO_PRE_ESPECIFICADOS.md").read_text(encoding="utf-8")
    assert "Vagas de PR de exploração usadas: **0 de 3**" in texto
    ids_impacto = {r["id"] for r in linhas_impacto()}
    linhas = [ln for ln in texto.splitlines() if re.match(r"\| (A\d|D[12]-\d) \|", ln)]
    assert len(linhas) == 11
    for ln in linhas:
        for imp in re.findall(r"IMP-\d{3}", ln):
            assert imp in ids_impacto, ln[:60]
    d2 = [ln for ln in linhas if ln.startswith("| D2-")]
    assert len(d2) == 3 and all("não testado" in ln for ln in d2)
    assert "3 hipóteses D2 registradas e nenhuma testada; 0 de 3 vagas usadas" in SINTESE
    # cada D1 consolidado existe no ACHADOS.md local do dataset
    for acc, titulos in (("GSE124571", ["## A1 ", "## A2 "]),
                         ("GSE214373", ["## D1-1 ", "## D1-2 ", "## D1-3 "]),
                         ("GSE214374", ["## D1-1 ", "## D1-2 ", "## D1-3 "])):
        local = (CENSO / acc / "ACHADOS.md").read_text(encoding="utf-8")
        assert all(t in local for t in titulos), acc


def test_correcao_interna_registrada():
    corr = (BASE / "CORRECOES.md").read_text(encoding="utf-8")
    assert "## Censo Público da sCJD: correção interna do PR 2" in corr
    assert "IMP-007" in corr and "test_emenda1_revertida" in corr


def test_sintese_linguagem():
    baixo = SINTESE.lower()
    for proibido in ("replica a assinatura", "assinatura replicada", "confirma a assinatura", "biomarcador",
                     "diagnóstico", "tratamento", "causa a", "nulo forte"):
        assert proibido not in baixo, proibido
    for exigido in ("Não é replicação independente", "Nada aqui é causal, mecanístico ou clínico",
                    "Isso não é \"todos os dados públicos de sCJD\"", "issue #5"):
        assert exigido in SINTESE, exigido


def _fmt_lang(v, nd, sep):
    s = f"{abs(v):.{nd}f}".replace(".", sep)
    return ("−" if v < 0 else "") + s


def test_docs_publicos_trazem_os_numeros_do_censo():
    """FINDINGS.md e os três READMEs: cada número do censo recalculado dos resultados versionados."""
    p1 = res("GSE124571")["primario"]
    r2, r3 = res("GSE214373"), res("GSE214374")
    p2, p3 = r2["primario"], r3["primario"]
    s2 = r3["sensibilidades"]["s2_ajuste_sexo_idade"]
    textos = {"README.md": ".", "README.pt-BR.md": ",", "README.es.md": ",", "FINDINGS.md": "."}
    for arq, sep in textos.items():
        t = (BASE / arq).read_text(encoding="utf-8")
        f = lambda v, nd: _fmt_lang(v, nd, sep)
        for v in (p1["diff"], p1["ic_inf"], p1["ic_sup"], p2["ic_inf"], p2["ic_sup"], p3["ic_inf"], p3["ic_sup"]):
            assert f(v, 3) in t, (arq, v)
        assert "+" + f(p3["diff"], 3) in t, arq
        assert f"MDE {f(p2['mde_dp'], 2)}" in t, arq
        assert "26" in t and "research/censo/SINTESE.md" in t, arq
        assert "GSE90977" in t and "PXD050656" in t, arq
    fd = (BASE / "FINDINGS.md").read_text(encoding="utf-8")
    assert f"p {_fmt_lang(p1['p'], 4, '.')}" in fd
    assert f"MDE {_fmt_lang(p1['mde_d'], 2, '.')} SD" in fd
    assert f"+{_fmt_lang(p2['diff'], 3, '.')}, 95% CI" in fd
    assert (f"+{_fmt_lang(s2['coef'], 3, '.')}, 95% CI {_fmt_lang(s2['ic_inf'], 3, '.')} to "
            f"{_fmt_lang(s2['ic_sup'], 3, '.')}") in fd
    assert r3["concordancia_pr2"]["n"] == 14 and "14 of the 20 brains" in fd
    assert "not an independent replication" in fd


def test_gate_perfil_sintese():
    import importlib.util
    spec = importlib.util.spec_from_file_location("gate_censo", CENSO / "scripts" / "gate_censo.py")
    gc = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(gc)
    pad = gc.allowlist("sintese", None)
    assert not gc.fora_da_allowlist(["research/censo/SINTESE.md", "FINDINGS.md", "README.es.md",
                                     "tests/test_censo_sintese.py", "CORRECOES.md"], pad)
    for fora in ("research/censo/planos/GSE214374.md", "research/censo/GSE214374/RELATORIO.md",
                 "pipeline/x.py", "corpus/numbers.json", "requirements.txt", "tests/test_docs_i18n.py"):
        assert gc.fora_da_allowlist([fora], pad) == [fora], fora


VERIF = BASE / "verificacao" / "06-censo-scjd"


def test_pacote_cego_arquivos_e_sha256():
    """PROMPTS.md do pacote 06: cada arquivo listado existe no repositório com o sha256 citado."""
    prompts = (VERIF / "PROMPTS.md").read_text(encoding="utf-8")
    linhas = re.findall(r"^\| `([\w.\-]+)` \| (.+?) \| `([0-9a-f]{64})` \|$", prompts, flags=re.M)
    assert len(linhas) == 10
    manifesto = (CENSO / "GSE214374" / "dados" / "MANIFESTO.tsv").read_text(encoding="utf-8")
    for nome, origem, h in linhas:
        m = re.match(r"`(research/censo/[\w/]+/)`", origem)
        if m:
            assert hashlib.sha256((BASE / m.group(1) / nome).read_bytes()).hexdigest() == h, nome
        else:
            assert nome == "GSE214374_processed_data_files.tar.gz" and f"{nome}\t" in manifesto and h in manifesto
    pb = CENSO / "GSE214374" / "dados" / "GSE214374_pseudobulk_contagens.tsv.gz"
    assert hashlib.sha256(pb.read_bytes()).hexdigest() in prompts
    # os prompts não trazem a resposta
    gab = (VERIF / "GABARITO.md").read_text(encoding="utf-8")
    for numero in re.findall(r"-?\d+\.\d{3}", gab):
        assert numero not in prompts, numero


def test_gabarito_bate_com_os_resultados():
    gab = (VERIF / "GABARITO.md").read_text(encoding="utf-8")
    g = lambda v, n=3: f"{v:.{n}f}"
    a, b, c = res("GSE124571"), res("GSE214373"), res("GSE214374")
    pa, pb, pc = a["primario"], b["primario"], c["primario"]
    assert (f"Δ = {g(pa['diff'])} log2, IC 95% [{g(pa['ic_inf'])}; {g(pa['ic_sup'])}], p = {g(pa['p'], 4)}; "
            f"d = {g(pa['d_observado'])}; MDE = {g(pa['mde_d'])} DP = {g(pa['mde_log2'])} log2") in gab
    assert f"`{a['replica_excluida']}`, réplica de `{a['replica_de']}`" in gab
    for gene, v in a["familia"].items():
        assert (f"{gene}: Δ = {g(v['diff'])}, IC 95% [{g(v['ic_inf'])}; {g(v['ic_sup'])}], p = {g(v['p'], 4)}, "
                f"q (BH, 2 testes) = {g(v['q_bh'], 4)}") in gab
    for p, r in ((pb, b), (pc, c)):
        mde = p.get("mde_dp", r["mde_dp"])
        assert (f"Δ = {g(p['diff'])}, IC 95% [{g(p['ic_inf'])}; {g(p['ic_sup'])}], p (Welch) = {g(p['p'], 4)}; "
                f"permutação exata p = {g(p['p_perm'], 4)} ({p['n_perm']} divisões); d = {g(p['d'])}; "
                f"MDE = {g(mde)} DP") in gab
        assert f"{r['n_up_usados']} up e {r['n_down_usados']} down" in gab and r["ausentes"] == ["FLJ20489"]
    assert f"Via sinônimo único: {len(b['via_sinonimo'])} ({', '.join(b['via_sinonimo'])})" in gab
    for t, r in c["familia"].items():
        assert (f"{t} ({r['n_up']} up / {r['n_down']} down): Δ = {g(r['diff'])}, IC 95% [{g(r['ic_inf'])}; "
                f"{g(r['ic_sup'])}], p = {g(r['p'], 4)}, q = {g(r['q'], 4)}") in gab
    s2 = c["sensibilidades"]["s2_ajuste_sexo_idade"]
    assert (f"coeficiente do grupo {g(s2['coef'])}, IC 95% [{g(s2['ic_inf'])}; {g(s2['ic_sup'])}], "
            f"p = {g(s2['p'], 4)}, gl = {s2['gl']}") in gab
    with open(CENSO / "GSE214374" / "resultados" / "nucleos_por_doador.tsv", newline="", encoding="utf-8") as fh:
        nuc = [int(r["n_nucleos"]) for r in csv.DictReader(fh, delimiter="\t")]
    assert f"{sum(nuc)} núcleos nos 26 doadores (de {min(nuc)} a {max(nuc)} por doador)" in gab
    assert c["qc"]["sexo_discordantes"] == ["56943"] and "o doador 56943 (declarado M)" in gab


def test_sintese_entradas_herdadas_do_pr3b():
    """O SINTESE.md cita os arquivos vivos do GSE214373 que a análise do PR 3b fixa por sha256."""
    src = (CENSO / "GSE214374" / "scripts" / "analise.py").read_text(encoding="utf-8")
    fixados = re.findall(r'^\w+ = PR2 / (.+)$', src, flags=re.M)
    nomes = [re.findall(r'"([^"]+)"', f)[-1] for f in fixados]
    assert nomes == ["analise.py", "escores_por_doador.tsv", "MAPEAMENTO.md", "Homo_sapiens.gene_info.gz"]
    sin = (CENSO / "SINTESE.md").read_text(encoding="utf-8")
    assert ("confere por sha256 quatro arquivos vivos do GSE214373 (Emenda G): o script, os escores por doador, "
            "o `MAPEAMENTO.md` e o `gene_info`") in sin and len(nomes) == 4
