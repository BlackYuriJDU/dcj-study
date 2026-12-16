"""Censo PR 3b — GSE214374: pré-registro, emendas datadas e recálculo do primário.

A primeira parte nasceu no commit das emendas (99e2dbc), antes do download: confere
os sha256 do plano, da assinatura, dos metadados versionados e dos artefatos do PR 2
que o plano lê, e recalcula do manifesto os números que as emendas citam. A segunda
parte recalcula o primário a partir do pseudobulk versionado e confere o relatório.
Segundas rotas: o escore é recalculado aqui sem as funções do PR 2, e Welch, MDE,
permutação, BH e TOST pelo estat.py do PR 1 (numpy + biblioteca padrão).
"""
import csv
import gzip
import hashlib
import importlib.util
import io
import itertools
import json
import math
import re
from pathlib import Path

import numpy as np
import pytest
from scipy import stats
from scipy.stats import mannwhitneyu

RAIZ = Path(__file__).resolve().parents[1]
CENSO = RAIZ / "research" / "censo"
BASE = CENSO / "GSE214374"

SHA_PLANO = "a22484c13260e74d7d8689a09ac95645519b23c21c6d16f5030202b69bf71359"
SHA_ASSINATURA = "bb76a1918c78a80ecf5d9c7b7c19ffdec6cbc0841a426aae3e6d718fb5105104"
SHA_PR2 = {
    "GSE214373/MAPEAMENTO.md":
        "4e116c3f19cec07c03c291c7003ba2d584e8105655ca0cd0f6a3787366dfa2c0",
    "GSE214373/resultados/escores_por_doador.tsv":
        "d78658debf25a62f7215a30ef5e3b97ae3a93ca50907f3c1b21d3fb6add2dded",
    "GSE214373/dados/Homo_sapiens.gene_info.gz":
        "73d224eae9c0179d579e8592da38458bac8fee97445628719f82f6b85424ad15",
}
SHA_MANIFESTO = "b7be35a9d0b0528ee193516f38e419bdbf636b6f72668efdc932c6344e0dfb3c"
SHA_SERIES = "f48286ed99afc00c9ea23c972edbc0f2b3ca37615f049aff010278043f48299f"
SHA_TAR = "2bba34dd82676b2ddcbb6936aa287447942af77e64160563f2c0b5d48dd025d2"
SHA_PSEUDOBULK = "b9818457a10ca83c73012e43435849a9ce599520ce40537f92aad299d355abb2"
SHA_SCRIPT_PR2 = "0f463af03047a001d93f89a2d8862f40cae32db4ce1fdb034c48ec5f877dcbd7"
# bloco "## Emendas ao plano" do RELATORIO.md como commitado em 99e2dbc, antes do download
SHA_BLOCO_EMENDAS = "5b00279d438cfae70ad42daceb8263f4585d05842a38e6b60a7de28bf96917d9"


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def fmt(v, nd):
    return f"{v:.{nd}f}".replace(".", ",").replace("-", "−")


def relatorio():
    return (BASE / "RELATORIO.md").read_text(encoding="utf-8")


def manifesto():
    txt = gzip.decompress((BASE / "dados" / "GSE214374_sample_manifest.csv.gz").read_bytes())
    return list(csv.DictReader(io.StringIO(txt.decode("utf-8-sig"))))  # o arquivo tem BOM


def pmi_horas(v):
    v = v.strip()
    n = float(v.split()[0].lstrip("<"))
    return n * 24 if v.endswith(" d") else n


def n_pocos(w):
    w = w.strip()
    if "-" not in w:
        return 1
    a, b = w.split("-")
    assert a[0] == b[0]
    return int(b[1:]) - int(a[1:]) + 1


def pocos(w):
    w = w.strip()
    if "-" not in w:
        return {w}
    a, b = w.split("-")
    return {f"{a[0]}{i}" for i in range(int(a[1:]), int(b[1:]) + 1)}


def auc(maior, menor):
    """P(X > Y) + 0,5 P(X = Y), por contagem de pares (rota 1)."""
    s = sum((x > y) + 0.5 * (x == y) for x in maior for y in menor)
    return s / (len(maior) * len(menor))


def post_mortem():
    linhas = manifesto()
    s = [r for r in linhas if r["Experimental group"] == "Post-mortem sCJD"]
    c = [r for r in linhas if r["Experimental group"] == "Post-mortem control"]
    return s, c


def test_plano_assinatura_e_artefatos_pr2_sha256():
    assert sha(CENSO / "planos" / "GSE214374.md") == SHA_PLANO
    assert SHA_PLANO in (CENSO / "PLANO.md").read_text(encoding="utf-8")
    assert sha(CENSO / "GSE124571" / "resultados" / "assinatura_congelada.tsv") == SHA_ASSINATURA
    rel = relatorio()
    for caminho, esperado in SHA_PR2.items():
        assert sha(CENSO / caminho) == esperado, caminho
        assert esperado in rel, caminho
    assert SHA_PLANO in rel and SHA_ASSINATURA in rel


def test_metadados_versionados_conferem_com_manifesto_tsv():
    with open(BASE / "dados" / "MANIFESTO.tsv", newline="", encoding="utf-8") as fh:
        linhas = {r["arquivo"]: r for r in csv.DictReader(fh, delimiter="\t")}
    esperado = {"GSE214374_sample_manifest.csv.gz": SHA_MANIFESTO,
                "GSE214374_series_matrix.txt.gz": SHA_SERIES}
    for nome, h in esperado.items():
        r = linhas[nome]
        p = BASE / "dados" / nome
        assert r["versionado"] == "sim"
        assert r["sha256"] == h == sha(p), nome
        assert p.stat().st_size == int(r["bytes"]) <= 10 * 1024 * 1024
        assert r["url"].startswith("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE214nnn/GSE214374/")
    # o mesmo sha256 do manifesto lido na triagem do PR 3a
    assert SHA_MANIFESTO in (CENSO / "TRIAGEM_FINAL.md").read_text(encoding="utf-8")


def test_series_matrix_desenho():
    txt = gzip.decompress((BASE / "dados" / "GSE214374_series_matrix.txt.gz").read_bytes()).decode("utf-8")
    gsm = [l for l in txt.splitlines() if l.startswith("!Sample_geo_accession")][0].split("\t")[1:]
    assert len(gsm) == 6
    assert txt.count('"Parse Evercode snRNA-seq"') == 6
    supl = [l for l in txt.splitlines() if l.startswith("!Series_supplementary_file")]
    assert len(supl) == 2
    assert any("GSE214374_processed_data_files.tar.gz" in l for l in supl)
    assert any("GSE214374_sample_manifest.csv.gz" in l for l in supl)


def test_manifesto_grupos_e_doadores_em_comum():
    linhas = manifesto()
    assert len(linhas) == 26
    assert len({r["Sample ID"] for r in linhas}) == 26
    grupos = {}
    for r in linhas:
        grupos[r["Experimental group"]] = grupos.get(r["Experimental group"], 0) + 1
    assert grupos == {"Post-mortem sCJD": 10, "Post-mortem control": 10,
                      "Biopsy sCJD": 3, "Biopsy control": 3}
    # poços: 48 no total, disjuntos entre doadores
    todos = [p for r in linhas for p in pocos(r["Well location"])]
    assert len(todos) == len(set(todos)) == 48
    # 14 doadores em comum com o PR 2 (5 sCJD + 9 controles), todos post-mortem
    with open(CENSO / "GSE214373" / "resultados" / "escores_por_doador.tsv", encoding="utf-8") as fh:
        pr2 = {r["doador"]: r["condicao"] for r in csv.DictReader(fh, delimiter="\t")}
    grupo = {r["Sample ID"]: r["Experimental group"] for r in linhas}
    comum = set(pr2) & set(grupo)
    assert len(pr2) == len(comum) == 14
    assert sum(pr2[d] == "sCJD" for d in comum) == 5
    assert sum(pr2[d] == "control" for d in comum) == 9
    assert all(grupo[d] == ("Post-mortem sCJD" if pr2[d] == "sCJD" else "Post-mortem control")
               for d in comum)
    tri = (CENSO / "TRIAGEM_FINAL.md").read_text(encoding="utf-8")
    assert "14 em comum com o PR 2 (5 sCJD e 9 controles)" in tri
    assert "26 doadores (10 + 10 + 3 + 3)" in tri


def test_emenda_d_confundimento_recalculado():
    s, c = post_mortem()
    rel = relatorio()
    idade_s = [int(r["Age"]) for r in s]
    idade_c = [int(r["Age"]) for r in c]
    assert (min(idade_s), max(idade_s), min(idade_c), max(idade_c)) == (57, 77, 69, 103)
    assert fmt(sum(idade_s) / 10, 1) == "70,4" and fmt(sum(idade_c) / 10, 1) == "83,7"
    assert "sCJD de 57 a 77 anos (média 70,4); controles de 69 a 103 (média 83,7)" in rel

    pmi_s = [pmi_horas(r["PMI"]) for r in s]
    pmi_c = [pmi_horas(r["PMI"]) for r in c]
    assert all(r["PMI"].strip().endswith(" d") for r in s)
    assert all(r["PMI"].strip().endswith(" h") for r in c)
    assert (min(pmi_s), max(pmi_s), min(pmi_c), max(pmi_c)) == (48, 288, 26, 168)
    assert "sCJD de 2 a 12 dias (48 a 288 h); controles de 26 a 168 h" in rel
    assert "se sobrepõem em parte (48 a 168 h)" in rel

    a_idade = auc(idade_c, idade_s)
    a_pmi = auc(pmi_s, pmi_c)
    # segunda rota: U de Mann-Whitney do scipy
    assert abs(a_idade - mannwhitneyu(idade_c, idade_s).statistic / 100) < 1e-12
    assert abs(a_pmi - mannwhitneyu(pmi_s, pmi_c).statistic / 100) < 1e-12
    assert fmt(a_idade, 2) == "0,91" and fmt(a_pmi, 2) == "0,81"
    assert "AUC = 0,91, com controles mais velhos" in rel
    assert "AUC = 0,81, com sCJD mais alto" in rel

    w_s = [n_pocos(r["Well location"]) for r in s]
    w_c = [n_pocos(r["Well location"]) for r in c]
    assert (sum(w_s), min(w_s), max(w_s)) == (23, 2, 3)
    assert (sum(w_c), min(w_c), max(w_c)) == (13, 1, 2)
    assert "23 nos sCJD, de 2 a 3 por doador; 13 nos controles, de 1 a 2 por doador" in rel

    assert sum(r["Sex"] == "M" for r in s) == 4 and sum(r["Sex"] == "M" for r in c) == 5


def test_emendas_presentes_e_dentro_da_lista_fechada():
    rel = relatorio()
    for letra in "ABCDEFG":
        assert f"### Emenda {letra} —" in rel, letra
    assert "### Emenda H" not in rel
    assert "lista fechada de `TRIAGEM_FINAL.md`" in rel
    assert "Foram escritas e commitadas antes de baixar `GSE214374_processed_data_files.tar.gz`" in rel
    # exposição prévia: o ajuste grupo + sexo + idade do PR 2 (commit 1d56992)
    assert "coeficiente +0,964, IC 95% [−0,171; 2,099], p = 0,0876, gl = 10" in rel
    assert "`1d56992`" in rel
    assert "d = 2,00, contra 1,44" in rel
    # TOST: pouco poder, nunca "nulo forte"
    assert "A proibição de \"nulo forte\" do plano continua valendo, mesmo que o TOST passe." in rel
    assert "TOST de Welch, com margens de ±0,8 × DP combinado" in rel
    # regra de símbolo, sem substituto
    assert "símbolo oficial do NCBI desse GeneID → igualdade exata com o nome da linha da matriz" in rel


def test_emenda_f5_componentes_da_assinatura():
    with open(CENSO / "GSE124571" / "resultados" / "assinatura_congelada.tsv", newline="", encoding="utf-8") as fh:
        assin = list(csv.DictReader(fh, delimiter="\t"))
    n_down = sum(r["direcao"] == "down" for r in assin)
    assert (len(assin), n_down) == (111, 17)
    assert fmt(100 * n_down / len(assin), 1) == "15,3"
    cont = {}
    for t in ("endossomo", "lisossomo", "exossomo_extracelular"):
        s = [r for r in assin if t in r["termos_go"].split(";")]
        cont[t] = (sum(r["direcao"] == "up" for r in s), sum(r["direcao"] == "down" for r in s))
        assert min(cont[t]) > 0, t
    rel = relatorio()
    assert ("endossomo {} up / {} down, lisossomo {} / {}, exossomo extracelular {} / {}".format(
        *cont["endossomo"], *cont["lisossomo"], *cont["exossomo_extracelular"])) in rel
    assert "perder os 17 genes down é perder 15,3% dos 111" in rel
    assert "perder os 17 genes down é perder 15,3% dos 111" in (CENSO / "TRIAGEM_FINAL.md").read_text(encoding="utf-8")


def test_relatorio_linguagem():
    rel = relatorio()
    baixo = rel.lower()
    for termo in ("causa ", "medeia", "mediado por", "biomarcador", "replica a assinatura",
                  "assinatura foi validada", "valida a assinatura", "confirma a assinatura",
                  "é replicação independente da assinatura."):
        assert termo not in baixo, termo
    assert "Não é replicação independente" in rel
    assert "Isso **não** é replicação independente da assinatura" in rel
    assert "**Replicação independente:** não há." in rel
    assert "**Nada aqui é causal, mecanístico ou clínico.**" in rel


# ---------------- depois do download: primário, família, sensibilidades, relatório ----------------
def _carrega(caminho, nome):
    spec = importlib.util.spec_from_file_location(nome, caminho)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


analise = _carrega(BASE / "scripts" / "analise.py", "censo_gse214374_analise")
estat1 = _carrega(CENSO / "GSE124571" / "scripts" / "estat.py", "censo_gse124571_estat_rota2_pr3b")


def milhar(v, nd=0):
    """Número com ponto de milhar e vírgula decimal (1.704,5)."""
    inteiro, _, dec = f"{v:.{nd}f}".partition(".")
    sinal = "−" if inteiro.startswith("-") else ""
    inteiro = inteiro.lstrip("-")
    grupos = []
    while inteiro:
        grupos.insert(0, inteiro[-3:])
        inteiro = inteiro[:-3]
    return sinal + ".".join(grupos) + ("," + dec if dec else "")


@pytest.fixture(scope="module")
def recalculo():
    return analise.analisa()


@pytest.fixture(scope="module")
def up_56093_pr2():
    """Componente up de 56093 no PR 2, recalculado pelo script do PR 2 fixado por sha256 (Emenda G),
    não lido do JSON salvo. Confere também que o JSON salvo do PR 2 bate com o recálculo."""
    v = analise.pr2.analisa()[0]["componentes_por_doador"]["56093"]["media_z_up"]
    with open(CENSO / "GSE214373" / "resultados" / "resultados.json", encoding="utf-8") as fh:
        salvo = json.load(fh)["componentes_por_doador"]["56093"]["media_z_up"]
    assert v == pytest.approx(salvo, abs=1e-12)
    return v


@pytest.fixture(scope="module")
def rel():
    return relatorio()


def test_emendas_inalteradas_desde_o_commit_anterior_ao_download(rel):
    i = rel.index("## Emendas ao plano")
    j = rel.index("\n## ", i + 5)
    assert hashlib.sha256(rel[i:j].strip().encode("utf-8")).hexdigest() == SHA_BLOCO_EMENDAS
    assert rel.index("## Emendas ao plano") < rel.index("## Desvios e notas depois do download (2026-12-15)")
    assert "`99e2dbc`" in rel and "`9e58ad4`" in rel


def test_tar_e_pseudobulk_versionado():
    with open(BASE / "dados" / "MANIFESTO.tsv", newline="", encoding="utf-8") as fh:
        linhas = {r["arquivo"]: r for r in csv.DictReader(fh, delimiter="\t")}
    tar = linhas["GSE214374_processed_data_files.tar.gz"]
    assert tar["sha256"] == SHA_TAR and tar["versionado"] == "nao" and int(tar["bytes"]) == 69133912
    assert int(tar["bytes"]) <= 100 * 1024 * 1024                 # plano: parar se > 100 MB
    pb = BASE / "dados" / "GSE214374_pseudobulk_contagens.tsv.gz"
    assert sha(pb) == SHA_PSEUDOBULK and pb.stat().st_size <= 10 * 1024 * 1024
    estrutura = json.loads((BASE / "resultados" / "estrutura_tar.json").read_text(encoding="utf-8"))
    assert estrutura["tar_sha256"] == SHA_TAR and estrutura["n_arquivos"] == 78
    assert estrutura["rotulo_tipo_celular_por_nucleo"] is False
    assert "sample" in estrutura["colunas_metadados_por_nucleo"]
    assert not any("type" in c or "cluster" in c or "celltype" in c
                   for c in estrutura["colunas_metadados_por_nucleo"])
    ids, nomes, doadores, cont = analise.le_pseudobulk()
    assert cont.shape == (61552, 26) == (estrutura["n_genes"], 26)
    assert len(set(ids)) == len(ids) and all(i.startswith("ENSG") and "." not in i for i in ids)
    assert cont.min() >= 0
    with open(BASE / "resultados" / "nucleos_por_doador.tsv", newline="", encoding="utf-8") as fh:
        nuc = {r["doador"]: r for r in csv.DictReader(fh, delimiter="\t")}
    assert sum(int(r["n_nucleos"]) for r in nuc.values()) == estrutura["n_nucleos"] == 44717
    for k, d in enumerate(doadores):
        r = nuc[d]
        assert int(cont[:, k].sum()) == int(r["contagens_totais"])
        assert int((cont[:, k] > 0).sum()) == int(r["genes_detectados"])
        assert int(r["n_nucleos"]) == int(r["nucleos_soma_igual_tscp"]) == int(r["nucleos_genes_igual_gene_count"])
        assert int(r["n_nucleos"]) == sum(int(r[f"nucleos_s{i}"]) for i in range(1, 7))
        assert r["zeros_explicitos"] == "1"


# Tolerância relativa para floats no JSON salvo. O recálculo não é idêntico bit a
# bit entre máquinas: em 16/12/2026 (run 49792756608, commit 74047c4) o mesmo
# código deu t = 1.3003249203410487 no runner do CI e 1.3003249203410485 no JSON
# salvo, diferença no último dígito (~1e-16 relativo). A comparação byte a byte
# virou CI vermelho sem nenhum número ter mudado. 1e-12 continua pegando qualquer
# mudança real de resultado e é a mesma ordem usada contra o PR 2 (abs=1e-12).
REL_FLOAT = 1e-12


def _iguais(salvo, novo, caminho="$"):
    """Mesma estrutura, mesma ordem de chaves, mesmos tipos; strings, ints e bools
    exatos; floats dentro de REL_FLOAT. Devolve a lista de divergências."""
    if type(salvo) is not type(novo):
        if {type(salvo), type(novo)} == {int, float}:     # 2.0 salvo como 2, ou vice-versa
            return [f"{caminho}: int/float ({salvo!r} vs {novo!r})"]
        return [f"{caminho}: tipo {type(salvo).__name__} vs {type(novo).__name__}"]
    if isinstance(salvo, dict):
        if list(salvo) != list(novo):
            return [f"{caminho}: chaves {list(salvo)} vs {list(novo)}"]
        return [d for k in salvo for d in _iguais(salvo[k], novo[k], f"{caminho}.{k}")]
    if isinstance(salvo, list):
        if len(salvo) != len(novo):
            return [f"{caminho}: {len(salvo)} vs {len(novo)} itens"]
        return [d for i, (a, b) in enumerate(zip(salvo, novo)) for d in _iguais(a, b, f"{caminho}[{i}]")]
    if isinstance(salvo, float):
        ok = math.isclose(salvo, novo, rel_tol=REL_FLOAT, abs_tol=0.0)   # inf só bate com inf; nan nunca
        return [] if ok else [f"{caminho}: {salvo!r} vs {novo!r}"]
    return [] if salvo == novo else [f"{caminho}: {salvo!r} vs {novo!r}"]


def test_resultados_versionados_iguais_ao_recalculo(recalculo):
    out, _, _, _ = recalculo
    texto = (BASE / "resultados" / "resultados.json").read_text(encoding="utf-8")
    salvo = json.loads(texto)
    # o JSON inteiro: estrutura, ordem, textos e inteiros exatos; floats até REL_FLOAT
    novo = json.loads(json.dumps(out, ensure_ascii=False))
    divergencias = _iguais(salvo, novo)
    assert not divergencias, "resultados.json diverge do recálculo:\n" + "\n".join(divergencias[:20])
    assert texto == json.dumps(salvo, indent=1, ensure_ascii=False) + "\n"   # formato canônico
    with open(BASE / "resultados" / "escores_por_doador.tsv", newline="", encoding="utf-8") as fh:
        linhas = list(csv.DictReader(fh, delimiter="\t"))
    assert len(linhas) == 26
    for r in linhas:
        v = out["escores"][r["doador"]] if r["uso"] == "primario" else out["biopsias"][r["doador"]]["escore"]
        assert float(r["escore"]) == pytest.approx(v, abs=5e-7)


def test_script_pr2_fixado():
    assert sha(CENSO / "GSE214373" / "scripts" / "analise.py") == SHA_SCRIPT_PR2
    assert analise.SHA[analise.SCRIPT_PR2] == SHA_SCRIPT_PR2


def test_desenho_unidade_e_paradas(recalculo):
    out, mapa, man, usados = recalculo
    assert (out["n_sCJD"], out["n_controle"]) == (10, 10)
    assert len(out["doadores_biopsia"]) == 6
    assert len(set(out["doadores_post_mortem"]) | set(out["doadores_biopsia"])) == 26
    # paradas não acionadas: ausentes <= 20% e nenhum componente vazio
    assert out["ausentes"] == ["FLJ20489"] and out["frac_ausente"] < analise.LIMITE_AUSENTES
    assert out["variancia_zero"] == []
    assert (out["n_usados"], out["n_up_usados"], out["n_down_usados"]) == (110, 93, 17) and len(usados) == 110
    for t, r in out["familia"].items():
        assert r["n_up"] > 0 and r["n_down"] > 0, t
    assert len(out["via_sinonimo"]) == 10 and out["simbolo_com_mais_de_um_geneid"] == []
    assert out["qc"]["pseudobulk_igual_nucleos"] is True


def test_paradas_disparam():
    """As duas paradas existem de fato no código (emenda F5 e regra dos 20%)."""
    assert issubclass(analise.Parada, SystemExit)
    fonte = (BASE / "scripts" / "analise.py").read_text(encoding="utf-8")
    assert "if frac_ausente > LIMITE_AUSENTES:" in fonte
    assert "if not up.any() or not down.any():" in fonte
    assert "if not (m & up).any() or not (m & down).any():" in fonte


def test_primario_recalculado(recalculo):
    out, _, _, _ = recalculo
    p = out["primario"]
    assert p["diff"] == pytest.approx(0.720, abs=5e-4)
    assert 0 < p["ic_inf"] < p["ic_sup"]
    assert p["concorda"] is True                              # regra de decisão do plano
    assert p["n_perm"] == 184756
    assert out["mde_dp"] == pytest.approx(1.32, abs=0.01)     # plano: ~1,32 DP
    assert p["tost_passou"] is False and p["mde_menor_que_delta"] is False
    assert p["d"] < out["mde_dp"]


def test_segunda_rota_estatistica(recalculo):
    out, _, _, _ = recalculo
    pm = out["doadores_post_mortem"]
    s = np.array([out["escores"][d] for d in pm])
    x, y = s[:10], s[10:]
    w = estat1.welch(x, y)
    p = out["primario"]
    for k in ("diff", "ic_inf", "ic_sup", "p"):
        assert w[k] == pytest.approx(p[k], abs=1e-6), k
    assert estat1.permutacao_exata(x, y)[0] == pytest.approx(p["p_perm"], abs=1e-12)
    assert estat1.mde_t_ind(10, 10) == pytest.approx(out["mde_dp"], abs=1e-3)
    assert estat1.tost_welch(x, y, p["tost_delta_escala"]) == pytest.approx(p["tost_p"], abs=1e-6)
    assert estat1.sd_combinado(x, y) == pytest.approx(p["sd_combinado"], abs=1e-12)
    assert list(estat1.bh([out["familia"][t]["p"] for t in analise.TERMOS])) == pytest.approx(
        [out["familia"][t]["q"] for t in analise.TERMOS], abs=1e-12)


def test_permutacao_t_welch_vetorizada(recalculo):
    out, _, _, _ = recalculo
    pm = out["doadores_post_mortem"]
    s = np.array([out["escores"][d] for d in pm])
    pv, idx, t = analise.permutacao_exata_t_welch_vet(s[:10], s[10:])
    assert pv == out["primario"]["p_perm_t_welch_descritivo"] and len(idx) == 184756
    rng = np.random.default_rng(20261215)
    for k in rng.choice(len(idx), 300, replace=False):
        m = np.zeros(20, bool)
        m[idx[k]] = True
        assert t[k] == pytest.approx(abs(stats.ttest_ind(s[m], s[~m], equal_var=False).statistic), rel=1e-9)


def test_segunda_rota_do_escore(recalculo):
    """Escore recalculado sem as funções do PR 2: genes_mapeados.tsv → soma de ENSG → CPM → z → escore."""
    out, _, man, _ = recalculo
    with gzip.open(BASE / "dados" / "GSE214374_pseudobulk_contagens.tsv.gz", "rt", encoding="utf-8") as fh:
        r = csv.reader(fh, delimiter="\t")
        cab = next(r)[2:]
        linhas = {row[0]: np.array(row[2:], dtype=float) for row in r}
    lib = np.sum(list(linhas.values()), axis=0)
    with open(BASE / "resultados" / "genes_mapeados.tsv", newline="", encoding="utf-8") as fh:
        mp = [g for g in csv.DictReader(fh, delimiter="\t") if g["status"] == "presente"]
    with open(CENSO / "GSE124571" / "resultados" / "assinatura_congelada.tsv", newline="", encoding="utf-8") as fh:
        direcao = {g["gene"]: g["direcao"] for g in csv.DictReader(fh, delimiter="\t")}
    pm = out["doadores_post_mortem"]
    cols = [cab.index(d) for d in pm]
    expr = np.array([np.log2(sum(linhas[e] for e in g["ensg"].split(";")) / lib * 1e6 + 1)[cols] for g in mp])
    z = (expr - expr.mean(axis=1, keepdims=True)) / expr.std(axis=1, ddof=1, keepdims=True)
    up = np.array([direcao[g["gene"]] == "up" for g in mp])
    esc = z[up].mean(axis=0) - z[~up].mean(axis=0)
    assert len(mp) == 110
    for d, v in zip(pm, esc):
        assert v == pytest.approx(out["escores"][d], abs=1e-10), d
    c = out["componentes_por_doador"]
    for k, d in enumerate(pm):
        assert c[d]["media_z_up"] == pytest.approx(z[up, k].mean(), abs=1e-10)
        assert out["escores"][d] == pytest.approx(c[d]["media_z_up"] - c[d]["media_z_down"], abs=1e-12)


def test_relatorio_traz_os_numeros_recalculados(recalculo, rel):
    out, _, _, _ = recalculo
    p = out["primario"]
    esperados = [
        f"+{fmt(p['diff'], 3)} (d = {fmt(p['d'], 2)})",
        f"[{fmt(p['ic_inf'], 3)}; {fmt(p['ic_sup'], 3)}]",
        f"p = {fmt(p['p'], 4)} (Welch); p = {fmt(p['p_perm'], 4)} (permutação exata)",
        f"t = {fmt(p['t'], 3)}; gl = {fmt(p['gl'], 2)}; p = {fmt(p['p'], 4)} (Welch bilateral)",
        f"diferença de médias, estatística fixada no plano): p = {fmt(p['p_perm'], 4)}",
        f"também dá p = {fmt(p['p_perm_t_welch_descritivo'], 4)}",
        f"d = {fmt(p['d'], 2)} (DP combinado = {fmt(p['sd_combinado'], 3)})",
        f"= **{fmt(out['mde_dp'], 3)} DP** ({fmt(p['mde_escala'], 3)} em unidades de escore)",
        f"MDE = {fmt(out['mde_dp'], 3)} DP |",
        f"±0,8 × DP combinado = ±{fmt(p['tost_delta_escala'], 3)}): p = {fmt(p['tost_p'], 3)}, **não passou**",
        f"IC de {fmt(p['ic_inf'], 2)} a {fmt(p['ic_sup'], 2)}",
    ]
    for e in esperados:
        assert e in rel, e
    pm = out["doadores_post_mortem"]
    sc = sorted(pm[:10], key=lambda d: -out["escores"][d])
    assert "; ".join(f"{d} {fmt(out['escores'][d], 3)}" for d in sc) in rel
    ct = [out["escores"][d] for d in pm[10:]]
    assert f"Controles de {fmt(min(ct), 3)} a {fmt(max(ct), 3)}." in rel
    assert f"sCJD de {fmt(min(out['escores'][d] for d in pm[:10]), 3)} a {fmt(max(out['escores'][d] for d in pm[:10]), 3)}" in rel


def test_relatorio_familia_e_sensibilidades(recalculo, rel):
    out, _, _, _ = recalculo
    nomes = {"endossomo": "endossomo", "lisossomo": "lisossomo", "exossomo_extracelular": "exossomo extracelular"}
    for t, r in out["familia"].items():
        linha = (f"| {nomes[t]} | {r['n_genes']} ({r['n_up']}/{r['n_down']}) | +{fmt(r['diff'], 3)} | "
                 f"[{fmt(r['ic_inf'], 3)}; {fmt(r['ic_sup'], 3)}] | {fmt(r['p'], 4)} | {fmt(r['q'], 4)} | {fmt(r['d'], 2)} | "
                 f"{fmt(r['mde_dp'], 3)} DP |")
        assert linha in rel, linha
        assert f"q = {fmt(r['q'], 4)}" in rel
    mdes = {round(r["mde_dp"], 12) for r in out["familia"].values()}
    assert mdes == {round(out["mde_dp"], 12)}
    leitura = {"endossomo": "Não detectado", "lisossomo": "Detectado após BH", "exossomo_extracelular": "Detectado após BH"}
    for t_, r in out["familia"].items():
        assert f"| q = {fmt(r['q'], 4)} | {leitura[t_]}; MDE = {fmt(r['mde_dp'], 3)} DP |" in rel, t_
    assert f"endossomo não (não detectado; MDE = {fmt(out['mde_dp'], 3)} DP)" in rel
    q = {t: r["q"] for t, r in out["familia"].items()}
    assert q["lisossomo"] < 0.05 and q["exossomo_extracelular"] < 0.05 and q["endossomo"] > 0.05
    s1 = out["sensibilidades"]["s1_so_up"]
    assert (f"Δ = +{fmt(s1['diff'], 3)}; IC 95% [{fmt(s1['ic_inf'], 3)}; {fmt(s1['ic_sup'], 3)}]; "
            f"p = {fmt(s1['p'], 4)}; d = {fmt(s1['d'], 2)}") in rel
    assert s1["ic_inf"] < 0 < s1["ic_sup"]
    c = out["componentes_por_doador"]
    pm = out["doadores_post_mortem"]
    dn = np.mean([c[d]["media_z_down"] for d in pm[:10]]) - np.mean([c[d]["media_z_down"] for d in pm[10:]])
    assert dn == pytest.approx(s1["diff"] - out["primario"]["diff"], abs=1e-12)
    assert f"fica {fmt(-dn, 3)} menor em sCJD" in rel
    assert f"responde por +{fmt(-dn, 3)} dos +{fmt(out['primario']['diff'], 3)}" in rel
    assert out["sensibilidades"]["s3_composicao"]["realizada"] is False
    assert "3. **Composição: não realizada.**" in rel


def test_sensibilidade2_e_mde(recalculo, rel):
    """MQO grupo + sexo + idade; MDE do coeficiente por outra rota (TTestPower com nobs = gl + 1)."""
    from statsmodels.stats.power import TTestPower
    out, _, man, _ = recalculo
    r = out["sensibilidades"]["s2_ajuste_sexo_idade"]
    pm = out["doadores_post_mortem"]
    X = np.column_stack([np.ones(20), [man[d]["sCJD"] for d in pm], [man[d]["sexo"] == "M" for d in pm],
                         [man[d]["idade"] for d in pm]]).astype(float)
    gl = X.shape[0] - X.shape[1]
    assert gl == r["gl"] == 16
    y = np.array([out["escores"][d] for d in pm])
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    assert beta[1] == pytest.approx(r["coef"], abs=1e-10)
    c = np.linalg.inv(X.T @ X)[1, 1]
    e = TTestPower().solve_power(effect_size=None, nobs=gl + 1, alpha=0.05, power=0.80, alternative="two-sided")
    assert r["mde_dp_residual"] == pytest.approx(e * np.sqrt(gl + 1) * np.sqrt(c), rel=1e-5)
    assert r["mde_dp_residual"] > out["mde_dp"]
    assert r["ic_inf"] < 0 < r["ic_sup"]
    assert (f"coeficiente do grupo +{fmt(r['coef'], 3)}; IC 95% [{fmt(r['ic_inf'], 3)}; {fmt(r['ic_sup'], 3)}]; "
            f"p = {fmt(r['p'], 4)}; gl = {r['gl']}") in rel
    assert (f"O MDE do coeficiente com este desenho é {fmt(r['mde_dp_residual'], 3)} DP residual") in rel
    assert f"Com o DP residual estimado ({fmt(r['dp_residual'], 3)}), dá {fmt(r['mde_escala'], 3)}" in rel
    ach = (BASE / "ACHADOS.md").read_text(encoding="utf-8")
    assert f"O MDE do coeficiente é {fmt(r['mde_dp_residual'], 3)} DP residual, contra {fmt(out['mde_dp'], 3)} DP no primário." in ach


def test_descritivo_biopsias_e_concordancia(recalculo, rel):
    out, _, _, _ = recalculo
    b = out["biopsias"]
    s = "; ".join(f"{d} {fmt(b[d]['escore'], 3)}" for d in sorted(b) if b[d]["grupo"] == "sCJD")
    c = "; ".join(f"{d} {fmt(b[d]['escore'], 3)}" for d in sorted(b) if b[d]["grupo"] == "controle")
    assert f"  - sCJD: {s};" in rel and f"  - controles: {c}." in rel
    with open(CENSO / "GSE214373" / "resultados" / "escores_por_doador.tsv", newline="", encoding="utf-8") as fh:
        e2 = {r["doador"]: float(r["escore"]) for r in csv.DictReader(fh, delimiter="\t")}
    comum = [d for d in out["doadores_post_mortem"] if d in e2]
    assert len(comum) == 14
    r = stats.pearsonr([out["escores"][d] for d in comum], [e2[d] for d in comum])[0]
    assert r == pytest.approx(out["concordancia_pr2"]["pearson_r"], abs=1e-12)
    assert f"Pearson r = {fmt(r, 3)}" in rel and f"r = {fmt(r, 3)}" in rel


def test_d1_pocos_manifesto_vs_nucleos(recalculo, rel):
    out, _, man, _ = recalculo
    with open(BASE / "resultados" / "nucleos_por_doador.tsv", newline="", encoding="utf-8") as fh:
        nuc = {r["doador"]: r for r in csv.DictReader(fh, delimiter="\t")}
    discord = [d for d in nuc if sorted(pocos(nuc[d]["well_location_manifesto"]))
               != sorted(nuc[d]["pocos_bc1_nucleos"].split(";"))]
    assert sorted(discord) == sorted(out["qc"]["pocos_manifesto_discordantes"])
    assert len(discord) == 23 and set(nuc) - set(discord) == {"12499", "16602", "21843"}
    pm = out["doadores_post_mortem"]
    w = {d: int(nuc[d]["n_pocos_bc1_nucleos"]) for d in nuc}
    assert {w[d] for d in pm[:10]} == {2} and {w[d] for d in pm[10:]} == {1}
    assert {w[d] for d in out["doadores_biopsia"]} == {3}
    assert out["qc"]["pocos_por_grupo_nucleos"] == {"sCJD": 20, "controle": 10}
    todos = [p for d in nuc for p in nuc[d]["pocos_bc1_nucleos"].split(";")]
    assert len(todos) == len(set(todos)) == 48
    assert "diverge do `bc1_well` dos metadados por núcleo em 23 dos 26 doadores" in rel
    ach = (BASE / "ACHADOS.md").read_text(encoding="utf-8")
    assert "Os poços divergem em 23 dos 26 doadores. Só as 3 biópsias sCJD (A1–A9) batem." in ach
    assert "São 20 contra 10." in ach
    # 2ª revisão independente: os inteiros do D1-1 também vêm dos arquivos
    assert (f"Cada post-mortem sCJD ocupa {w[pm[0]]} poços e cada controle, {w[pm[-1]]}. "
            f"São {2 * 10} contra {1 * 10}.") in ach
    chave = lambda p: (p[0], int(p[1:]))
    faixa = {}
    for g in ("biopsia_sCJD", "biopsia_controle", "pm_sCJD", "pm_controle"):
        ws = sorted((p for d in nuc if nuc[d]["grupo"] == g for p in nuc[d]["pocos_bc1_nucleos"].split(";")), key=chave)
        faixa[g] = f"{ws[0]}–{ws[-1]}"
    ordem = sorted(todos, key=chave)
    assert [ordem[0], ordem[-1]] == ["A1", "D12"]
    # a fonte de cada lista também é conferida: a ordem da placa vem dos núcleos (bc1_well), a dos poços
    # 3/2 vem do manifesto (Well location); trocar "Pelos núcleos" por "Pelo manifesto" falha
    assert (f"  - Pelos núcleos, a placa segue esta ordem: "
            f"biópsias sCJD ({faixa['biopsia_sCJD']}), biópsias controle ({faixa['biopsia_controle']}), "
            f"post-mortem sCJD ({faixa['pm_sCJD']}) e post-mortem controles ({faixa['pm_controle']})") in ach
    nm = {d: len(pocos(nuc[d]["well_location_manifesto"])) for d in nuc}
    tres = [d for d in pm[:10] if nm[d] == 3]
    dois = [d for d in pm[10:] if nm[d] == 2]
    # no manifesto, os outros sCJD têm 2 poços e os outros controles, 1: os listados são as exceções
    assert len(tres) == len(dois) == 3
    assert all(nm[d] == 2 for d in pm[:10] if d not in tres) and all(nm[d] == 1 for d in pm[10:] if d not in dois)
    assert (f"  - O manifesto lista os doadores em outra ordem, com 3 poços para {tres[0]}, {tres[1]} e {tres[2]}, e 2 para {dois[0]}, {dois[1]} e {dois[2]}.") in ach
    m_s, m_c = sum(nm[d] for d in pm[:10]), sum(nm[d] for d in pm[10:])
    assert f"A Emenda D contou os poços pelo manifesto ({m_s} contra {m_c}). A contagem pelos núcleos é 20 contra 10." in ach


def test_d1_sexo_56943(recalculo, rel):
    out, _, man, _ = recalculo
    sx = out["qc"]["sexo"]
    assert out["qc"]["sexo_discordantes"] == ["56943"]
    assert sx["56943"]["declarado"] == "M" and sx["56943"]["inferido"] == "F"
    dif = {d: v["y_log2cpm"] - v["xist_log2cpm"] for d, v in sx.items()}
    h = [dif[d] for d in sx if sx[d]["declarado"] == "M" and d != "56943"]
    m = [dif[d] for d in sx if sx[d]["declarado"] == "F"]
    assert (len(h), len(m)) == (12, 13)
    trecho = (f"XIST {fmt(sx['56943']['xist_log2cpm'], 2)} e genes do Y {fmt(sx['56943']['y_log2cpm'], 2)} log2(CPM + 1)")
    assert trecho in rel
    assert f"Y − XIST vai de +{fmt(min(h), 2)} a +{fmt(max(h), 2)}; nas mulheres, de {fmt(max(m), 2)} a {fmt(min(m), 2)}" in rel
    xh = max(sx[d]["xist_log2cpm"] for d in sx if sx[d]["declarado"] == "M" and d != "56943")
    ym = max(sx[d]["y_log2cpm"] for d in sx if sx[d]["declarado"] == "F")
    xm = min(sx[d]["xist_log2cpm"] for d in sx if sx[d]["declarado"] == "F")
    yh = min(sx[d]["y_log2cpm"] for d in sx if sx[d]["declarado"] == "M" and d != "56943")
    a = sx["56943"]
    assert xh < a["xist_log2cpm"] < xm and ym < a["y_log2cpm"] < yh
    outros = [d for d in sx if d != "56943" and sx[d]["xist_log2cpm"] > xh and sx[d]["y_log2cpm"] > ym]
    assert outros == []
    criterio = (f"É o único doador com os dois sinais: XIST acima do maior valor dos outros homens ({fmt(xh, 2)}) e Y "
                f"acima do maior valor das mulheres ({fmt(ym, 2)}). Os dois valores são intermediários: o XIST fica "
                f"abaixo do menor das mulheres ({fmt(xm, 2)}), e o Y abaixo do menor dos outros homens ({fmt(yh, 2)}).")
    assert criterio in rel
    ach = (BASE / "ACHADOS.md").read_text(encoding="utf-8")
    assert criterio in ach
    assert f"a média de {len(analise.GENES_SEXO_Y)} genes do Y" in ach
    assert f"Nos outros 12 homens, Y − XIST vai de +{fmt(min(h), 2)} a +{fmt(max(h), 2)}. Nas 13 mulheres" in ach
    with open(BASE / "resultados" / "nucleos_por_doador.tsv", newline="", encoding="utf-8") as fh:
        tot = {r["doador"]: int(r["contagens_totais"]) for r in csv.DictReader(fh, delimiter="\t")}
    assert min(tot, key=tot.get) == "56943" and f"({milhar(tot['56943'])})" in ach


def test_d1_material_e_complexidade(recalculo, rel, up_56093_pr2):
    out, _, _, _ = recalculo
    q = out["qc"]
    for chave in ("n_nucleos", "contagens_totais", "genes_detectados"):
        a, b = q[chave]["mediana_sCJD"], q[chave]["mediana_controle"]
        fa = milhar(a, 0 if a == int(a) else 1)
        fb = milhar(b, 0 if b == int(b) else 1)
        assert f"mediana de {fa} contra {fb}" in rel, chave
    assert q["n_nucleos"]["mediana_sCJD"] > q["n_nucleos"]["mediana_controle"]
    assert q["contagens_totais"]["mediana_sCJD"] < q["contagens_totais"]["mediana_controle"]
    assert q["genes_detectados"]["mediana_sCJD"] < q["genes_detectados"]["mediana_controle"]
    c = out["componentes_por_doador"]
    pm = out["doadores_post_mortem"]
    outros_s = [c[d]["media_z_down"] for d in pm[:10] if d != "53846"]
    outros_c = [c[d]["media_z_down"] for d in pm[10:]]
    assert min(c, key=lambda d: c[d]["media_z_down"]) == "53846"
    assert (f"O componente down de 53846 vale {fmt(c['53846']['media_z_down'], 3)}. Nos outros sCJD ele vai de "
            f"{fmt(min(outros_s), 3)} a {fmt(max(outros_s), 3)}, e nos controles de {fmt(min(outros_c), 3)} a "
            f"{fmt(max(outros_c), 3)}.") in rel
    assert (f"O doador 56093, cujo componente up era {fmt(up_56093_pr2, 3)} no bulk do PR 2, tem aqui "
            f"+{fmt(c['56093']['media_z_up'], 3)}.") in rel


def test_decomposicao_up_down_do_primario(recalculo, rel):
    out, _, _, _ = recalculo
    c = out["componentes_por_doador"]
    pm = out["doadores_post_mortem"]
    s, k = pm[:10], pm[10:]
    d_up = np.mean([c[d]["media_z_up"] for d in s]) - np.mean([c[d]["media_z_up"] for d in k])
    d_down = np.mean([c[d]["media_z_down"] for d in s]) - np.mean([c[d]["media_z_down"] for d in k])
    delta = out["primario"]["diff"]
    assert abs((d_up - d_down) - delta) < 1e-12
    assert abs(d_up - out["sensibilidades"]["s1_so_up"]["diff"]) < 1e-12
    assert d_down < 0 and -d_down > d_up > 0
    assert (f"A média dos z down é {fmt(-d_down, 3)} menor em sCJD, e isso responde por +{fmt(-d_down, 3)} "
            f"dos +{fmt(delta, 3)}. O componente up responde pelos +{fmt(d_up, 3)} restantes") in rel
    ach = (BASE / "ACHADOS.md").read_text(encoding="utf-8")
    assert f"a média dos z down é {fmt(-d_down, 3)} menor em sCJD, o que responde por +{fmt(-d_down, 3)} dos +{fmt(delta, 3)}" in ach


def test_limite_controles_e_revisao_por_ia(rel):
    with gzip.open(BASE / "dados" / "GSE214374_series_matrix.txt.gz", "rt", encoding="utf-8") as fh:
        serie = fh.read()
    assert "low-level AD pathology or pathological ageing" in serie
    assert '"low-level AD pathology or pathological ageing" (Queen Square Brain Bank)' in rel
    assert "Queen Square Brain Bank" in serie
    assert "foi feita por um subagente de IA em contexto limpo, não por uma pessoa" in rel


def test_achados_todo_numero_recalculado(recalculo, up_56093_pr2):
    """Revisão do CodeRabbit no PR 3b: cada número decimal ou com separador de milhar do
    ACHADOS.md tem de ser um valor recalculado aqui. Trocar +0,501 por +9,501 falha."""
    out, _, _, _ = recalculo
    ach = (BASE / "ACHADOS.md").read_text(encoding="utf-8")
    p, r2 = out["primario"], out["sensibilidades"]["s2_ajuste_sexo_idade"]
    c, pm = out["componentes_por_doador"], out["doadores_post_mortem"]
    sx, q = out["qc"]["sexo"], out["qc"]
    esperado = set()
    add = lambda v, nd, sinal=False: esperado.update({fmt(v, nd), ("+" if v >= 0 else "") + fmt(v, nd)} if sinal
                                                      else {fmt(v, nd)})
    # primário, sensibilidade 2 e MDE (TE-1)
    for v in (p["diff"], p["ic_inf"], p["ic_sup"], r2["coef"], r2["ic_inf"], r2["ic_sup"]):
        add(v, 3, True)
    add(r2["mde_dp_residual"], 3); add(out["mde_dp"], 3)
    assert f"o coeficiente do grupo é +{fmt(r2['coef'], 3)}, com IC [{fmt(r2['ic_inf'], 3)}; {fmt(r2['ic_sup'], 3)}]" in ach
    assert f"Δ = +{fmt(p['diff'], 3)}, IC [{fmt(p['ic_inf'], 3)}; {fmt(p['ic_sup'], 3)}]" in ach
    # componentes (D2-1, D2-3)
    d_dn = np.mean([c[d]["media_z_down"] for d in pm[:10]]) - np.mean([c[d]["media_z_down"] for d in pm[10:]])
    add(-d_dn, 3, True); add(p["diff"], 3, True)
    outros = [c[d]["media_z_down"] for d in pm if d != "53846"]
    for v in (c["53846"]["media_z_down"], min(outros), max(outros), c["56093"]["media_z_up"]):
        add(v, 3, True)
    assert (f"O componente down de 53846 vale {fmt(c['53846']['media_z_down'], 3)}, e nos outros doadores fica entre "
            f"{fmt(min(outros), 3)} e {fmt(max(outros), 3)}") in ach
    up_pr2 = up_56093_pr2
    add(up_pr2, 3, True)
    assert (f"o componente up de 56093 era {fmt(up_pr2, 3)} no bulk do PR 2 e aqui é "
            f"+{fmt(c['56093']['media_z_up'], 3)}") in ach
    # sexo de 56943 (D1-2)
    hom = [d for d in sx if sx[d]["declarado"] == "M" and d != "56943"]
    mul = [d for d in sx if sx[d]["declarado"] == "F"]
    dif = {d: sx[d]["y_log2cpm"] - sx[d]["xist_log2cpm"] for d in sx}
    for v in (sx["56943"]["xist_log2cpm"], sx["56943"]["y_log2cpm"],
              max(sx[d]["xist_log2cpm"] for d in hom), max(sx[d]["y_log2cpm"] for d in mul),
              min(sx[d]["xist_log2cpm"] for d in mul), min(sx[d]["y_log2cpm"] for d in hom),
              min(dif[d] for d in hom), max(dif[d] for d in hom), max(dif[d] for d in mul), min(dif[d] for d in mul)):
        add(v, 2, True)
    # material e complexidade (D1-3) e contagens de 56943
    for chave in ("n_nucleos", "contagens_totais", "genes_detectados"):
        for lado in ("mediana_sCJD", "mediana_controle"):
            v = q[chave][lado]
            esperado.add(milhar(v, 0 if v == int(v) else 1))
    with open(BASE / "resultados" / "nucleos_por_doador.tsv", newline="", encoding="utf-8") as fh:
        tot = {r["doador"]: int(r["contagens_totais"]) for r in csv.DictReader(fh, delimiter="\t")}
    esperado.add(milhar(tot["56943"]))
    # AUC de idade e PMI (Emenda D, citadas no D1-3)
    s, k = post_mortem()
    esperado.add(fmt(auc([int(r["Age"]) for r in k], [int(r["Age"]) for r in s]), 2))
    esperado.add(fmt(auc([pmi_horas(r["PMI"]) for r in s], [pmi_horas(r["PMI"]) for r in k]), 2))
    with open(BASE / "resultados" / "nucleos_por_doador.tsv", newline="", encoding="utf-8") as fh:
        npocos = {r["doador"]: int(r["n_pocos_bc1_nucleos"]) for r in csv.DictReader(fh, delimiter="\t")}
    assert {npocos[d] for d in pm[:10]} == {2} and {npocos[d] for d in pm[10:]} == {1}
    assert f"poços da 1ª rodada: {npocos[pm[0]]} contra {npocos[pm[-1]]} por doador;" in ach
    # Revisões do CodeRabbit e independente: os blocos "O que diz" inteiros, montados com os valores
    # recalculados e com o referente de cada um (grupo, material, doador). Trocar sCJD e controle,
    # post-mortem e biópsia, idade e PMI, o doador ou "menos" por "mais" faz o teste falhar.
    m = lambda v: milhar(v, 0 if v == int(v) else 1)
    sg = lambda v: ("+" if v >= 0 else "") + fmt(v, 3)
    with open(BASE / "resultados" / "nucleos_por_doador.tsv", newline="", encoding="utf-8") as fh:
        linhas = {r["doador"]: r for r in csv.DictReader(fh, delimiter="\t")}
    for chave in ("n_nucleos", "contagens_totais", "genes_detectados"):  # medianas dos post-mortem, 2ª rota
        assert q[chave]["mediana_sCJD"] == np.median([int(linhas[d][chave]) for d in pm[:10]])
        assert q[chave]["mediana_controle"] == np.median([int(linhas[d][chave]) for d in pm[10:]])
    assert {linhas[d]["grupo"] for d in pm[:10]} == {"pm_sCJD"} and {linhas[d]["grupo"] for d in pm[10:]} == {"pm_controle"}
    bloco_d13 = (
        "- **O que diz** (post-mortem, sCJD contra controles):\n"
        f"  - poços da 1ª rodada: {npocos[pm[0]]} contra {npocos[pm[-1]]} por doador;\n"
        f"  - núcleos: mediana de {m(q['n_nucleos']['mediana_sCJD'])} contra {m(q['n_nucleos']['mediana_controle'])};\n"
        f"  - contagens totais: mediana de {m(q['contagens_totais']['mediana_sCJD'])} contra "
        f"{m(q['contagens_totais']['mediana_controle'])};\n"
        f"  - genes detectados: mediana de {m(q['genes_detectados']['mediana_sCJD'])} contra "
        f"{m(q['genes_detectados']['mediana_controle'])}.\n")
    assert bloco_d13 in ach
    assert (f"Junto com idade (AUC {fmt(auc([int(r['Age']) for r in k], [int(r['Age']) for r in s]), 2)}) e PMI (AUC "
            f"{fmt(auc([pmi_horas(r['PMI']) for r in s], [pmi_horas(r['PMI']) for r in k]), 2)}), isso impede") in ach
    d = out["qc"]["sexo_discordantes"][0]
    assert out["qc"]["sexo_discordantes"] == [d] and d in pm[:10]
    xh, ym = max(sx[h]["xist_log2cpm"] for h in hom), max(sx[w]["y_log2cpm"] for w in mul)
    xm, yh = min(sx[w]["xist_log2cpm"] for w in mul), min(sx[h]["y_log2cpm"] for h in hom)
    dmin = min(tot, key=tot.get)
    assert dmin == d
    bloco_d12 = (
        f"  - {d} (sCJD post-mortem) é declarado {sx[d]['declarado']} no manifesto.\n"
        f"  - No pseudobulk, XIST = {fmt(sx[d]['xist_log2cpm'], 2)} e a média de {len(analise.GENES_SEXO_Y)} genes "
        f"do Y = {fmt(sx[d]['y_log2cpm'], 2)}, em log2(CPM + 1). É o único doador com os dois sinais: XIST acima do "
        f"maior valor dos outros homens ({fmt(xh, 2)}) e Y acima do maior valor das mulheres ({fmt(ym, 2)}). Os dois "
        f"valores são intermediários: o XIST fica abaixo do menor das mulheres ({fmt(xm, 2)}), e o Y abaixo do menor "
        f"dos outros homens ({fmt(yh, 2)}).\n"
        f"  - Nos outros {len(hom)} homens, Y − XIST vai de +{fmt(min(dif[h] for h in hom), 2)} a "
        f"+{fmt(max(dif[h] for h in hom), 2)}. Nas {len(mul)} mulheres, vai de {fmt(max(dif[w] for w in mul), 2)} a "
        f"{fmt(min(dif[w] for w in mul), 2)}.\n"
        f"  - {dmin} é também o doador com menos contagens ({milhar(tot[dmin])}).\n")
    assert bloco_d12 in ach
    assert p["p"] < 0.05 and r2["ic_inf"] < 0 < r2["ic_sup"]
    bloco_te1 = (
        f"  - O primário foi detectado: Δ = {sg(p['diff'])}, IC [{fmt(p['ic_inf'], 3)}; {fmt(p['ic_sup'], 3)}].\n"
        f"  - Com ajuste por sexo e idade (sensibilidade 2), o coeficiente do grupo é {sg(r2['coef'])}, com IC "
        f"[{fmt(r2['ic_inf'], 3)}; {fmt(r2['ic_sup'], 3)}].\n"
        f"  - O MDE do coeficiente é {fmt(r2['mde_dp_residual'], 3)} DP residual, contra {fmt(out['mde_dp'], 3)} DP "
        "no primário.\n"
        "  - Com este desenho, o grupo não se separa da idade.\n")
    assert bloco_te1 in ach
    achados = re.findall(r"[−+]?\d{1,3}(?:\.\d{3})+(?:,\d+)?|[−+]?\d+,\d+", ach)
    assert len(achados) >= 35
    sobra = [n for n in achados if n not in esperado]
    assert not sobra, f"números do ACHADOS.md sem valor recalculado: {sobra}"


def test_atlas_por_doador(recalculo):
    out, _, man, _ = recalculo
    with open(BASE / "ATLAS.tsv", newline="", encoding="utf-8") as fh:
        linhas = list(csv.DictReader(fh, delimiter="\t"))
    with open(CENSO / "ATLAS_METADADOS.tsv", newline="", encoding="utf-8") as fh:
        assert list(linhas[0].keys()) == next(csv.reader(fh, delimiter="\t"))
    assert len(linhas) == 26 and len({r["donor_id"] for r in linhas}) == 26
    assert all(r["donor_id"] == r["independence_group"] == r["sample_id"] for r in linhas)
    assert sum(r["condition"] == "sCJD" for r in linhas) == 13
    assert sum(int(r["n_cells"]) for r in linhas) == 44717
    assert all(r["sha256"] == SHA_TAR for r in linhas)
    assert all(r["age"] == str(man[r["donor_id"]]["idade"]) for r in linhas)
    # Revisão do CodeRabbit: cada linha confere com o registro do próprio doador, não só os totais
    # (trocar condição, sexo, núcleos ou tipo entre dois doadores falha).
    with open(BASE / "resultados" / "nucleos_por_doador.tsv", newline="", encoding="utf-8") as fh:
        nuc = {r["doador"]: r for r in csv.DictReader(fh, delimiter="\t")}
    pm, bio = set(out["doadores_post_mortem"]), set(out["doadores_biopsia"])
    for r in linhas:
        d = r["donor_id"]
        assert r["condition"] == ("sCJD" if man[d]["sCJD"] else "control_nao_sCJD"), d
        assert r["sex"] == man[d]["sexo"], d
        assert int(r["n_cells"]) == int(nuc[d]["n_nucleos"]), d
        cov = dict(kv.split("=", 1) for kv in r["covariates"].split(";") if "=" in kv)
        assert cov["tipo"] == ("post_mortem" if d in pm else "biopsia") and (d in pm) != (d in bio), d
        assert cov["primario"] == ("sim" if d in pm else "nao_descritivo"), d
        assert cov["grupo_manifesto"] == man[d]["grupo_manifesto"].replace(" ", "_"), d
        assert cov["pocos_bc1_nucleos"] == nuc[d]["pocos_bc1_nucleos"].replace(";", ","), d


def test_relatorio_numeros_de_desenho_e_qc(recalculo, rel):
    out, _, man, _ = recalculo
    with open(BASE / "resultados" / "nucleos_por_doador.tsv", newline="", encoding="utf-8") as fh:
        nuc = list(csv.DictReader(fh, delimiter="\t"))
    s6 = [int(r["nucleos_s6"]) for r in nuc]
    resto = [int(r[f"nucleos_s{i}"]) for r in nuc for i in range(1, 6)]
    assert f"A sub-biblioteca s6 tem de {min(s6)} a {max(s6)} núcleos por doador; as demais, de {min(resto)} a {max(resto)}." in rel
    assert f"São {milhar(sum(int(r['n_nucleos']) for r in nuc))} núcleos." in rel
    assert f"Em todos os {milhar(sum(int(r['n_nucleos']) for r in nuc))} núcleos, `sample` é igual ao doador" in rel
    tam = (BASE / "dados" / "GSE214374_pseudobulk_contagens.tsv.gz").stat().st_size
    assert f"versionado ({fmt(tam / 1e6, 2)} MB)" in rel
    assert f"Falta {fmt(100 * out['frac_ausente'], 1)}% da assinatura" in rel
    pm = out["doadores_post_mortem"]
    cont = {(g, x): sum(man[d]["sCJD"] == g and man[d]["sexo"] == x for d in pm) for g in (True, False) for x in "MF"}
    assert (f"sCJD {cont[(True, 'M')]} M / {cont[(True, 'F')]} F e controles "
            f"{cont[(False, 'M')]} M / {cont[(False, 'F')]} F") in rel
    assert f"concorda com o declarado em {26 - len(out['qc']['sexo_discordantes'])} dos 26 doadores" in rel
    estrutura = json.loads((BASE / "resultados" / "estrutura_tar.json").read_text(encoding="utf-8"))
    assert f"As {len(estrutura['colunas_metadados_por_nucleo'])} colunas dos metadados por núcleo" in rel
    tot = {r["doador"]: int(r["contagens_totais"]) for r in nuc if r["grupo"] == "pm_sCJD"}
    dois = sorted(tot, key=tot.get)[:2]
    assert (f"Os dois doadores sCJD com menos contagens são {dois[0]} ({milhar(tot[dois[0]])}) e "
            f"{dois[1]} ({milhar(tot[dois[1]])})") in rel
    fam = out["familia"]
    assert (f"endossomo {fam['endossomo']['n_genes']} ({fam['endossomo']['n_up']} up, {fam['endossomo']['n_down']} down); "
            f"lisossomo {fam['lisossomo']['n_genes']} ({fam['lisossomo']['n_up']} up, {fam['lisossomo']['n_down']} down); "
            f"exossomo extracelular {fam['exossomo_extracelular']['n_genes']} ({fam['exossomo_extracelular']['n_up']} up, "
            f"{fam['exossomo_extracelular']['n_down']} down)") in rel
    assert f"C(20,10) = {milhar(out['primario']['n_perm'])} rearranjos" in rel
