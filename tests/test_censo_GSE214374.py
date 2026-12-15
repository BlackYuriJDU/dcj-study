"""Censo PR 3b — GSE214374: confere o pré-registro e as emendas datadas.

Este arquivo nasce no commit das emendas, antes do download dos dados de
expressão. Ele confere os sha256 do plano, da assinatura, dos metadados
versionados e dos artefatos do PR 2 que o plano lê. Também recalcula a partir
do manifesto versionado os números que as emendas citam. Os testes do primário
entram nos commits seguintes.
"""
import csv
import gzip
import hashlib
import io
from pathlib import Path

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
    baixo = relatorio().lower()
    for termo in ("causa ", "medeia", "mediado por", "biomarcador", "replica a assinatura"):
        assert termo not in baixo, termo
    # "replicação independente" só aparece negada
    assert baixo.count("replicação independente") == baixo.count("não é replicação independente") >= 1
