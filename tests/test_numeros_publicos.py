"""Os números mais lidos do projeto (resumo e tabela de loci do preprint, tabela dos três READMEs) batem, um a um e em ordem, com o
ledger (corpus/numbers.json) e com os relatórios do pipeline.

Por que existe: o ledger guarda o hash do arquivo inteiro, então trocar um p-valor no preprint e rodar `rehash_evidence.py --write`
passava em tudo. Aqui cada número do trecho tem uma origem declarada; número novo, trocado ou removido derruba o teste.
Fora do alcance: o resto do corpo do preprint, a discussão e o PDF."""
import json
import re
from pathlib import Path

import pytest

RAIZ = Path(__file__).resolve().parents[1]
LEDGER = {n["number_id"]: n["value"] for n in json.loads((RAIZ / "corpus/numbers.json").read_text(encoding="utf-8"))["numbers"]}
SUP = str.maketrans("⁻⁰¹²³⁴⁵⁶⁷⁸⁹", "-0123456789")
# publicado com erro e já registrado no CORRECOES.md; ao corrigir o preprint, apagar esta linha
PENDENTE = {"STX6_posterior": 90.5}


def ler(rel):
    return (RAIZ / rel).read_text(encoding="utf-8")


def numeros(txt, virgula_decimal=False):
    txt = re.sub(r"\b(?:rs|GSE|GCST)\d+|\b(?:STX6|GAL3ST1)\b|\bv0\.\d|r² ≥ 0[.,]8", " ", txt)
    txt = re.sub(r"×\s?10([⁻⁰¹²³⁴⁵⁶⁷⁸⁹]+)", lambda m: "e" + m[1].translate(SUP), txt)
    txt = re.sub(r"\b10([⁻⁰¹²³⁴⁵⁶⁷⁸⁹]+)", lambda m: "1e" + m[1].translate(SUP), txt)
    milhar, dec = (r"\.", ",") if virgula_decimal else (",", ".")
    txt = re.sub(rf"(?<=\d){milhar}(?=\d{{3}}(?!\d))", "", txt).replace(dec if virgula_decimal else "\0", ".")
    return [float(x) for x in re.findall(r"(?<![\w.])−?\d+(?:\.\d+)?(?:e-?\d+)?", txt.replace("−", "")) if x]


def L(chave, casas=None):
    v = float(LEDGER[chave].replace(",", ""))
    return v if casas is None else round(v, casas)


def rel(arquivo, padrao, casas=None):
    """Número tirado de um relatório do pipeline; o padrão tem de aparecer e dar um valor só."""
    achados = {m.replace(",", "") for m in re.findall(padrao, ler(f"pipeline/reports/{arquivo}"))}
    assert len(achados) == 1, (arquivo, padrao, achados)
    v = abs(float(achados.pop().replace("−", "-")))
    return v if casas is None else round(v, casas)


def lider(locus):
    return rel("relatorio_finemap_loci.md", rf"## Locus {locus} — lead chr\d+:([\d,]+) ")


META, SUSIE = "relatorio_coloc_meta_stx6.md", "relatorio_coloc_susie_stx6.md"
GWAS = "dcj-gwas:"


def loci(com_posicao):
    out = []
    for g, c in (("PRNP", 20), ("GAL3ST1", 22), ("STX6", 1)):
        out += ([lider(g)] if com_posicao else []) + [L(f"{GWAS}locus:{g}")]
    return out


def resumo_esperado():
    return [*loci(True), L(GWAS + "finemap:rs3747957"), rel("relatorio_finemap_loci.md", r"\| 180,953,853 \| A>G \| 9.74e-09 \| (-[\d.]+) \|"),
            L(GWAS + "qc:lambda_gc"), rel("relatorio_lambda_gc.md", r"Gradiente de λ entre estratos: \*\*([\d.]+)\*\*"),
            PENDENTE.get("STX6_posterior", L(GWAS + "finemap:STX6_posterior")),
            3, 3,                                                                    # "3/3" loci
            rel(META, r"GTEx: 268 e 263; total (2\.156)") * 1000, rel(META, r"eQTL-meta z = -14.37, p = ([\d.e-]+),"),
            rel(META, r"\*\*348/390 \((\d+)%\)"), L(GWAS + "coloc:meta_h4", 2), L(GWAS + "coloc:meta_h4_p12_1e6", 2), 1e-6,
            rel(SUSIE, r"\| 5e-06 \(padrão do coloc.susie\) \| ([\d.]+) \|", 2),
            L("gse140069:raw:89"), L("gse140069:raw:84"), L("gse140069:mirna:tested") - L("gse140069:mirna:estimable"),
            L("gse140069:adjusted:1"), L("gse140069:model:M3"), L("gse140069:model:M4")]


def resumo():
    s = ler("preprint/manuscrito_preprint.md")
    return re.sub(r"chr\d+:", " ", s[s.index("**Results.**"):s.index("**Conclusions.**")])


def test_resumo_do_preprint():
    assert numeros(resumo()) == pytest.approx(resumo_esperado(), rel=1e-9, abs=0)        # sem abs=0, o padrão de 1e-12 engole p-valores
    s = ler("preprint/manuscrito_preprint.md")
    s = s[s.index("**Results.**"):s.index("**Conclusions.**")]
    assert re.findall(r"chr\d+|rs\d+|GSE\d+|v0\.\d", s) == ["chr20", "chr22", "chr1", "rs3747957", "GSE140069", "v0.4"]


def test_pendencia_do_preprint_esta_registrada():
    assert PENDENTE["STX6_posterior"] != L(GWAS + "finemap:STX6_posterior")
    assert "ainda dizem 90,5%" in ler("CORRECOES.md") and "A corrigir na próxima versão do preprint" in ler("CORRECOES.md")


def test_tabela_de_loci_do_preprint():
    s = ler("preprint/manuscrito_preprint.md")
    for g, beta in (("PRNP", 0.219), ("GAL3ST1", 0.169), ("STX6", 0.149)):
        linha = next(x for x in s.splitlines() if x.startswith(f"| {g} | chr"))
        colunas = linha.split("|")
        assert numeros(re.sub(r"chr\d+:", " ", " ".join(colunas[2:5]))) == pytest.approx([lider(g), L(f"{GWAS}locus:{g}"), beta], rel=1e-9, abs=0)
        pos = f"{int(lider(g)):,}"
        assert f"| {pos} |" in ler("pipeline/reports/relatorio_finemap_loci.md")
        assert re.search(rf"\| {pos} \| \S+ \| \S+ \| -{beta} \|", ler("pipeline/reports/relatorio_finemap_loci.md"))


@pytest.mark.parametrize("arquivo, virgula", [("README.md", False), ("README.pt-BR.md", True), ("README.es.md", False)])
def test_tabela_do_readme(arquivo, virgula):
    linhas = [x.split("|") for x in ler(arquivo).splitlines() if x.startswith("| ")]
    i = next(k for k, c in enumerate(linhas) if re.search(r"6[.,]314[.,]492", c[2]))
    # a última linha da tabela (contagem de testes) é escrita e conferida por `make contagem`
    texto = " ".join(c[1] + " " + c[2] for c in linhas[i:i + 7])
    n_v8 = rel(META, r"os n publicados do v8; total (2\.009)") * 1000
    assert numeros(texto, virgula) == pytest.approx([
        L(GWAS + "qc:variant_count"), L(GWAS + "qc:malformed"), 3, 3, *loci(False), L(GWAS + "qc:lambda_gc"),
        rel("relatorio_lambda_gc.md", r"Gradiente de λ entre estratos: \*\*([\d.]+)\*\*"), L(GWAS + "finemap:STX6_posterior"),
        5, n_v8, L(GWAS + "coloc:meta_h4", 2), L(GWAS + "coloc:meta_h4_p12_1e6", 2), 1e-6,
        L("gse160208:deg:441"), L("gse160208:panel:genes") - rel(
            "validacao_cruzada_gse160208_artigo_original.md", r"(\d+) dos 800 genes do painel têm o mesmo valor"), 0.05, L("gse140069:raw:89"), L("gse140069:adjusted:1")], rel=1e-9, abs=0)


def test_o_ataque_que_passava():
    """1,62 → 1,65 no p do PRNP e 0,98 → 0,89: os dois mudam a lista de números do resumo."""
    for a, b in (("1.62×10⁻¹⁵", "1.65×10⁻¹⁵"), ("probability of 0.98", "probability of 0.89")):
        assert resumo().count(a) == 1
        assert numeros(resumo().replace(a, b)) != pytest.approx(resumo_esperado(), rel=1e-9, abs=0)
