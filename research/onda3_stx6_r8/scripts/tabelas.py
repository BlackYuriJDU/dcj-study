"""Escreve nos RELATORIO.md da onda 3 as tabelas tiradas de resultados/*.tsv, entre marcadores
<!-- tabela:NOME --> e <!-- fim:NOME -->. Uso: python3 -I tabelas.py. O teste exige que o texto esteja em dia."""
import csv
import re
from pathlib import Path

ONDA3 = Path(__file__).resolve().parents[1]
VIZ = ONDA3.parent / "onda3_prnp_vizinhos"


def tsv(pasta, nome):
    with open(pasta / "resultados" / nome, encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def br(x, casas=2, sinal=False):
    if x in ("NA", "", None):
        return "—"
    s = f"{float(x):{'+' if sinal else ''}.{casas}f}"
    if float(s) == 0:
        s = s.lstrip("+-")
    return s.replace("-", "−").replace(".", ",")


def bp(x):
    """p com 2 algarismos: 0,013 ou 4,1×10⁻⁵."""
    if x in ("NA", "", None):
        return "—"
    v = float(x)
    if v >= 0.001:
        return f"{v:.2g}".replace(".", ",")
    m, e = f"{v:.1e}".split("e")
    return f"{m.replace('.', ',')}×10⁻{str(abs(int(e))).translate(str.maketrans('0123456789', '⁰¹²³⁴⁵⁶⁷⁸⁹'))}"


def md(cab, linhas):
    return "\n".join(["| " + " | ".join(cab) + " |", "|" + "---|" * len(cab)] + ["| " + " | ".join(l) + " |" for l in linhas])


def ic(r, a="IC95_inf", b="IC95_sup"):
    return f"{br(r[a], 2, True)} a {br(r[b], 2, True)}"


def _pares(txt):
    return "sem conjunto credível" if txt == "NA" else "; ".join(
        f"{br(a)} / {br(b)}" for a, b, _ in (x.split(",") for x in txt.split(";")))


def confirmatorios(p):
    return md(["Teste", "z", "p unicaudal", "p Holm", "efeito em SD (IC 95%)", "coloc.susie PP.H3 / PP.H4", "ABF PP.H3 / PP.H4", "λ LD",
               "Veredito"],
              [[r["teste"], br(r["z"], 2, True), bp(r["p_unicaudal"]), bp(r["p_Holm"]), f"{br(r['b_SD'], 2, True)} ({ic(r)})",
                _pares(r["coloc_susie"]), f"{br(r['abf_H3'])} / {br(r['abf_H4'])}", br(r["lambda_LD"]), f"**{r['veredito']}**"]
               for r in tsv(p, "confirmatorios.tsv")])


def painel(p):
    return md(["Estudo", "Condição", "n", "z risco (rs11586493-G)", "efeito em SD", "q BH", "z rs2331902-A", "efeito em SD", "q BH",
               "coloc.susie PP.H3 / PP.H4", "ABF PP.H3 / PP.H4", "λ LD"],
              [[r["estudo"], r["condicao"], r["n"], br(r["z_risco"], 2, True), br(r["b_risco_SD"], 2, True), bp(r["q_BH_risco"]),
                br(r["z_rs2331902_A"], 2, True), br(r["b_rs2331902_SD"], 2, True), bp(r["q_BH_rs2331902"]), _pares(
                    r["coloc_susie(H3,H4,hit_eQTL)"]), f"{br(r['abf_H3'])} / {br(r['abf_H4'])}", br(r["lambda_LD"])]
               for r in tsv(p, "painel.tsv")])


def plataforma(p):
    return md(["Grupo", "Estudos", "n", "efeito de rs2331902-A em SD (IC 95%)", "z"],
              [[r["grupo"], r["estudos"] or "—", r["n_total"].replace("NA", "—"), f"{br(r['b_SD'], 2, True)} ({ic(r)})", br(r["z"], 2, True)]
               for r in tsv(p, "plataforma_rs2331902.tsv")])


def limite(p):
    return md(["Arquivos", "Comparação", "z do alvo", "pior variante do conjunto (b37)", "z dela", "z condicional mínimo, para qualquer LD",
               "≥ 4?"],
              [[r["release"], r["comparacao"], br(r["z_alvo"], 2, True), r["pior_variante_b37"], br(r["z_pior"]),
                br(r["z_condicional_minimo"]), r["passa_4"]] for r in tsv(p, "limite_sem_ld.tsv")])


def kh(p):
    return md(["Condição", "Codificação dos arquivos do repositório", "variantes", "correlação dos z com o catálogo", "z do alelo de risco no catálogo"],
              [[r["condicao"], r["codificacao_do_repositorio"], r["n_var"], br(r["correlacao_z"], 3, True), br(r["z_risco_catalogo"], 2, True)]
               for r in tsv(p, "kh_orientacao.tsv")])


def microglia(p):
    return md(["Condição", "n", "z do alelo de risco", "p bicaudal", "passa (p < 0,0167)?", "efeito em SD (IC 95%)", "ABF PP.H3 / PP.H4"],
              [[r["condicao"], r["n"], br(r["z_risco"], 2, True), bp(r["p_bicaudal"]), r["passa_Bonferroni3"],
                f"{br(r['b_SD'], 2, True)} ({ic(r)})", f"{br(r['abf_H3'])} / {br(r['abf_H4'])}"] for r in tsv(p, "microglia_ipsc.tsv")])


def meta(p):
    return md(["Gene", "Arquivos", "variantes", "PP.H3 / PP.H4 (p12 10⁻⁵)", "PP.H3 / PP.H4 (p12 10⁻⁶)", "z do alelo de risco na meta"],
              [[r["gene"], r["release"], r["n_var"], f"{br(r['H3_p12_1e-5'], 3)} / {br(r['H4_p12_1e-5'], 3)}",
                f"{br(r['H3_p12_1e-6'], 3)} / {br(r['H4_p12_1e-6'], 3)}", br(r["z_risco_meta"], 2, True)]
               for r in tsv(p, "meta_cerebral_r7_r8.tsv")])


def doadores(p):
    return md(["Par", "Papel", "genes", "ρ médio dos erros (IC 95%)", "genes com ρ > 0"],
              [[r["par"], r["papel"], r["n_genes"], f"{br(r['rho_medio'], 3, True)} ({br(r['IC95_inf'], 3, True)} a {br(r['IC95_sup'], 3, True)})",
                f"{float(r['fracao_genes_rho_positivo']) * 100:.0f}%"] for r in tsv(p, "doadores_em_comum.tsv")])


def genes(p):
    return md(["Tecido", "Gene", "z do alelo T", "p", "efeito em SD (IC 95%)", "coloc com PRNP: PP.H3 / PP.H4", "Classe"],
              [[r["tecido"], r["gene"], br(r["z_T"], 2, True), bp(r["p"]), "—" if r["b_SD"] == "NA" else f"{br(r['b_SD'], 2, True)} ({ic(r)})",
                "—" if r["H3_com_PRNP"] == "NA" else f"{br(r['H3_com_PRNP'])} / {br(r['H4_com_PRNP'])}", r["classe"] or "controle positivo"]
               for r in tsv(p, "genes.tsv") if r["gene"]])


def transcritos(p):
    return md(["Método", "Traço", "variantes", "z do alelo T", "p", "efeito em SD", "coloc com o gene: PP.H3 / PP.H4"],
              [[r["metodo"], f"`{r['traco']}`", r["n_var"], br(r["z_T"], 2, True), bp(r["p"]), br(r["b_SD"], 2, True),
                f"{br(r['H3_com_gene'])} / {br(r['H4_com_gene'])}"] for r in tsv(p, "transcritos.tsv")])


TABELAS = {f.__name__: f for f in (confirmatorios, painel, plataforma, limite, kh, microglia, meta, doadores, genes, transcritos)}


def injetar(texto, pasta):
    return re.sub(r"<!-- tabela:(\w+) -->\n.*?<!-- fim:\1 -->",
                  lambda m: f"<!-- tabela:{m[1]} -->\n{TABELAS[m[1]](pasta)}\n<!-- fim:{m[1]} -->", texto, flags=re.S)


if __name__ == "__main__":
    for pasta in (ONDA3, VIZ):
        f = pasta / "RELATORIO.md"
        f.write_text(injetar(f.read_text(encoding="utf-8"), pasta), encoding="utf-8")
        print("em dia:", f)
