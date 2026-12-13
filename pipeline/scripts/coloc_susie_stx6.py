#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
coloc_susie_stx6.py — Issue #10: a colocalização de STX6 se mantém quando se
admite mais de um sinal causal por traço no locus?

Entrada (versionada; dispensa rede e o arquivo do GWAS):
- pipeline/data/stx6_crosscheck_input.tsv e kiaa1614_crosscheck_input.tsv:
  as MESMAS 390 variantes harmonizadas da análise principal (§4.6), com β e
  EP do GWAS GCST90001389 e da meta-eQTL de cinco conjuntos cerebrais;
- pipeline/data/ld_1000g_eur_stx6.tsv.gz: dosagens de 503 europeus do
  1000 Genomes phase 3 (obter_ld_1000g.py). 388 das 390 variantes têm
  genótipo; o LD é de PAINEL DE REFERÊNCIA, não da amostra do GWAS.

Método: SuSiE-RSS (L = 10) em cada traço e coloc.susie entre cada par de
sinais, com a implementação do projeto (pipeline/lib/susie_rss.py), que
reproduz susieR 0.14.2 + coloc 5.2.3 (conferência em
confere_coloc_susie_R.py). Diagnóstico de discordância z × LD pelo λ do
susieR (estimate_s_rss) e pelo kriging_rss.

Saída: pipeline/reports/relatorio_coloc_susie_stx6.md
"""
import csv
import datetime
import gzip
import hashlib
import io
import math
import os
import sys
import tempfile
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(BASE / "lib"))
import coloc_abf as C  # noqa: E402
import susie_rss as S  # noqa: E402
from fontes_qtl import datasets  # noqa: E402

DATA = BASE / "data"
REPORTS = BASE / "reports"
LD = DATA / "ld_1000g_eur_stx6.tsv.gz"
ENTRADAS = {"STX6": DATA / "stx6_crosscheck_input.tsv",
            "KIAA1614": DATA / "kiaa1614_crosscheck_input.tsv"}
N_GWAS = 17_679
N_EQTL = sum(r["n_amostras"] for r in datasets("ge"))     # 2.156
LEAD_GWAS_B37 = 180_961_245
PRIORS_SUSIE = (1e-4, 1e-4, S.P12_COLOC_SUSIE)
P12_GRADE = (1e-5, 5e-6, 1e-6)
PALINDROMICOS = ({"A", "T"}, {"C", "G"})


# ------------------------------------------------------------------ entrada
_INSTANTANEOS = {}


def _bytes(caminho):
    """Lê cada arquivo de entrada uma vez por execução: o MD5 impresso e as
    análises (SuSiE, coloc.abf) usam o mesmo instantâneo, mesmo que o
    arquivo seja substituído no meio da execução."""
    chave = str(Path(caminho).resolve())
    if chave not in _INSTANTANEOS:
        _INSTANTANEOS[chave] = Path(caminho).read_bytes()
    return _INSTANTANEOS[chave]


def _texto(caminho):
    return io.StringIO(_bytes(caminho).decode("utf-8"))


def ler_ld(caminho=LD):
    """{(pos, ref, alt): [dosagens]} na ordem do arquivo."""
    out = {}
    with io.TextIOWrapper(gzip.GzipFile(fileobj=io.BytesIO(_bytes(caminho))),
                          encoding="utf-8") as fh:
        linhas = [l for l in fh if not l.startswith("#")]
    for r in csv.DictReader(linhas, delimiter="\t"):
        out[(int(r["pos_b37"]), r["ref"], r["alt"])] = [int(c) for c in r["dosagens"]]
    return out


def carregar(gene, ld=None):
    """Variantes da entrada com genótipo de referência, na ordem da entrada.
    Devolve dict com chaves, z1 (GWAS), z2 (eQTL), b/se, k, p, palindrômica
    e as variantes da entrada sem genótipo."""
    ld = ler_ld() if ld is None else ld
    with _texto(ENTRADAS[gene]) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    v = {"chaves": [], "z1": [], "z2": [], "p1": [], "p2": [], "k": [],
         "palin": [], "dos": [], "sem_ld": []}
    for r in rows:
        ch = (int(r["pos_b37"]), r["ref"], r["alt"])
        if ch not in ld:
            v["sem_ld"].append(ch)
            continue
        v["chaves"].append(ch)
        v["z1"].append(float(r["beta_gwas"]) / float(r["se_gwas"]))
        v["z2"].append(float(r["beta_eqtl_meta"]) / float(r["se_eqtl_meta"]))
        v["p1"].append(float(r["p_gwas"]))
        v["p2"].append(float(r["p_eqtl_meta"]))
        v["k"].append(int(r["n_datasets"]))
        v["palin"].append({r["ref"], r["alt"]} in PALINDROMICOS)
        v["dos"].append(ld[ch])
    v["n_entrada"] = len(rows)
    # concordância de frequência: MAF do GWAS × MAF do painel EUR
    v["dif_maf"] = []
    for r in rows:
        ch = (int(r["pos_b37"]), r["ref"], r["alt"])
        if ch in ld:
            f = sum(ld[ch]) / (2.0 * len(ld[ch]))
            v["dif_maf"].append(abs(float(r["maf"]) - min(f, 1.0 - f)))
    return v


def subconjunto(v, R, manter):
    idx = [i for i in range(len(v["chaves"])) if manter(i)]
    w = {k: [v[k][i] for i in idx] for k in
         ("chaves", "z1", "z2", "p1", "p2", "k", "palin")}
    return w, [[R[i][j] for j in idx] for i in idx]


# ------------------------------------------------------------------ análise
def ajustar(v, R, n1=N_GWAS, n2=N_EQTL, L=10):
    f1 = S.run_susie(v["z1"], R, n1, L=L)
    f2 = S.run_susie(v["z2"], R, n2, L=L)
    return f1, f2


def coloc_pares(f1, f2, priors=PRIORS_SUSIE):
    return S.coloc_susie(f1, f2, *priors)


def abf_entrada(gene, chaves, priors=C.PRIORS_PADRAO):
    with _texto(ENTRADAS[gene]) as fh:
        rows = {(int(r["pos_b37"]), r["ref"], r["alt"]): r
                for r in csv.DictReader(fh, delimiter="\t")}
    t1 = [(float(rows[c]["beta_gwas"]), float(rows[c]["se_gwas"])) for c in chaves]
    t2 = [(float(rows[c]["beta_eqtl_meta"]), float(rows[c]["se_eqtl_meta"]))
          for c in chaves]
    return C.coloc(t1, t2, "cc", "quant", sdY2=1.0, priors=priors)["pp"]


def resumo_sinais(fit, v, qual):
    """Uma linha por conjunto credível: efeito L, tamanho, pureza, cobertura,
    variante de maior PIP no efeito (alpha), seu p e se contém o lead GWAS."""
    out = []
    for l, cs, pur, cob in zip(fit["sets"]["cs_index"], fit["sets"]["cs"],
                               fit["sets"]["purity"], fit["sets"]["coverage"]):
        a = fit["alpha"][l]
        top = max(cs, key=lambda j: a[j])
        out.append({"L": l, "n": len(cs), "pureza": pur[0], "cobertura": cob,
                    "top": v["chaves"][top], "alpha_top": a[top],
                    "p_top": v[qual][top], "V": fit["V"][l],
                    "tem_lead": any(v["chaves"][j][0] == LEAD_GWAS_B37 for j in cs),
                    "membros": set(cs)})
    return out


def diagnostico(z, autos, n):
    s = S.estimar_s_rss(z, autos, n)
    k = S.kriging_rss(z, autos, n, s)
    suspeitas = [i for i, (lr, zz) in enumerate(zip(k["logLR"], k["z"]))
                 if lr > 2 and abs(zz) > 2]
    return {"s": s, "k": k, "suspeitas": suspeitas,
            "max_abs_zdiff": max(abs(x) for x in k["z_std_diff"])}


# ------------------------------------------------------------------ saída
def _f(x, d=4):
    if x is None or (isinstance(x, float) and math.isnan(x)):
        return "—"
    if x == 0:
        return "0"
    return f"{x:.{d}f}" if abs(x) >= 10 ** -d else f"{x:.2e}"


def _pos(ch):
    return f"chr1:{ch[0]:,} {ch[1]}>{ch[2]}"


def _linha_par(r, s1, s2, v):
    ii = next(k for k, s in enumerate(s1) if s["L"] == r["idx1"]) + 1
    jj = next(k for k, s in enumerate(s2) if s["L"] == r["idx2"]) + 1
    comum = len(s1[ii - 1]["membros"] & s2[jj - 1]["membros"])
    pp = r["pp"]
    top = max(range(len(r["snp_pp_h4"])), key=lambda j: r["snp_pp_h4"][j])
    return (f"| GWAS {ii} × eQTL {jj} | {_f(pp[3])} | **{_f(pp[4])}** | "
            f"{_f(C.h4_condicional(pp))} | {comum} | {_pos(v['chaves'][top])} |")


def bloco_gene(gene, v, R, f1, f2, diag2, md5s):
    L = []
    s1 = resumo_sinais(f1, v, "p1")
    s2 = resumo_sinais(f2, v, "p2")
    pares = coloc_pares(f1, f2)
    L += [f"## {gene}", "",
          f"Variantes: {len(v['chaves'])} de {v['n_entrada']} da entrada "
          f"(`{ENTRADAS[gene].name}`, MD5 {md5s[gene]}); sem genótipo no "
          f"painel: " + ", ".join(_pos(c) for c in v["sem_ld"]) + ".", "",
          "### Sinais encontrados pelo SuSiE-RSS (L = 10, cobertura 95%, "
          "pureza mínima \\|r\\| ≥ 0,5)", "",
          "| Traço | Sinal | variantes no conjunto | pureza mín. \\|r\\| | "
          "cobertura | V estimado | variante de maior posterior | p dessa variante | "
          "contém o lead do GWAS |",
          "|---|---|---|---|---|---|---|---|---|"]
    for nome, sinais in (("GWAS sCJD", s1), (f"eQTL {gene}", s2)):
        for k, s in enumerate(sinais, 1):
            L.append(f"| {nome} | {k} (L{s['L'] + 1}) | {s['n']} | "
                     f"{_f(s['pureza'], 3)} | {_f(s['cobertura'], 3)} | "
                     f"{_f(s['V'])} | {_pos(s['top'])} | {s['p_top']:.2e} | "
                     f"{'sim' if s['tem_lead'] else 'não'} |")
    fracos = [(nome, k, s) for nome, sinais in (("GWAS", s1), ("eQTL", s2))
              for k, s in enumerate(sinais, 1) if s["p_top"] > 1e-3]
    for nome, k, s in fracos:
        L += ["", f"- **Cautela, {nome} sinal {k}:** a variante de maior "
              f"posterior não tem associação marginal (p = {s['p_top']:.2g}). "
              "O sinal só aparece condicionado aos outros, o padrão de dois "
              "alelos em LD com efeitos opostos. Com LD de referência esse "
              "padrão também pode ser artefato; não se apoia conclusão nele."]
    L += ["", f"- Iterações do IBSS até convergir: GWAS {f1['niter']}, eQTL "
          f"{f2['niter']}. ELBO final: GWAS {f1['elbo'][-1]:.4f}, eQTL "
          f"{f2['elbo'][-1]:.4f}.", ""]
    L += ["### coloc.susie: cada par de sinais", "",
          "Priors do coloc.susie: p1 = p2 = 10⁻⁴, **p12 = 5×10⁻⁶** (o "
          "coloc.abf da §4.6 usa 10⁻⁵). *Comuns* = variantes presentes nos "
          "dois conjuntos credíveis.", "",
          "| Par | H3 | H4 | H4/(H3+H4) | comuns | variante de maior SNP.PP.H4 |",
          "|---|---|---|---|---|---|"]
    if not pares:
        L.append("| — | sem conjunto credível em algum traço | | | | |")
    for r in pares:
        L.append(_linha_par(r, s1, s2, v))
    # p12 e comparação com o modelo de uma variante
    L += ["", "### Mesmo resultado em outros p12 e no modelo de uma variante",
          "", "| p12 | coloc.susie, H4 por par | coloc.abf (1 variante), "
          "mesmas variantes: H4 |", "|---|---|---|"]
    for p12 in P12_GRADE:
        ps = coloc_pares(f1, f2, (1e-4, 1e-4, p12))
        h4s = ", ".join(_f(r["pp"][4]) for r in ps) or "—"
        abf = abf_entrada(gene, v["chaves"], (1e-4, 1e-4, p12))
        nota = " (padrão do coloc.susie)" if p12 == 5e-6 else (
            " (padrão do coloc.abf)" if p12 == 1e-5 else "")
        L.append(f"| {p12:g}{nota} | {h4s} | {_f(abf[4])} |")
    L.append("")
    return L, s1, s2, pares


def sensibilidades(gene, v, R, diag1, diag2):
    """Linhas (rótulo, n variantes, nº sinais GWAS, nº sinais eQTL, H4 de
    cada par) para cada variação."""
    casos = [("Análise principal", lambda i: True, N_EQTL)]
    susp = set(diag1["suspeitas"]) | set(diag2["suspeitas"])
    casos.append((f"Sem as {len(susp)} variantes suspeitas no kriging "
                  "(logLR > 2 e \\|z\\| > 2, em algum traço)",
                  lambda i: i not in susp, N_EQTL))
    casos.append(("Sem palindrômicas (A/T, C/G)",
                  lambda i: not v["palin"][i], N_EQTL))
    casos.append(("Só variantes presentes nos 5 conjuntos de eQTL",
                  lambda i: v["k"][i] == 5, N_EQTL))
    casos.append(("n do eQTL = 1.000 (n efetivo menor: doadores do GTEx em "
                  "comum, heterogeneidade)", lambda i: True, 1000))
    out = []
    for rot, manter, n2 in casos:
        w, Rw = subconjunto(v, R, manter)
        if not w["chaves"]:
            out.append((rot, 0, "—", "—", "não se aplica (nenhuma variante)", "—"))
            continue
        f1, f2 = ajustar(w, Rw, n2=n2)
        ps = coloc_pares(f1, f2)
        out.append((rot, len(w["chaves"]), len(f1["sets"]["cs"]),
                    len(f2["sets"]["cs"]),
                    ", ".join(_f(r["pp"][4]) for r in ps) or "— (sem par)",
                    ", ".join(_f(r["pp"][3]) for r in ps) or "—"))
    return out


def md5(p):
    return hashlib.md5(_bytes(p)).hexdigest()


def main():
    _INSTANTANEOS.clear()
    hoje = datetime.date.today().isoformat()
    ld = ler_ld()
    md5s = {g: md5(p) for g, p in ENTRADAS.items()}
    L = ["# Colocalização com múltiplos sinais (SuSiE-RSS + coloc.susie) — "
         "STX6 e KIAA1614 × GWAS sCJD",
         f"*`coloc_susie_stx6.py` em {hoje}. Issue #10. Implementação do "
         "projeto em Python puro (`pipeline/lib/susie_rss.py`), conferida "
         "contra susieR 0.14.2 e coloc 5.2.3 no R "
         "(`confere_coloc_susie_R.py`).*", "",
         "> **O LD é de painel de referência.** O GWAS GCST90001389 não "
         "deposita LD da própria amostra. A matriz de LD vem de 503 europeus "
         "do 1000 Genomes phase 3 (GRCh37; `obter_ld_1000g.py`, MD5 do "
         f"arquivo de dosagens {md5(LD)}). Discordância entre os z-scores e "
         "esse LD pode criar sinais que não existem ou esconder sinais que "
         "existem; a meta-eQTL junta cinco coortes com tamanhos e variantes "
         "diferentes, o que o modelo de n único do SuSiE-RSS não representa. "
         "O diagnóstico abaixo mede essa discordância, mas não a elimina.", "",
         "## Pergunta e desenho", "",
         "A §4.6 dá PP.H4 = 0,98 para STX6 sob a hipótese de **uma** variante "
         "causal por traço. Aqui o fine-mapping SuSiE-RSS admite até 10 sinais "
         "por traço e o coloc.susie testa cada par de sinais (um do GWAS, um "
         "do eQTL). As mesmas variantes harmonizadas são usadas para STX6 e "
         "para o gene vizinho KIAA1614, cuja análise de uma variante deixou em "
         "aberto um segundo eQTL escondido (`relatorio_coloc_kiaa1614.md`).",
         "",
         f"Tamanhos amostrais passados ao SuSiE-RSS: GWAS n = {N_GWAS:,}; "
         f"meta-eQTL n = {N_EQTL:,} (soma dos cinco conjuntos, "
         "`proveniencia_qtl.tsv`; sensibilidade com n = 1.000). Variância "
         "residual fixa em 1 e variância do prior de cada efeito estimada, "
         "como faz o `coloc::runsusie`.", ""]
    resumo = {}
    chaves_base = None
    for gene in ("STX6", "KIAA1614"):
        v = carregar(gene, ld)
        R = S.ld_de_dosagens(v["dos"])
        # Os dois genes usam as mesmas variantes e o mesmo GWAS: a base de
        # autovetores e o diagnóstico do GWAS só são reaproveitados se a lista
        # ordenada de variantes for idêntica.
        if v["chaves"] != chaves_base:
            chaves_base = v["chaves"]
            autos = S.autodecomposicao(R)
            diag1 = diagnostico(v["z1"], autos, N_GWAS)
        diag2 = diagnostico(v["z2"], autos, N_EQTL)
        f1, f2 = ajustar(v, R)
        bloco, s1, s2, pares = bloco_gene(gene, v, R, f1, f2, diag2, md5s)
        L += bloco
        L += ["### Discordância entre z e LD de referência (susieR: "
              "estimate_s_rss e kriging_rss)", "",
              "λ (s) mede quanto os z se afastam do que o LD prevê (0 = "
              "consistentes). Uma variante é *suspeita* quando o logLR de "
              "troca de alelo passa de 2 e \\|z\\| > 2.", "",
              "| Traço | λ | maior \\|z padronizado da diferença\\| | "
              "variantes suspeitas |", "|---|---|---|---|"]
        for nome, dg in (("GWAS sCJD", diag1), (f"eQTL {gene}", diag2)):
            sus = ", ".join(_pos(v["chaves"][i]) for i in dg["suspeitas"]) or "nenhuma"
            L.append(f"| {nome} | {dg['s']:.4f} | {dg['max_abs_zdiff']:.2f} | {sus} |")
        L += ["", f"Frequências: a maior diferença entre a MAF do GWAS e a MAF "
              f"dos 503 europeus do painel é {max(v['dif_maf']):.3f} "
              f"({sum(1 for x in v['dif_maf'] if x > 0.05)} variantes acima de "
              "0,05): o painel é compatível com a amostra do GWAS. A MAF não "
              "confere a fita das palindrômicas; por isso a sensibilidade sem "
              "elas.", ""]
        L += ["", "### Sensibilidade", "",
              "| Variação | variantes | sinais GWAS | sinais eQTL | H4 por par | "
              "H3 por par |", "|---|---|---|---|---|---|"]
        for rot, n, a, b, h4, h3 in sensibilidades(gene, v, R, diag1, diag2):
            L.append(f"| {rot} | {n} | {a} | {b} | {h4} | {h3} |")
        L.append("")
        alt = coloc_pares(f1, f2, (1e-4, 1e-4, 1e-5))
        resumo[gene] = (s1, s2, pares, alt)

    def nsin(k):
        return "1 sinal" if k == 1 else f"{k} sinais"

    def leitura(gene):
        s1, s2, pares, alt = resumo[gene]
        fracos = sum(1 for x in s2 if x["p_top"] > 1e-3)
        txt = (f"- **{gene}.** O SuSiE-RSS encontra {nsin(len(s1))} no GWAS e "
               f"{nsin(len(s2))} no eQTL de {gene}"
               + (f" ({fracos} sem efeito marginal; ver a cautela)" if fracos else ""))
        if not pares:
            return txt + ("; sem conjunto credível em algum traço, nenhum par "
                          "foi avaliado.")
        h4 = [r["pp"][4] for r in pares]
        h3 = [r["pp"][3] for r in pares]
        comuns = [len(s1[next(k for k, x in enumerate(s1) if x["L"] == r["idx1"])]["membros"]
                      & s2[next(k for k, x in enumerate(s2) if x["L"] == r["idx2"])]["membros"])
                  for r in pares]
        h4s = ", ".join(_f(x) for x in h4)
        h4a = ", ".join(_f(r["pp"][4]) for r in alt)
        if max(h4) >= 0.8:
            return txt + (f"; o coloc.susie dá H4 = {h4s} (p12 = 5×10⁻⁶; {h4a} "
                          "com p12 = 10⁻⁵, o da §4.6), e "
                          + ("os conjuntos credíveis do par colocalizado se "
                             "sobrepõem" if comuns[h4.index(max(h4))] else
                             "os conjuntos credíveis não têm variante em comum")
                          + ". Admitir mais de um sinal não muda a conclusão "
                          "da §4.6 com estes dados e este LD de referência.")
        if max(h4) < 0.2 and min(h3) > 0.8:
            return txt + (f"; nenhum par colocaliza (maior H4 = {_f(max(h4))} "
                          f"com p12 = 5×10⁻⁶, {_f(max(r['pp'][4] for r in alt))} "
                          "com p12 = 10⁻⁵; H3 domina em todos), e "
                          + ("nenhum conjunto credível do eQTL tem variante do "
                             "conjunto do GWAS" if not any(comuns) else
                             "há variantes em comum entre conjuntos credíveis")
                          + ".")
        return txt + (f"; resultado inconclusivo (H4 = {h4s}; H3 = "
                      + ", ".join(_f(x) for x in h3) + ").")

    L += ["## Leitura", "", leitura("STX6"), leitura("KIAA1614")
          + (" O \"segundo eQTL escondido\" que a análise de uma variante não "
             "podia excluir não é o sinal do GWAS."
             if resumo["KIAA1614"][2]
             and max(r["pp"][4] for r in resumo["KIAA1614"][2]) < 0.2
             and min(r["pp"][3] for r in resumo["KIAA1614"][2]) > 0.8
             else ""),
          "- **O que isto não mostra.** Colocalização não é mediação. Com LD "
          "de referência, um sinal secundário fraco do GWAS pode ficar abaixo "
          "do que o SuSiE-RSS detecta, e o resultado depende de os z da "
          "meta-eQTL serem coerentes com um único LD europeu. A confirmação "
          "definitiva pede LD da própria amostra (genótipos do consórcio) ou "
          "um GWAS maior.", ""]
    REPORTS.mkdir(exist_ok=True)
    destino = REPORTS / "relatorio_coloc_susie_stx6.md"
    # Grava ao lado do destino e troca só depois de a escrita terminar: uma
    # falha no meio não apaga o relatório anterior.
    fd, tmp = tempfile.mkstemp(dir=REPORTS, prefix=".coloc_susie.", suffix=".md")
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            fh.write("\n".join(L) + "\n")
        os.replace(tmp, destino)
    except BaseException:
        Path(tmp).unlink(missing_ok=True)
        raise
    print(f"gravado {destino}")


if __name__ == "__main__":
    main()
