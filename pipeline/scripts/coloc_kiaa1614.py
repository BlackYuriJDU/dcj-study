#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
coloc_kiaa1614.py — Issue #13: o sinal do GWAS de sCJD no 1q25 colocaliza
também com a expressão cerebral de KIAA1614, gene vizinho de STX6?

Mesmo pipeline e mesmos priors da análise de STX6 (coloc_meta_stx6.py):
mesmos cinco conjuntos do eQTL Catalogue r8, mesma janela, meta-análise por
variância inversa (efeito fixo, mínimo de 3 conjuntos), casamento pelos dois
alelos, coloc.abf com p1 = p2 = 1e-4 e p12 = 1e-5 (e p12 = 1e-6 como
sensibilidade). Os dois genes são analisados lado a lado, na mesma execução.

Também por conjunto (cada conjunto sozinho, nas variantes da análise principal),
a variante de maior SNP.PP.H4, o conjunto crível de 95% e o sentido do efeito
do alelo de risco do GWAS sobre a expressão de cada gene.

Saída: pipeline/reports/relatorio_coloc_kiaa1614.md
"""
import datetime
import math
import os
import sys
import tempfile
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(BASE / "lib"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import coloc_abf as C  # noqa: E402
import harmoniza as H  # noqa: E402
from coloc_meta_stx6 import LEAD_GWAS_B37, carregar_eqtl, casar  # noqa: E402
from coloc_stx6_eqtl import carregar_gwas_regiao  # noqa: E402

REPORTS = BASE / "reports"
ENTRADA_R = BASE / "data" / "kiaa1614_crosscheck_input.tsv"
GENES = ("STX6", "KIAA1614")
P12_ALT = (1e-4, 1e-4, 1e-6)


def _coloc_de(meta, gwas, priors=C.PRIORS_PADRAO):
    pares, st, tg, te = casar(meta, gwas)
    if not pares:
        return None
    res = C.coloc(tg, te, "cc", "quant", sdY2=1.0, priors=priors)
    return {"pares": pares, "st": st, "res": res}


def _resumo_gene(gene, gwas):
    por_dataset, resumo = carregar_eqtl(gene)
    meta, st_meta = H.meta_ivw(por_dataset)
    principal = _coloc_de(meta, gwas)
    if principal is None:
        raise SystemExit(f"[ERRO] {gene}: nenhuma variante casada com o GWAS")
    alt = _coloc_de(meta, gwas, P12_ALT)
    pares, res = principal["pares"], principal["res"]
    chaves = {(p["pos_qtl"], p["ref"], p["alt"]) for p in pares}

    def rsids(p):
        k_ = (p["pos_qtl"], p["ref"], p["alt"])
        return sorted({r for d in por_dataset.values() if k_ in d
                       for r in d[k_].get("rsids", [])})

    snp = res["snp_pp_h4"]
    i_top = max(range(len(snp)), key=snp.__getitem__)
    cred = C.conjunto_credivel(snp, 0.95)
    # eQTL mais forte da meta entre as variantes casadas
    i_eqtl = min(range(len(pares)),
                 key=lambda i: H.p_de_z(pares[i]["qtl"]["beta"]
                                        / pares[i]["qtl"]["se"]))
    # sentido no líder do GWAS: o alelo que aumenta o risco aumenta ou
    # diminui a expressão? (os dois betas estão no mesmo alelo, ALT)
    lider = next((p for p in pares if p["pos"] == LEAD_GWAS_B37), None)
    if lider is None:
        sentido = None
    else:
        mesmo = (lider["beta_gwas"] > 0) == (lider["qtl"]["beta"] > 0)
        sentido = {"z_gwas": lider["beta_gwas"] / lider["se_gwas"],
                   "z_eqtl": lider["qtl"]["beta"] / lider["qtl"]["se"],
                   "risco_aumenta_expressao": mesmo}
    por_conj = []
    rot = {r["dataset_id"]: r["rotulo"] for r, _, _ in resumo}
    for ds in por_dataset:
        # só as variantes da análise principal, como na sensibilidade
        # "Só <conjunto>" de coloc_meta_stx6.py
        m1, _ = H.meta_ivw({ds: por_dataset[ds]}, min_datasets=1)
        m1 = {kk: v for kk, v in m1.items() if kk in chaves}
        c1 = _coloc_de(m1, gwas)
        if c1 is None:
            por_conj.append((rot[ds], ds, None, None, 0, None))
            continue
        pp = c1["res"]["pp"]
        pmin = min(H.p_de_z(p["qtl"]["beta"] / p["qtl"]["se"])
                   for p in c1["pares"])
        por_conj.append((rot[ds], ds, pp[4], pp[3], len(c1["pares"]), pmin))
    return {
        "gene": gene, "resumo": resumo, "st_meta": st_meta,
        "n": len(pares), "pp": res["pp"], "pp_p12": alt["res"]["pp"],
        "top": {"pos": pares[i_top]["pos"], "ref": pares[i_top]["ref"],
                "alt": pares[i_top]["alt"], "snp_pp": snp[i_top],
                "rsids": rsids(pares[i_top])},
        "eqtl_lider": {"pos": pares[i_eqtl]["pos"],
                       "p": H.p_de_z(pares[i_eqtl]["qtl"]["beta"]
                                     / pares[i_eqtl]["qtl"]["se"]),
                       "rsids": rsids(pares[i_eqtl]),
                       "p_gwas": pares[i_eqtl]["p_gwas"]},
        "credivel": {(pares[i]["pos"], pares[i]["ref"], pares[i]["alt"]): snp[i]
                     for i in cred},
        "sentido": sentido, "por_conjunto": por_conj, "pares": pares,
    }


def analisar(gwas=None):
    if gwas is None:
        gwas = carregar_gwas_regiao()
    out = {g: _resumo_gene(g, gwas) for g in GENES}
    a, b = out["STX6"]["credivel"], out["KIAA1614"]["credivel"]
    comuns = set(a) & set(b)
    out["sobreposicao"] = {
        "n_stx6": len(a), "n_kiaa1614": len(b), "n_comuns": len(comuns),
        # massa posterior de cada gene que cai em variantes do conjunto do outro
        "massa_stx6_em_comuns": sum(a[k] for k in comuns),
        "massa_kiaa1614_em_comuns": sum(b[k] for k in comuns),
        "mesma_variante_top": (out["STX6"]["top"]["pos"]
                               == out["KIAA1614"]["top"]["pos"]),
    }
    return out


def exportar_entrada_r(pares, caminho=None):
    """Mesmo formato de stx6_crosscheck_input.tsv, para o coloc.abf do R
    (coloc_crosscheck_R.R) conferir a análise de KIAA1614."""
    from crosscheck_coloc_R import COLUNAS
    caminho = Path(ENTRADA_R if caminho is None else caminho)
    # Escrita atômica: quem lê (coloc_susie_stx6, oráculo R) nunca vê um
    # arquivo pela metade, mesmo se a exportação for interrompida.
    fd, tmp = tempfile.mkstemp(dir=caminho.parent, prefix=".kiaa1614.", suffix=".tsv")
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            fh.write("\t".join(COLUNAS) + "\n")
            for p in pares:
                q, f = p["qtl"], p["freq_alt_gwas"]
                fh.write("\t".join(str(x) for x in (
                    p["pos"], p["ref"], p["alt"], p["beta_gwas"], p["se_gwas"],
                    p["p_gwas"], q["beta"], q["se"], H.p_de_z(q["beta"] / q["se"]),
                    q["k"], min(f, 1.0 - f))) + "\n")
        os.replace(tmp, caminho)
    except BaseException:
        Path(tmp).unlink(missing_ok=True)
        raise


def parear_conjuntos(a, b):
    """Pareia as linhas por conjunto dos dois genes pelo dataset_id, nunca
    pela posição; recusa conjunto faltante ou repetido."""
    ia, ib = [x[1] for x in a], [x[1] for x in b]
    if len(set(ia)) != len(ia) or len(set(ib)) != len(ib) or set(ia) != set(ib):
        raise SystemExit(f"[ERRO] conjuntos não pareiam: {ia} × {ib}")
    por_id = {x[1]: x for x in b}
    return [(x, por_id[x[1]]) for x in a]


def _f(x, d=4):
    return "—" if x is None or (isinstance(x, float) and math.isnan(x)) \
        else f"{x:.{d}f}"


def _br(x, d=4, sinal=False):
    """Número em prosa, com vírgula decimal."""
    s = f"{x:+.{d}f}" if sinal else f"{x:.{d}f}"
    return s.replace("-", "−").replace(".", ",")


def _p(x):
    return "—" if x is None else f"{x:.2e}"


def main(gwas=None) -> None:
    hoje = datetime.date.today().isoformat()
    a = analisar(gwas)
    s, k, ov = a["STX6"], a["KIAA1614"], a["sobreposicao"]
    L = ["# Colocalização no 1q25: STX6 × KIAA1614 (issue #13)",
         f"*`coloc_kiaa1614.py` em {hoje}. Mesmo pipeline, mesmos cinco "
         "conjuntos do eQTL Catalogue r8, mesma janela e mesmos priors da "
         "análise de STX6 (`relatorio_coloc_meta_stx6.md`). Proveniência e "
         "checksums dos caches de KIAA1614 em "
         "`pipeline/data/proveniencia_qtl_kiaa1614.tsv`.*", "",
         "## Meta-eQTL (efeito fixo, cinco conjuntos) × GWAS", "",
         "| Gene | variantes casadas | PP.H3 | PP.H4 | PP.H4 com p12 = 10⁻⁶ | "
         "variante de maior SNP.PP.H4 (GRCh37) | SNP.PP.H4 | "
         "conjunto crível de 95% |",
         "|---|---|---|---|---|---|---|---|"]
    for g in (s, k):
        t = g["top"]
        L.append(f"| {g['gene']} | {g['n']} | {_f(g['pp'][3])} | "
                 f"{_f(g['pp'][4])} | {_f(g['pp_p12'][4])} | "
                 f"1:{t['pos']} {t['ref']}>{t['alt']} "
                 f"({', '.join(t['rsids']) or 'sem rsID'}) | "
                 f"{_f(t['snp_pp'], 3)} | {len(g['credivel'])} variantes |")
    L += ["", "eQTL mais forte da meta entre as variantes casadas:"]
    for g in (s, k):
        e = g["eqtl_lider"]
        L.append(f"- {g['gene']}: 1:{e['pos']} "
                 f"({', '.join(e['rsids']) or 'sem rsID'}), p do eQTL "
                 f"{_p(e['p'])}; p do GWAS nessa variante {_p(e['p_gwas'])}.")
    L += ["", "## Os dois genes apontam para a mesma variante?", "",
          f"- Conjuntos críveis de 95%: {ov['n_stx6']} variantes (STX6) e "
          f"{ov['n_kiaa1614']} (KIAA1614), {ov['n_comuns']} em comum.",
          f"- Massa posterior nas variantes em comum: "
          f"{_f(ov['massa_stx6_em_comuns'], 3)} da de STX6 e "
          f"{_f(ov['massa_kiaa1614_em_comuns'], 3)} da de KIAA1614.",
          "- Mesma variante de maior SNP.PP.H4 nos dois genes: "
          + ("sim." if ov["mesma_variante_top"] else "não."), ""]
    L += ["## Sentido do efeito no líder do GWAS "
          f"(1:{LEAD_GWAS_B37}, GRCh37)", ""]
    for g in (s, k):
        se = g["sentido"]
        if se is None:
            L.append(f"- {g['gene']}: o líder do GWAS não está entre as "
                     "variantes casadas.")
        else:
            L.append(f"- {g['gene']}: z do GWAS {se['z_gwas']:+.2f}, z do "
                     f"meta-eQTL {se['z_eqtl']:+.2f} no mesmo alelo: o alelo "
                     "de risco "
                     + ("**aumenta**" if se["risco_aumenta_expressao"]
                        else "**diminui**") + f" a expressão de {g['gene']}.")
    L += ["", "## Por conjunto (cada conjunto sozinho, nas variantes da "
          "análise principal)", "",
          "| Conjunto | n | PP.H4 STX6 | PP.H4 KIAA1614 | menor p do eQTL "
          "STX6 | menor p do eQTL KIAA1614 |", "|---|---|---|---|---|---|"]
    n_de = {r["dataset_id"]: r["n_amostras"] for r, _, _ in s["resumo"]}
    for (rot, ds, h4s, _h3s, _ns, ps), (_r, _d, h4k, _h3k, _nk, pk) in \
            parear_conjuntos(s["por_conjunto"], k["por_conjunto"]):
        L.append(f"| {rot} ({ds}) | {n_de[ds]} | {_f(h4s)} | {_f(h4k)} | "
                 f"{_p(ps)} | {_p(pk)} |")
    L += ["", "## Leitura", ""]
    gtex_dl = next(x for x in k["por_conjunto"] if x[1] == "QTD000176")
    if k["pp"][3] > 0.9 and s["pp"][4] > 0.9:
        e = k["eqtl_lider"]
        L += ["Na meta dos cinco conjuntos, o eQTL de KIAA1614 e o GWAS "
              f"apontam para variantes diferentes (PP.H3 = {_br(k['pp'][3])}). "
              f"O eQTL mais forte de KIAA1614 está em 1:{e['pos']} "
              f"({', '.join(e['rsids']) or 'sem rsID'}, p = {_p(e['p'])}), "
              f"onde o GWAS não tem sinal (p = {_p(e['p_gwas'])}). Para STX6 "
              f"o resultado é o inverso: PP.H4 = {_br(s['pp'][4])}. Os "
              "conjuntos críveis dos dois genes não têm variante em comum.", "",
              "Isso não elimina KIAA1614. O `coloc.abf` supõe no máximo uma "
              "variante causal por traço; se KIAA1614 tiver um segundo eQTL, "
              "mais fraco, que coincida com o sinal do GWAS, a análise o "
              "esconde atrás do eQTL principal. "
              + ("No líder do GWAS o z do meta-eQTL de KIAA1614 é "
                 f"{_br(k['sentido']['z_eqtl'], 2, sinal=True)}: isso é "
                 "compatível com um segundo eQTL, mas também pode vir de LD "
                 "parcial com o eQTL principal. "
                 if k["sentido"] is not None else "")
              + "Separar os sinais pede "
              "`coloc.susie` ou análise condicional com LD da amostra "
              "(issue #10).", "",
              "Sozinho, o GTEx_v10 DLPFC dá PP.H4 = "
              f"{_br(gtex_dl[2])} para KIAA1614. As colocalizações de KIAA1614 "
              "relatadas pelo Open Targets usam outras regiões cerebrais do "
              "GTEx v10, que não estão entre os cinco conjuntos daqui; as "
              "três coortes maiores de DLPFC (CommonMind, ROSMAP e BrainSeq) "
              "puxam a meta para o eQTL principal de KIAA1614.", ""]
    L += ["A colocalização testa se o GWAS e o eQTL de um gene compartilham "
          "a variante causal na região. Ela não decide entre genes vizinhos "
          "cujos eQTL estão no mesmo bloco de desequilíbrio de ligação: se os "
          "dois genes colocalizam com a mesma variante, o resultado é "
          "compatível com STX6, com KIAA1614 ou com os dois como gene-alvo. "
          "O gene-alvo continua em aberto e pede evidência de outro tipo "
          "(por exemplo, experimento de perturbação ou dados por tipo "
          "celular).", ""]
    REPORTS.mkdir(exist_ok=True)
    destino = REPORTS / "relatorio_coloc_kiaa1614.md"
    destino.write_text("\n".join(L) + "\n", encoding="utf-8")
    print(f"[ok] {destino}")
    exportar_entrada_r(k["pares"])
    print(f"[ok] {ENTRADA_R}")
    for g in (s, k):
        print(f"{g['gene']}: n={g['n']} PP.H4={g['pp'][4]:.4f} "
              f"(p12=1e-6: {g['pp_p12'][4]:.4f}) top={g['top']['pos']}")


if __name__ == "__main__":
    main()
