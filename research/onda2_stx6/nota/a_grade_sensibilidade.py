"""Análise A (PLANO.md, Q1): coloc.susie em 19 conjuntos numa grade de 24 configurações.

L ∈ {5, 10} muda o ajuste; cobertura ∈ {0,95; 0,99} e pureza mínima ∈ {0,5; 0} mudam só os conjuntos
credíveis (recalculados do mesmo ajuste com susie_get_cs); p12 ∈ {1e-5, 5e-6, 1e-6} muda só a combinação.
Regra do plano (classe_plano): sem resposta se algum traço fica sem conjunto credível em alguma configuração;
senão robusta se PP.H4 máx ≥ 0,8 nas 24; senão frágil.
Descrição pós-plano (descricao): separa "nula" (< 0,8 em todas) de "frágil" (cruza 0,8), porque a regra do plano
chama de frágil também um conjunto que nunca colocaliza.
Uso: python3 a_grade_sensibilidade.py [saida.tsv]"""
import itertools
import sys
from multiprocessing import Pool
from pathlib import Path

import comum as K

S = K.S
LS = (5, 10)
COBERTURAS = (0.95, 0.99)
PUREZAS = (0.5, 0.0)
P12S = (1e-5, 5e-6, 1e-6)


def com_conjuntos(fit, R, cobertura, pureza):
    f = dict(fit)
    f["sets"] = S._conjuntos(fit["alpha"], fit["V"], R, cobertura, pureza)
    return f


def classe_plano(linhas):
    h4 = [x["h4"] for x in linhas]
    if any(v is None for v in h4):
        return "sem resposta"
    return "robusta" if all(v >= 0.8 for v in h4) else "frágil"


def classificar(linhas):
    h4 = [x["h4"] for x in linhas]
    if all(v is not None and v >= 0.8 for v in h4):
        return "robusta"
    if all(v is None or v < 0.8 for v in h4) and any(v is None for v in h4):
        return "sem resposta" if all(v is None for v in h4) else "nula ou sem resposta"
    if all(v is not None and v < 0.8 for v in h4):
        return "nula"
    return "frágil"


def rodar(q):
    d = K.carregar(q)
    out = []
    for L in LS:
        f1 = S.run_susie(d["z1"], d["R"], K.N_GWAS, L=L)
        f2 = S.run_susie(d["z2"], d["R"], d["n"], L=L)
        for cob, pur, p12 in itertools.product(COBERTURAS, PUREZAS, P12S):
            g1, g2 = com_conjuntos(f1, d["R"], cob, pur), com_conjuntos(f2, d["R"], cob, pur)
            cc = S.coloc_susie(g1, g2, 1e-4, 1e-4, p12)
            lider_em = [any(d["chaves"][j][0] == K.LIDER for j in c) for c in g2["sets"]["cs"]]
            melhor = max(cc, key=lambda r: r["pp"][4]) if cc else None
            out.append({
                "q": q, "L": L, "cob": cob, "pur": pur, "p12": p12,
                "n_cs_gwas": len(g1["sets"]["cs"]), "n_cs_eqtl": len(g2["sets"]["cs"]),
                "lider_em_cs_eqtl": "sim" if any(lider_em) else "não",
                "h4": melhor["pp"][4] if melhor else None, "h3": melhor["pp"][3] if melhor else None,
                "hit_eqtl": d["chaves"][melhor["hit2"]][0] if melhor else None,
                "n_var": len(d["chaves"]),
            })
    return out


def main():
    saida = Path(sys.argv[1]) if len(sys.argv) > 1 else K.AQUI / "resultados" / "a_grade.tsv"
    saida.parent.mkdir(exist_ok=True)
    with Pool(4) as pool:
        todos = pool.map(rodar, list(K.CONJ))
    cab = "conjunto\testado\tn_var\tL\tcobertura\tpureza_min\tp12\tn_CS_GWAS\tn_CS_eQTL\tlider_GWAS_em_CS_eQTL\tPP.H3\tPP.H4\thit_eQTL_b37"
    fmt = lambda v: "—" if v is None else f"{v:.3f}"  # noqa: E731
    linhas = [cab]
    resumo = ["conjunto\testado\tPP.H4_min\tPP.H4_max\tconfig_sem_CS\tclasse_plano\tdescricao_pos_plano"]
    for q, rs in zip(K.CONJ, todos):
        est = K.CONJ[q][2]
        for r in rs:
            linhas.append(f"{q} {K.rotulo(q)}\t{est}\t{r['n_var']}\t{r['L']}\t{r['cob']}\t{r['pur']}\t{r['p12']:g}\t"
                          f"{r['n_cs_gwas']}\t{r['n_cs_eqtl']}\t{r['lider_em_cs_eqtl']}\t{fmt(r['h3'])}\t{fmt(r['h4'])}\t"
                          f"{r['hit_eqtl'] or '—'}")
        h4 = [r["h4"] for r in rs if r["h4"] is not None]
        resumo.append(f"{q} {K.rotulo(q)}\t{est}\t{fmt(min(h4) if h4 else None)}\t{fmt(max(h4) if h4 else None)}\t"
                      f"{sum(r['h4'] is None for r in rs)}/{len(rs)}\t{classe_plano(rs)}\t{classificar(rs)}")
    saida.write_text("\n".join(linhas) + "\n")
    saida.with_name("a_resumo.tsv").write_text("\n".join(resumo) + "\n")
    print("\n".join(resumo))


if __name__ == "__main__":
    main()
