"""Análises do PLANO.md (T1–T3, S1–S7) sobre os caches em ../dados. Saídas em ../resultados/*.tsv.

Orientação: no líder do GWAS (rs11586493) tudo é por cópia do alelo de RISCO (G); em rs2331902, por cópia de A (ALT).
Efeito em SD = β / sdY estimado (coloc_abf.estimar_sdY). ABF ao lado do coloc.susie com p12 = 5e-6.
Uso: python3 -I analise.py (cerca de 3,5 min com 4 núcleos; precisa do GWAS: make dados-gwas)."""
import csv
import math
import sys
from multiprocessing import Pool
from pathlib import Path
from statistics import NormalDist

import numpy as np

AQUI = Path(__file__).resolve().parent
RAIZ = AQUI.parents[2]
for p in (RAIZ / "research" / "onda2_stx6" / "nota", RAIZ / "pipeline" / "scripts", RAIZ / "pipeline" / "lib", AQUI):
    sys.path.insert(0, str(p))
import coloc_abf as C  # noqa: E402
import coloc_meta_stx6 as M  # noqa: E402
import comum as K  # noqa: E402
import harmoniza as H  # noqa: E402
import susie_rss as S  # noqa: E402
from fontes_qtl import OFFSET_B38_B37, datasets, ler_eqtl  # noqa: E402
from stats_core import fdr_bh  # noqa: E402

N = NormalDist()
DADOS, SAIDA = AQUI.parent / "dados", AQUI.parent / "resultados"
LIDER, REP = (180_961_245, "G", "A"), (180_994_590, "G", "A")  # b37
P12 = 5e-6
PRIORS = (1e-4, 1e-4, P12)
LIMIAR_LAMBDA = 0.1
T1, T2, T3, S1 = "QTD001193", ("QTD001036", "QTD001091"), "QTD001030", "QTD001042"
CEREBRO = ("QTD000051", "QTD000075", "QTD000434", "QTD000176", "QTD000166")
FAIRFAX = ("QTD000081", "QTD000083", "QTD000082", "QTD000084")
SONDA = {"QTD000069", "QTD000752"}
RNASEQ = ("QTD001030", "QTD000021", "QTD000409", "QTD000504", "QTD000609", "QTD000603")
MICROGLIA3 = ("QTD000763", "QTD000759", "QTD000761")
METADE_FAIRFAX = {"T1": 0.235, "T2": 0.24, "T3": 0.35}


def proveniencia():
    with open(DADOS / "proveniencia.tsv", encoding="utf-8", newline="") as f:
        return {(r["dataset"], r["traco"]): r for r in csv.DictReader(f, delimiter="\t")}


def variantes(q, traco="stx6"):
    return H.deduplicar(K.ler_arquivo(DADOS / f"r8_{q}_{traco}.tsv"))[0]


def sdy(var, n):
    return C.estimar_sdY([v["se"] for v in var.values()], [v["maf"] for v in var.values()], n)


def ler_com_proxy(var, alvo):
    """(β, EP, rótulo) do alvo por cópia do ALT; se faltar, a variante de maior r² com ele no painel EUR (≥ 0,9)."""
    k38 = (alvo[0] - OFFSET_B38_B37, alvo[1], alvo[2])
    if k38 in var:
        return var[k38]["beta"], var[k38]["se"], "direto"
    pan = K.painel()
    if alvo not in pan:
        return None
    a = np.array(pan[alvo], float)
    melhor = (0.0, None)
    for (p, r, t), v in var.items():
        k = (p + OFFSET_B38_B37, r, t)
        if k in pan:
            c = float(np.corrcoef(a, np.array(pan[k], float))[0, 1])
            if c * c > melhor[0] ** 2:
                melhor = (c, (p, r, t))
    if melhor[0] ** 2 < 0.9:
        return None
    v = var[melhor[1]]
    return math.copysign(1, melhor[0]) * v["beta"], v["se"], f"proxy {melhor[1][0] + OFFSET_B38_B37} r2={melhor[0] ** 2:.2f}"


def traco_ld(var):
    """Pares eQTL × GWAS nas variantes do painel, com LD."""
    pares, _ = H.casar_com_gwas(var, K.gwas(), OFFSET_B38_B37)
    ld = K.painel()
    pares = [p for p in pares if (p["pos"], p["ref"], p["alt"]) in ld]
    ch = [(p["pos"], p["ref"], p["alt"]) for p in pares]
    return pares, ch, S.ld_de_dosagens([ld[k] for k in ch])


def coloc_duplo(var, n):
    """coloc.susie e ABF (p12 5e-6) do eQTL contra o GWAS; conjuntos credíveis; λ de discordância z × LD."""
    pares, ch, R = traco_ld(var)
    tg = [(p["beta_gwas"], p["se_gwas"]) for p in pares]
    te = [(p["qtl"]["beta"], p["qtl"]["se"]) for p in pares]
    z1, z2 = [b / s for b, s in tg], [b / s for b, s in te]
    abf = C.coloc(tg, te, "cc", "quant", sdY2=1.0, priors=PRIORS)["pp"]
    out = {"n_var": len(ch), "abf_h3": abf[3], "abf_h4": abf[4], "lambda": S.estimar_s_rss(z2, S.autodecomposicao(R), n),
           "cs": [], "pares": [], "erro": ""}
    i = max(range(len(z2)), key=lambda j: abs(z2[j]))
    out["topo"] = (ch[i][0], z2[i])
    f1 = S.run_susie(z1, R, K.N_GWAS)
    out["cs_gwas"] = [ch[j] for cs in f1["sets"]["cs"] for j in cs]
    try:
        f2 = S.run_susie(z2, R, n)
    except (ValueError, ArithmeticError, RuntimeError) as e:
        out["erro"] = str(e)[:80]
        return out
    for l, cs in zip(f2["sets"]["cs_index"], f2["sets"]["cs"]):
        topo = max(cs, key=lambda j: f2["alpha"][l][j])
        out["cs"].append({"topo": ch[topo][0], "vars": [ch[j] for j in cs], "lider": any(ch[j] == LIDER for j in cs)})
    if f1["sets"]["cs"] and f2["sets"]["cs"]:
        idx = dict(zip(f2["sets"]["cs_index"], out["cs"]))
        for r in S.coloc_susie(f1, f2, 1e-4, 1e-4, P12):
            out["pares"].append((r["pp"][3], r["pp"][4], ch[r["hit2"]][0], idx[r["idx2"]]["lider"]))
    return out


def linha_painel(q):
    r = proveniencia()[(q, "stx6")]
    n = int(r["n_metadata"])
    var = variantes(q)
    sd = sdy(var, n)
    d = {"dataset": q, "estudo": r["estudo"], "condicao": r["condicao"], "n": n, "sdY": sd}
    for nome, alvo, s in (("risco", LIDER, -1.0), ("rep", REP, 1.0)):
        v = ler_com_proxy(var, alvo)
        d[nome] = None if v is None else {"z": s * v[0] / v[1], "b": s * v[0] / sd, "ep": v[1] / sd, "fonte": v[2]}
    d.update(coloc_duplo(var, n))
    return d


def meta_dois(q1, q2):
    """Meta de efeito fixo com β padronizado; Q de Cochran no líder."""
    prov, por = proveniencia(), {}
    for q in (q1, q2):
        var = variantes(q)
        sd = sdy(var, int(prov[(q, "stx6")]["n_metadata"]))
        por[q] = {k: {**v, "beta": v["beta"] / sd, "se": v["se"] / sd} for k, v in var.items()}
    meta, _ = H.meta_ivw(por, min_datasets=2)
    for k in meta:
        meta[k]["maf"], meta[k]["rsids"] = por[q1][k]["maf"], por[q1][k]["rsids"]
    return meta


def veredito(p_holm, b, ep, metade, co):
    """Regra do PLANO.md §3 para T1 e T2. b = efeito em SD por alelo de risco."""
    h4 = any(x[1] >= 0.8 and x[3] for x in co["pares"])
    h3 = any(x[0] >= 0.8 for x in co["pares"]) if co["cs"] else co["abf_h3"] >= 0.8
    if p_holm < 0.05:
        if h4:
            return "replica"
        if h3:
            return "sentido replica por outro sinal"
        if not co["cs"] and co["abf_h4"] >= 0.8:
            return "sentido replica, colocalização compatível (só ABF)"
        return "sentido replica, colocalização sem resposta"
    return "não replica" if b - 1.96 * ep > -metade else "indeterminado"


def holm(ps):
    ordem, out, ant = sorted(range(len(ps)), key=lambda i: ps[i]), [0.0] * len(ps), 0.0
    for pos, i in enumerate(ordem):
        ant = max(ant, min(1.0, (len(ps) - pos) * ps[i]))
        out[i] = ant
    return out


def fmt(x, c=3):
    return "NA" if x is None else f"{x:.{c}f}" if isinstance(x, float) else str(x)


def grava(nome, cab, linhas):
    SAIDA.mkdir(exist_ok=True)
    txt = "\t".join(cab) + "\n" + "\n".join("\t".join(fmt(c) for c in l) for l in linhas) + "\n"
    (SAIDA / nome).write_text(txt, encoding="utf-8")
    print(f"\n== {nome}\n{txt}", flush=True)


def txt_cs(d):
    return ";".join(f"{c['topo']},{len(c['vars'])},{'sim' if c['lider'] else 'não'}" for c in d["cs"]) or d["erro"] or "nenhum"


def txt_pares(d):
    return ";".join(f"{a:.3f},{b:.3f},{h}" for a, b, h, _ in d["pares"]) or "NA"


def ivw(bs):
    w = [1 / s ** 2 for _, s in bs]
    m = sum(b * x for (b, _), x in zip(bs, w)) / sum(w)
    return m, math.sqrt(1 / sum(w)), sum(x * (b - m) ** 2 for (b, _), x in zip(bs, w))


def p_uni(z):
    return N.cdf(z)


def main():
    prov = proveniencia()
    ids = [q for q, t in prov if t == "stx6" and q not in CEREBRO]
    with Pool(4) as pool:
        P = {d["dataset"]: d for d in pool.map(linha_painel, ids, chunksize=1)}
    # --- S2: painel e BH sobre as 27 condições de MacroMap + Nassiri
    novos = [q for q in P if P[q]["estudo"] in ("MacroMap", "Nassiri")]
    bh = {}
    for v in ("risco", "rep"):
        com = [q for q in novos if P[q][v]]
        for q, a in fdr_bh([(q, 2 * N.cdf(-abs(P[q][v]["z"]))) for q in com]).items():
            bh[(q, v)] = a
    linhas = []
    for q in sorted(P, key=lambda q: (P[q]["estudo"], P[q]["condicao"])):
        d = P[q]
        cel = []
        for v in ("risco", "rep"):
            x = d[v]
            cel += [x["z"], x["b"], x["ep"], x["fonte"], bh.get((q, v))] if x else [None] * 5
        linhas.append([q, d["estudo"], d["condicao"], d["n"], d["n_var"], d["sdY"], *cel, d["topo"][0], d["topo"][1],
                       txt_cs(d), txt_pares(d), d["abf_h3"], d["abf_h4"], d["lambda"]])
    grava("painel.tsv", ["dataset", "estudo", "condicao", "n", "n_var", "sdY", "z_risco", "b_risco_SD", "ep_risco_SD",
                         "fonte_risco", "q_BH_risco", "z_rs2331902_A", "b_rs2331902_SD", "ep_rs2331902_SD",
                         "fonte_rs2331902", "q_BH_rs2331902", "topo_eQTL_b37", "z_topo", "CS_eQTL(topo,tam,contem_lider)",
                         "coloc_susie(H3,H4,hit_eQTL)", "abf_H3", "abf_H4", "lambda_LD"], linhas)
    # --- T1, T2, T3
    meta = meta_dois(*T2)
    n2 = sum(P[q]["n"] for q in T2)
    cm = coloc_duplo(meta, n2)
    zt2 = sum(math.sqrt(P[q]["n"]) * P[q]["risco"]["z"] for q in T2) / math.sqrt(n2)
    b2, e2, Q2 = ivw([(P[q]["risco"]["b"], P[q]["risco"]["ep"]) for q in T2])
    t1, t3 = P[T1]["risco"], P[T3]["rep"]
    ps = [p_uni(t1["z"]), p_uni(zt2), p_uni(t3["z"])]
    ph = holm(ps)
    pq = 2 * N.cdf(-math.sqrt(Q2))
    v3 = ("sentido replica" if ph[2] < 0.05 else
          "não replica" if t3["b"] - 1.96 * t3["ep"] > -METADE_FAIRFAX["T3"] else "indeterminado")
    grava("confirmatorios.tsv",
          ["teste", "z", "p_unicaudal", "p_Holm", "b_SD", "ep_SD", "IC95_inf", "IC95_sup", "Q_p", "CS_eQTL", "coloc_susie",
           "abf_H3", "abf_H4", "lambda_LD", "veredito"],
          [["T1", t1["z"], f"{ps[0]:.3g}", f"{ph[0]:.3g}", t1["b"], t1["ep"], t1["b"] - 1.96 * t1["ep"],
            t1["b"] + 1.96 * t1["ep"], None, txt_cs(P[T1]), txt_pares(P[T1]), P[T1]["abf_h3"], P[T1]["abf_h4"],
            P[T1]["lambda"], veredito(ph[0], t1["b"], t1["ep"], METADE_FAIRFAX["T1"], P[T1])],
           ["T2", zt2, f"{ps[1]:.3g}", f"{ph[1]:.3g}", b2, e2, b2 - 1.96 * e2, b2 + 1.96 * e2, f"{pq:.3g}", txt_cs(cm),
            txt_pares(cm), cm["abf_h3"], cm["abf_h4"], cm["lambda"], veredito(ph[1], b2, e2, METADE_FAIRFAX["T2"], cm)],
           ["T3", t3["z"], f"{ps[2]:.3g}", f"{ph[2]:.3g}", t3["b"], t3["ep"], t3["b"] - 1.96 * t3["ep"],
            t3["b"] + 1.96 * t3["ep"], None, txt_cs(P[T3]), txt_pares(P[T3]), P[T3]["abf_h3"], P[T3]["abf_h4"],
            P[T3]["lambda"], v3]])
    # --- S3: limite sem LD, com os caches do release 7 (os publicados) e do r8
    linhas = []
    for rel in ("r7", "r8"):
        for q, alvo, nome in (("QTD000081", REP, "repouso: rs2331902 contra o CS do GWAS"),
                              ("QTD000083", LIDER, "LPS 2 h: líder do GWAS contra o CS do repouso")):
            var = variantes(q) if rel == "r8" else H.deduplicar(K.ler_arquivo(
                RAIZ / "research" / "onda2_stx6" / "dados_estimulados" / f"eqtl_{q}_stx6.tsv"))[0]
            cs = P["QTD000081"]["cs_gwas"] if q == "QTD000081" else [v for c in P["QTD000081"]["cs"] for v in c["vars"]]
            z = {(k[0] + OFFSET_B38_B37, k[1], k[2]): v["beta"] / v["se"] for k, v in var.items()}
            zc = [(abs(z[k]), k[0]) for k in cs if k in z]
            mx = max(zc)
            dif = z[alvo] ** 2 - mx[0] ** 2
            linhas.append([rel, nome, z[alvo], len(zc), mx[1], mx[0], math.sqrt(dif) if dif > 0 else 0.0,
                           "sim" if dif >= 16 else "não"])
    grava("limite_sem_ld.tsv", ["release", "comparacao", "z_alvo", "n_CS", "pior_variante_b37", "z_pior",
                                "z_condicional_minimo", "passa_4"], linhas)
    # --- S4: plataforma
    linhas, res = [], {}
    for nome, qs in (("microarray sem Fairfax (mesma sonda)", sorted(SONDA)), ("RNA-seq", RNASEQ),
                     ("microarray com Fairfax", ["QTD000081", *sorted(SONDA)])):
        ok = [q for q in qs if P[q]["rep"]]
        b, e, Q = ivw([(P[q]["rep"]["b"], P[q]["rep"]["ep"]) for q in ok])
        res[nome] = (b, e)
        linhas.append([nome, "+".join(P[q]["estudo"] for q in ok), sum(P[q]["n"] for q in ok), b, e, b - 1.96 * e,
                       b + 1.96 * e, b / e, Q, len(ok) - 1])
    (b1, e1), (b0, e0) = res["microarray sem Fairfax (mesma sonda)"], res["RNA-seq"]
    dz = (b1 - b0) / math.hypot(e1, e0)
    linhas.append(["diferença microarray − RNA-seq", "", None, b1 - b0, math.hypot(e1, e0), b1 - b0 - 1.96 * math.hypot(e1, e0),
                   b1 - b0 + 1.96 * math.hypot(e1, e0), dz, None, None])
    grava("plataforma_rs2331902.tsv", ["grupo", "estudos", "n_total", "b_SD", "ep_SD", "IC95_inf", "IC95_sup", "z", "Q",
                                       "gl_Q"], linhas)
    # --- S5: Kim-Hellmuth
    linhas = []
    for q, c in (("QTD000752", "ctrl"), ("QTD000756", "lps90"), ("QTD000755", "lps6h")):
        cat = {k: v["beta"] / v["se"] for k, v in variantes(q).items()}
        for cod in ("KH", "KHalt"):
            rep = {(l[0], l[1], l[2]): l[5] / l[6] for l in K.ler_arquivo(
                RAIZ / "research" / "onda2_stx6" / "dados_kh" / f"eqtl_{cod}_{c}_stx6.tsv")}
            k = sorted(set(cat) & set(rep))
            linhas.append([P[q]["condicao"], "alelo menor" if cod == "KH" else "ALT", len(k),
                           float(np.corrcoef([cat[x] for x in k], [rep[x] for x in k])[0, 1]), P[q]["risco"]["z"],
                           P[q]["risco"]["b"], P[q]["risco"]["ep"]])
    grava("kh_orientacao.tsv", ["condicao", "codificacao_do_repositorio", "n_var", "correlacao_z", "z_risco_catalogo",
                                "b_risco_SD_catalogo", "ep_SD"], linhas)
    # --- S7: micróglia de iPSC (Adendo 1), bicaudal, Bonferroni com 3
    linhas = []
    for q in ("QTD000763", "QTD000759", "QTD000761", "QTD000762", "QTD000760"):
        x = P[q]["risco"]
        p = 2 * N.cdf(-abs(x["z"]))
        linhas.append([q, P[q]["condicao"], P[q]["n"], x["z"], f"{p:.3g}", "sim" if q in MICROGLIA3 and p < 0.05 / 3 else
                       "não" if q in MICROGLIA3 else "consistência", x["b"], x["ep"], x["b"] - 1.96 * x["ep"],
                       x["b"] + 1.96 * x["ep"], txt_cs(P[q]), txt_pares(P[q]), P[q]["abf_h3"], P[q]["abf_h4"],
                       P[q]["lambda"]])
    grava("microglia_ipsc.tsv", ["dataset", "condicao", "n", "z_risco", "p_bicaudal", "passa_Bonferroni3", "b_SD", "ep_SD",
                                 "IC95_inf", "IC95_sup", "CS_eQTL", "coloc_susie", "abf_H3", "abf_H4", "lambda_LD"], linhas)
    # --- S6: meta cerebral e Fairfax, release 7 × release 8
    gwas, linhas = M.carregar_gwas_regiao(), []
    for gene, traco in (("STX6", "stx6"), ("KIAA1614", "kiaa1614")):
        r7 = {r["dataset_id"]: H.deduplicar(ler_eqtl(r))[0] for r in datasets("ge", gene)}
        r8 = {q: variantes(q, traco) for q in CEREBRO}
        misto = {q: (r8 if q in CEREBRO[3:] else r7)[q] for q in CEREBRO}
        for rel, por in (("r7 (publicado)", r7), ("r8", r8), ("r7 com GTEx v10", misto)):
            meta, _ = H.meta_ivw(por)
            pares, _, tg, te = M.casar(meta, gwas)
            pp5 = C.coloc(tg, te, "cc", "quant", sdY2=1.0)["pp"]
            pp6 = C.coloc(tg, te, "cc", "quant", sdY2=1.0, priors=(1e-4, 1e-4, 1e-6))["pp"]
            l = next((p for p in pares if p["pos"] == LIDER[0]), None)
            linhas.append([gene, rel, len(pares), pp5[3], pp5[4], pp6[3], pp6[4],
                           -l["qtl"]["beta"] / l["qtl"]["se"] if l else None])
    grava("meta_cerebral_r7_r8.tsv", ["gene", "release", "n_var", "H3_p12_1e-5", "H4_p12_1e-5", "H3_p12_1e-6",
                                      "H4_p12_1e-6", "z_risco_meta"], linhas)


if __name__ == "__main__":
    main()
