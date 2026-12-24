#!/usr/bin/env python3
"""Refaz, só com os arquivos versionados em `dados/`, as colocalizações e a MR do relatório, e acrescenta as
sensibilidades da emenda 3: z recuperado do p (o Cadby publica beta e EP com um a dois algarismos), poda pré-registrada
r² < 0,001, MR sem um e sem dois locos, e o segundo sinal do sulfatídeo. Da emenda 4: o cérebro na escala do
desvio-padrão, a razão de Wald com os dois sinais ajustados um pelo outro e a orientação do instrumento palindrômico.

Uso (na raiz): .venv/bin/python -I research/sulfatideo_gal3st1/scripts/reanalise.py   (segundos)
Grava resultados/reanalise.json.
"""
import csv
import gzip
import json
import math
import sys
import tempfile
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy.stats import chi2, norm

AQUI = Path(__file__).resolve().parent
sys.path.insert(0, str(AQUI))
import mr  # noqa: E402
from coloc_locus import coloc, labf  # noqa: E402

DADOS = AQUI.parent / "dados"
N_LIPIDIO, N_CEREBRO = 6057, 1016
LIDER, MISSENSE, SEGUNDO = "30950360", "30953295", "31186297"


def tabela(nome):
    with gzip.open(DADOS / nome, "rt", encoding="utf-8") as f:
        return list(csv.DictReader((x for x in f if not x.startswith("#")), delimiter="\t"))


def z_do_p(beta, p):
    """z com o sinal do beta e o módulo do p bilateral."""
    return math.copysign(norm.isf(min(p, 1.0) / 2), beta)


def dosagens(nome):
    return {(r.get("chr", "22"), r["pos_b37"]): r for r in tabela(nome)}


def vetor(r):
    return np.array([int(c) for c in r["dosagens"]], float)


def pp(l1, l2):
    a, b = coloc(l1, l2, p12=1e-5), coloc(l1, l2, p12=1e-6)
    return {"PP.H1": round(float(a[1]), 4), "PP.H3": round(float(a[3]), 4), "PP.H4": round(float(a[4]), 4),
            "PP.H4_p12_1e-6": round(float(b[4]), 4)}


def colocalizacoes():
    ld = dosagens("ld_1000g_eur_gal3st1.tsv.gz")
    saida = {}
    for locus in ("gal3st1", "prnp", "stx6", "cerebro"):
        L = tabela(f"pares_{locus}.tsv.gz")
        l1 = labf(np.array([float(r["beta_scjd"]) for r in L]), np.array([float(r["se_scjd"]) for r in L]))
        for t in [c[5:] for c in L[0] if c.startswith("beta_") and c != "beta_scjd"]:
            b, s = (np.array([float(r[f"{q}_{t}"]) for r in L]) for q in ("beta", "se"))
            saida[f"{locus}:{t}"] = {"n_pares": len(L), "publicado": pp(l1, labf(b, s))}
            if locus == "cerebro":
                k = next(i for i, r in enumerate(L) if r["pos37"] == MISSENSE)
                # O traço do cérebro não tem desvio-padrão 1, e o W = 0,2² do coloc é em desvios-padrão: refaz o beta a partir do z
                f = np.array([float(r["freq_ea_cerebro"]) for r in L])
                ep = 1 / np.sqrt(2 * f * (1 - f) * N_CEREBRO)
                saida[f"{locus}:{t}"].update(z_rs2267161=round(b[k] / s[k], 2), freq_ea_rs2267161=float(L[k]["freq_ea_cerebro"]),
                                             dp_implicito=round(float(np.median(s / ep)), 3), em_desvios_padrao=pp(l1, labf(b / s * ep, ep)))
            if locus != "gal3st1":
                continue
            i = [k for k, r in enumerate(L) if ("22", r["pos37"]) in ld]
            f = np.array([float(ld["22", L[k]["pos37"]]["freq_alt_eur"]) for k in i])
            z = np.array([z_do_p(float(L[k][f"beta_{t}"]), float(L[k][f"p_{t}"])) for k in i])
            ep = 1 / np.sqrt(2 * f * (1 - f) * (N_LIPIDIO + z * z))
            saida[f"{locus}:{t}"]["z_do_p"] = {"n_pares": len(i), **pp(l1[i], labf(z * ep, ep))}
    return saida


def exposicao():
    """Variantes da MR fora do locus, com o beta do desfecho no alelo da exposição, e as dosagens por cromossomo."""
    ref = {}
    for (c, p), r in dosagens("ld_1000g_eur_mr.tsv.gz").items():
        ref.setdefault(c, []).append((int(p), vetor(r)))
    reg = []
    with open(DADOS / "mr_pares.tsv", encoding="utf-8") as f:
        for d in csv.DictReader(f, delimiter="\t"):
            if d["chr"] == "22" and 30_400_000 <= int(d["pos37"]) <= 31_500_000:
                continue
            b = mr.orienta(d["ea_exp"], d["oa_exp"], d["ea_out"], d["oa_out"], float(d["beta_out"]))
            if b is not None:
                reg.append({**d, "b": b})
    return reg, ref


def palindromica(d):
    return {d["ea_exp"], d["oa_exp"]} in ({"A", "T"}, {"C", "G"})


def orientacao_por_ld(chrom, pos, r2=0.95):
    """Vizinhas não palindrômicas em LD forte com um instrumento palindrômico: se ele estivesse na fita trocada, a razão de Wald
    dele teria o sinal contrário ao delas. Não precisa saber qual alelo o painel conta."""
    reg, ref = exposicao()
    g, alvo = dict(ref[chrom]), next(d for d in reg if (d["chr"], int(d["pos37"])) == (chrom, pos))
    viz = [d["b"] / float(d["beta_exp"]) for d in reg if d["chr"] == chrom and not palindromica(d) and int(d["pos37"]) in g
           and np.corrcoef(g[int(d["pos37"])], g[pos])[0, 1] ** 2 >= r2]
    w = alvo["b"] / float(alvo["beta_exp"])
    return {"instrumento": f"{chrom}:{pos}", "wald": round(w, 3), "vizinhas": len(viz), "mesmo_sinal": sum(v * w > 0 for v in viz),
            "wald_min": round(min(viz), 3), "wald_max": round(max(viz), 3)}


def instrumentos(r2):
    reg, ref = exposicao()
    with tempfile.TemporaryDirectory() as tmp:
        for c, v in ref.items():
            np.savez(f"{tmp}/chr{c}.npz", pos=np.array([p for p, _ in v]), geno=np.array([g for _, g in v]))
        return mr.poda(reg, tmp, r2=r2)


def ivw(q):
    bx, by, sy = (np.array([float(d[k]) for d in q]) for k in ("beta_exp", "b", "se_out"))
    b, se = mr.ivw(bx, by, sy)
    r = {"n": len(q), "beta": round(b, 4), "se": round(se, 4), "p": float(f"{2 * norm.sf(abs(b / se)):.2g}")}
    if len(q) > 1:
        Q = float((((by - b * bx) / sy) ** 2).sum())
        r.update(Q=round(Q, 2), Q_p=round(float(chi2.sf(Q, len(q) - 1)), 3))
    return r


def randomizacao():
    saida = {}
    for r2 in (0.001, 0.01):
        q = instrumentos(r2)
        loc = sorted({d["chr"] for d in q}, key=int)
        e = mr.egger(*(np.array([float(d[k]) for d in q]) for k in ("beta_exp", "b", "se_out")))
        saida[f"r2<{r2}"] = {
            "instrumentos": [f"{d['chr']}:{d['pos37']}" for d in q],
            "palindromicos": [f"{d['chr']}:{d['pos37']}" for d in q if palindromica(d)],
            "todos": ivw(q), "egger": {k: round(v, 4) for k, v in zip(("beta", "se", "intercepto", "intercepto_se"), e)},
            "sem_um_cromossomo": {c: ivw([d for d in q if d["chr"] != c]) for c in loc},
            "sem_dois_cromossomos": {f"{a}+{b}": ivw([d for d in q if d["chr"] not in (a, b)]) for a, b in combinations(loc, 2)}}
    saida["palindromico_por_ld"] = orientacao_por_ld("17", 37400025)
    return saida


def wald_cis():
    """Razões de Wald no locus, com o beta do lipídio a partir do p e da frequência do painel."""
    ld = dosagens("ld_1000g_eur_gal3st1.tsv.gz")
    L = {r["pos37"]: r for r in tabela("pares_gal3st1.tsv.gz")}
    saida = {}
    for nome, p in (("rs2267158", LIDER), ("rs2267161", MISSENSE), ("rs1040422_segundo_sinal", SEGUNDO)):
        r = L[p]
        f = float(ld["22", p]["freq_alt_eur"])
        z = z_do_p(float(r["beta_total"]), float(r["p_total"]))
        ep = 1 / math.sqrt(2 * f * (1 - f) * (N_LIPIDIO + z * z))
        by, sy = float(r["beta_scjd"]), float(r["se_scjd"])
        saida[nome] = {"pos37": int(p), "z_sulfatideo": round(z, 2), "beta_sulfatideo": round(z * ep, 3), "F": round(z * z, 1),
                       "z_scjd": round(by / sy, 2), "p_scjd": float(r["p_scjd"]), "wald": round(by / (z * ep), 3),
                       "wald_se": round(abs(sy / (z * ep)), 3)}
        g, h = vetor(ld["22", p]), vetor(ld["22", LIDER])
        saida[nome]["r2_com_lider"] = round(float(np.corrcoef(g, h)[0, 1] ** 2), 4)
    a, b = saida["rs2267158"], saida["rs1040422_segundo_sinal"]
    z = (a["wald"] - b["wald"]) / math.hypot(a["wald_se"], b["wald_se"])
    saida["diferenca_lider_menos_segundo"] = {"z": round(z, 2), "p": round(float(2 * norm.sf(abs(z))), 4)}
    saida["ajustados_um_pelo_outro"] = wald_conjunto(L, ld)
    return saida


def wald_conjunto(L, ld):
    """As mesmas razões com cada sinal ajustado pelo outro (r de 503 europeus), beta e EP publicados, e o erro dos dois lados."""
    def dose(p):
        v = vetor(ld["22", p])
        return v if L[p]["ea"] == ld["22", p]["alt"] else 2 - v
    r = float(np.corrcoef(dose(LIDER), dose(SEGUNDO))[0, 1])
    inv = np.linalg.inv(np.array([[1, r], [r, 1]]))

    def conjunto(t):
        b, s = (np.array([float(L[p][f"{q}_{t}"]) for p in (LIDER, SEGUNDO)]) for q in ("beta", "se"))
        return inv @ (b / s) * s, np.sqrt(np.diag(inv)) * s
    (y, sy), (x, sx) = conjunto("scjd"), conjunto("total")
    w, ep = y / x, np.sqrt(sy ** 2 / x ** 2 + y ** 2 * sx ** 2 / x ** 4)
    z = (w[0] - w[1]) / math.hypot(*ep)
    return {"r": round(r, 3), "wald": [round(float(v), 3) for v in w], "wald_se": [round(float(v), 3) for v in ep],
            "z": round(float(z), 2), "p": round(float(2 * norm.sf(abs(z))), 4)}


def tudo():
    return {"coloc": colocalizacoes(), "mr": randomizacao(), "wald_cis": wald_cis()}


if __name__ == "__main__":
    r = tudo()
    (AQUI.parent / "resultados" / "reanalise.json").write_text(json.dumps(r, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps(r["coloc"], ensure_ascii=False)); print(json.dumps(r["mr"])); print(json.dumps(r["wald_cis"]))
