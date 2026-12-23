#!/usr/bin/env python3
"""Colocalização (coloc ABF) entre o GWAS de risco da sCJD e um traço quantitativo,
numa janela de um locus, com os alelos orientados pelo GWAS da sCJD (PRE_REGISTRO.md).

ABF de Wakefield com W = 0,2² para o traço quantitativo e para o caso-controle na escala
de log-odds (mesma convenção do pacote R coloc quando se entra com beta e se).

Uso: python3 -I coloc_locus.py <scjd_regiao.tsv> <traco_regiao.tsv> <nome> <saida.tsv>
Colunas esperadas no arquivo do traço: chromosome/base_pair_location (ou hm_*), effect_allele,
other_allele, beta, standard_error, p_value; rsid quando houver.
"""
import csv, json, math, sys
from pathlib import Path
import numpy as np
from scipy.special import logsumexp

COMP = str.maketrans("ACGT", "TGCA")
W = 0.04  # 0,2^2

def labf(beta, se, W=W):
    V = se * se
    r = W / (W + V)
    z = beta / se
    return 0.5 * (np.log1p(-r) + r * z * z)

def coloc(l1, l2, p1=1e-4, p2=1e-4, p12=1e-5):
    a, b = logsumexp(l1), logsumexp(l2)
    s12 = logsumexp(l1 + l2)
    # H3: um causal em cada, variantes diferentes = soma dos produtos fora da diagonal
    off = a + b + np.log1p(-math.exp(min(s12 - a - b, -1e-12)))
    lH = np.array([0.0, math.log(p1) + a, math.log(p2) + b, math.log(p1) + math.log(p2) + off, math.log(p12) + s12])
    return np.exp(lH - logsumexp(lH))

def le(arq):
    with open(arq, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def col(d, *nomes):
    for n in nomes:
        if n in d and d[n] not in ("", "NA", None):
            return d[n]
    return None

def main(fs, ft, nome, saida):
    S = le(fs)
    T = le(ft)
    tpos = {}
    for d in T:
        p = col(d, "pos37", "base_pair_location", "hm_pos")
        if p is None:
            continue
        tpos.setdefault(int(p), []).append(d)
    pares, desc = [], {"sem_par": 0, "alelo_incompativel": 0, "sem_beta": 0}
    for d in S:
        pos = int(d["pos37"])
        cand = tpos.get(pos)
        if not cand:
            desc["sem_par"] += 1
            continue
        ea, oa = d["ea"], d["oa"]
        achou = None
        for t in cand:
            tea = (col(t, "effect_allele") or "").upper()
            toa = (col(t, "other_allele") or "").upper()
            if len(tea) != 1 or len(toa) != 1:
                continue
            pal = {ea, oa} in ({"A", "T"}, {"C", "G"})
            if (tea, toa) == (ea, oa):
                achou, sg = t, 1
            elif (tea, toa) == (oa, ea):
                achou, sg = t, -1
            elif not pal and (tea.translate(COMP), toa.translate(COMP)) == (ea, oa):
                achou, sg = t, 1
            elif not pal and (tea.translate(COMP), toa.translate(COMP)) == (oa, ea):
                achou, sg = t, -1
            if achou:
                break
        if not achou:
            desc["alelo_incompativel"] += 1
            continue
        bt, st = col(achou, "beta"), col(achou, "standard_error")
        bs, ss = d.get("beta_scjd"), d.get("se_scjd")
        if not (bt and st and bs and ss):
            desc["sem_beta"] += 1
            continue
        try:
            bt, st, bs, ss = float(bt), float(st), float(bs), float(ss)
        except ValueError:
            desc["sem_beta"] += 1
            continue
        if st <= 0 or ss <= 0:
            desc["sem_beta"] += 1
            continue
        pares.append((d["rsid"], pos, ea, oa, bs, ss, sg * bt, st))
    if not pares:
        print(json.dumps({"traco": nome, "erro": "sem pares", **desc}))
        return
    arr = np.array([(x[4], x[5], x[6], x[7]) for x in pares], float)
    l1 = labf(arr[:, 0], arr[:, 1])
    l2 = labf(arr[:, 2], arr[:, 3])
    pp5 = coloc(l1, l2, p12=1e-5)
    pp6 = coloc(l1, l2, p12=1e-6)
    i = int(np.argmax(l1 + l2))
    zs = arr[:, 0] / arr[:, 1]
    zt = arr[:, 2] / arr[:, 3]
    js = int(np.argmax(np.abs(zs))); jt = int(np.argmax(np.abs(zt)))
    res = {"traco": nome, "n_pares": len(pares), **{f"PP.H{k}": round(float(pp5[k]), 4) for k in range(5)},
           "PP.H4_p12_1e-6": round(float(pp6[4]), 4),
           "lider_scjd": pares[js][0], "z_scjd_lider": round(float(zs[js]), 2),
           "lider_traco": pares[jt][0], "z_traco_lider": round(float(zt[jt]), 2),
           "mesmo_lider": pares[js][0] == pares[jt][0],
           "variante_top_conjunta": pares[i][0], "pos37_top": pares[i][1],
           "z_scjd_top": round(float(zs[i]), 2), "z_traco_top": round(float(zt[i]), 2),
           "direcao_concordante": bool(zs[i] * zt[i] > 0), **desc}
    Path(saida).write_text(json.dumps(res, indent=1, ensure_ascii=False))
    print(json.dumps(res, ensure_ascii=False), flush=True)

if __name__ == "__main__":
    main(*sys.argv[1:])
