#!/usr/bin/env python3
"""coloc ABF (Giambartolomei 2014; mesmas fórmulas do pacote R coloc para entrada por p-valor
em caso-controle) nos loci que passaram, janela de ±250 kb (PRE_REGISTRO.md).

V = 1/(2 N f(1-f) s(1-s)), W = 0,2², z de p. Priors p1 = p2 = 1e-4 e p12 = 1e-5 (e 1e-6).
Uso: python3 -I coloc_abf.py <harm.tsv.gz> <loci.tsv> <saida.tsv> <N_scjd> <s_scjd> <N_sec> <s_sec>
"""
import sys
import numpy as np
import pandas as pd
from scipy.special import logsumexp
from scipy.stats import norm

def labf(z, f, N, s, W=0.04):
    V = 1.0 / (2 * N * f * (1 - f) * s * (1 - s))
    r = W / (W + V)
    return 0.5 * (np.log(1 - r) + r * z * z)

def coloc(l1, l2, p1=1e-4, p2=1e-4, p12=1e-5):
    a = logsumexp(l1); b = logsumexp(l2)
    s12 = l1 + l2
    lH = np.array([
        0.0,
        np.log(p1) + a,
        np.log(p2) + b,
        np.log(p1) + np.log(p2) + a + b + np.log1p(-np.exp(logsumexp(s12) - a - b)) if logsumexp(s12) < a + b else -np.inf,
        np.log(p12) + logsumexp(s12),
    ])
    return np.exp(lH - logsumexp(lH))

def main(harm, loci, saida, N1, s1, N2, s2):
    N1, s1, N2, s2 = float(N1), float(s1), float(N2), float(s2)
    d = pd.read_csv(harm, sep="\t", dtype={"chr": str})
    L = pd.read_csv(loci, sep="\t", dtype={"chr": str})
    L = L[L["criterio"] != "criterio"].drop_duplicates("rsid")
    out = []
    for _, r in L.iterrows():
        w = d[(d["chr"] == r["chr"]) & ((d["pos37"] - int(r["pos37"])).abs() <= 250_000)]
        w = w[(w["eaf_scjd"] > 0.01) & (w["eaf_scjd"] < 0.99)]
        f = np.minimum(w["eaf_scjd"].values, 1 - w["eaf_scjd"].values)
        z1 = norm.isf(np.clip(w["p_scjd"].values, 1e-300, 1) / 2)
        z2 = norm.isf(np.clip(w["p_sec"].values, 1e-300, 1) / 2)
        l1, l2 = labf(z1, f, N1, s1), labf(z2, f, N2, s2)
        pp5 = coloc(l1, l2, p12=1e-5)
        pp6 = coloc(l1, l2, p12=1e-6)
        out.append({"criterio": r["criterio"], "rsid": r["rsid"], "chr": r["chr"], "pos37": r["pos37"], "n_variantes": len(w),
                    **{f"PP.H{i}": round(float(pp5[i]), 4) for i in range(5)}, "PP.H4_p12_1e-6": round(float(pp6[4]), 4)})
    pd.DataFrame(out).to_csv(saida, sep="\t", index=False)
    print(pd.DataFrame(out).to_string(), flush=True)

if __name__ == "__main__":
    main(*sys.argv[1:])
