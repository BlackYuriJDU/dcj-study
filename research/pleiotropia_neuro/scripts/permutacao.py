#!/usr/bin/env python3
"""Nulo por permutação (PRE_REGISTRO.md, controle 2): o p da doença secundária é embaralhado
entre blocos contíguos do genoma (blocos de 3.000 variantes, que preservam o LD dentro do
bloco), 100 vezes. Em cada permutação conto os loci novos de sCJD (condFDR < 0,01 e < 0,01/6,
fora de PRNP, STX6 e GAL3ST1 e com p ≥ 5e-8), agrupados por distância (500 kb).
Uso: python3 -I permutacao.py <harm.tsv.gz> <dir_ref> <dir_poda> <saida.json> [n_perm]
"""
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import cfdr as C

def conta_novos(d, col, lim):
    c = d[(d[col] < lim)]
    c = c[[C.perto_de_conhecido(a, b) == "" for a, b in zip(c["chr"], c["pos37"])]]
    c = c[c["p_scjd"] >= 5e-8].sort_values(col)
    n, usados = 0, []
    for ch, pos in zip(c["chr"], c["pos37"]):
        if any(ch == a and abs(pos - b) <= 500_000 for a, b in usados):
            continue
        usados.append((ch, pos)); n += 1
    return n

def main(harm, dref, dpoda, saida, nperm=100):
    nperm = int(nperm)
    d = C.le_harm(harm)
    d = d.sort_values(["chr", "pos37"], key=lambda s: s.astype(int) if s.name == "chr" else s).reset_index(drop=True)
    conj = C.conjuntos_podados(d, dref, dpoda)
    bs = C.bins(d["p_scjd"].values)
    q = d["p_sec"].values.copy()
    blocos = np.array_split(np.arange(len(d)), max(1, len(d) // 3000))
    res = []
    for k in range(nperm):
        rng = np.random.default_rng(777 + k)
        ordem = rng.permutation(len(blocos))
        qp = np.concatenate([q[blocos[i]] for i in ordem])
        bq = C.bins(qp)
        F = C.grade_fdr(bs, bq, conj)
        dd = d[["chr", "pos37", "p_scjd"]].copy()
        dd["cf"] = F[bs, bq]
        res.append({"perm": k, "novos_fraco": conta_novos(dd, "cf", 0.01), "novos_forte": conta_novos(dd, "cf", 0.01 / 6)})
        print(res[-1], flush=True)
    fr = np.array([r["novos_fraco"] for r in res]); fo = np.array([r["novos_forte"] for r in res])
    resumo = {"harm": harm, "n_perm": nperm, "novos_fraco_media": float(fr.mean()), "novos_fraco_p95": float(np.percentile(fr, 95)),
              "novos_forte_media": float(fo.mean()), "novos_forte_p95": float(np.percentile(fo, 95)), "por_perm": res}
    Path(saida).write_text(json.dumps(resumo, indent=1))

if __name__ == "__main__":
    main(*sys.argv[1:])
