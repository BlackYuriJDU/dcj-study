#!/usr/bin/env python3
"""Sobreposição de amostras (PRE_REGISTRO.md): correlação de Pearson dos z entre variantes
com p > 0,1 nas duas doenças, fora das regiões excluídas, com erro-padrão por jackknife de
200 blocos contíguos no genoma. Uso: python3 -I sobreposicao.py <dir_harm> <saida.md>"""
import csv, gzip, math, sys
from pathlib import Path
import numpy as np

EXCL = [("6", 25e6, 35e6), ("8", 7.2e6, 12.5e6), ("17", 43.4e6, 44.9e6), ("19", 44.4e6, 46.5e6)]

def carrega(p):
    ch, pos, zs, zt, ps, pt = [], [], [], [], [], []
    with gzip.open(p, "rt") as f:
        for d in csv.DictReader(f, delimiter="\t"):
            c, x = d["chr"], int(d["pos37"])
            if any(c == e[0] and e[1] <= x <= e[2] for e in EXCL):
                continue
            if not c.isdigit():
                continue
            ch.append(int(c)); pos.append(x)
            zs.append(float(d["z_scjd"])); zt.append(float(d["z_sec"]))
            ps.append(float(d["p_scjd"])); pt.append(float(d["p_sec"]))
    return [np.array(v) for v in (ch, pos, zs, zt, ps, pt)]

def main(dh, out):
    linhas = ["| Doença | Variantes casadas | Variantes nulas (p > 0,1 nas duas) | r dos z | EP (jackknife) | Marcada (|r| > 0,05) |", "|---|---|---|---|---|---|"]
    for f in sorted(Path(dh).glob("harm_sCJD_*.tsv.gz")):
        nome = f.name[len("harm_sCJD_"):-len(".tsv.gz")]
        ch, pos, zs, zt, ps, pt = carrega(f)
        m = (ps > 0.1) & (pt > 0.1)
        o = np.lexsort((pos[m], ch[m]))
        a, b = zs[m][o], zt[m][o]
        r = np.corrcoef(a, b)[0, 1]
        k = 200
        idx = np.array_split(np.arange(len(a)), k)
        rj = np.array([np.corrcoef(np.delete(a, i), np.delete(b, i))[0, 1] for i in idx])
        se = math.sqrt((k - 1) / k * np.sum((rj - rj.mean()) ** 2))
        linhas.append(f"| {nome} | {len(zs):,} | {m.sum():,} | {r:+.4f} | {se:.4f} | {'sim' if abs(r) > 0.05 else 'não'} |")
        print(linhas[-1], flush=True)
    Path(out).write_text("\n".join(linhas) + "\n")

if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
