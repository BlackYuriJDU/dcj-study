"""O que a inflação plana faz com PRNP, GAL3ST1, STX6 e com os sinais fracos.

z² do arquivo dividido por (1+c), com c do modelo só com inflação e o limite superior de 95%; depois soma, por Stouffer com pesos
sqrt(N P(1-P)), a replicação independente de Jones 2020 (Tabela 1: 1.098 casos, 498.016 controles), que não é corrigida.

Uso: python -I loci.py GWAS.tsv.gz resultados/teste.json resultados/loci.json
"""
import json, sys
import numpy as np, pandas as pd
from scipy.stats import norm, chi2

SNPS = {'PRNP': ('rs1799990', 20, 4680251), 'GAL3ST1': ('rs2267161', 22, 30953295), 'STX6': ('rs3747957', 1, 180953853),
        'PDIA4': ('rs9065', 7, 148700849), 'BMERB1': ('rs6498552', 16, 15539901)}
P_REP = {'PRNP': .0049, 'GAL3ST1': .042, 'STX6': .0034, 'PDIA4': .88, 'BMERB1': .17}      # todas com o mesmo sentido da descoberta (Tabela 1)


def corrige(z, c):
    return float(chi2.sf(z * z / (1 + c), 1))


def junta(zd, pr, n1=(4110, 13569), n2=(1098, 498016)):
    w = [np.sqrt(a * b / (a + b)) for a, b in (n1, n2)]; return float(2 * norm.sf((w[0] * abs(zd) + w[1] * norm.isf(pr / 2)) / np.hypot(*w)))


if __name__ == '__main__':
    g = pd.read_csv(sys.argv[1], sep='\t', usecols=['chromosome', 'base_pair_location', 'beta', 'standard_error', 'p_value']); g['z'] = g.beta / g.standard_error
    t = json.load(open(sys.argv[2]))['principal']; c, cs = t['c_so_c'], t['c_so_c'] + 1.96 * t['ep_c_so_c']; r = dict(c=c, c_sup=cs, loci={})
    for k, (rs, ch, bp) in SNPS.items():
        z = float(g.z[(g.chromosome == ch) & (g.base_pair_location == bp)].iloc[0])
        r['loci'][k] = dict(snp=rs, z=z, p=corrige(z, 0), p_c=corrige(z, c), p_c_sup=corrige(z, cs), p_replicacao=P_REP[k], p_junto_c=junta(z / np.sqrt(1 + c), P_REP[k]), p_junto_c_sup=junta(z / np.sqrt(1 + cs), P_REP[k]))
        print(k, {a: (f'{b:.2g}' if isinstance(b, float) else b) for a, b in r['loci'][k].items()})
    x = g.z ** 2; r['variantes'] = {nome: [int((x / (1 + v) > chi2.isf(p, 1)).sum()) for v in (0, c, cs)] for nome, p in (('p<5e-8', 5e-8), ('p<1e-5', 1e-5), ('p<1e-3', 1e-3))}
    r['inflacao_para_perder'] = {k: float(v['z'] ** 2 / chi2.isf(5e-8, 1) - 1) for k, v in r['loci'].items()}; print(r['variantes'], r['inflacao_para_perder'])
    json.dump(r, open(sys.argv[3], 'w'), indent=1, ensure_ascii=False)
