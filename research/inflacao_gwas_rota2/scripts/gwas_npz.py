"""Padroniza os GWAS (z no alelo de efeito) para p1.py e secundarios.py. Lewy está em GRCh38: casa por rsID com o bim do 1000G (GRCh37).
Uso: python -I gwas_npz.py <arquivo> <saida.npz> [pasta plink, se GRCh38]"""
import glob, sys
import numpy as np, pandas as pd
from scipy.stats import chi2
f, s = sys.argv[1:3]; plink = sys.argv[3] if len(sys.argv) > 3 else None
cab = pd.read_csv(f, sep='\t', nrows=3).columns; q = [c for c in ('variant_id', 'rsid', 'rs_id', 'chromosome', 'base_pair_location', 'effect_allele', 'other_allele', 'beta', 'standard_error', 'p_value') if c in cab]
P = []
for g in pd.read_csv(f, sep='\t', usecols=q, dtype={'chromosome': str, **{k: str for k in ('variant_id', 'rsid', 'rs_id') if k in q}}, chunksize=2_000_000):
    g = g[g.effect_allele.str.len().eq(1) & g.other_allele.str.len().eq(1) & g.chromosome.isin([str(i) for i in range(1, 23)])]
    P.append(g.dropna(subset=['beta', 'standard_error']))
g = pd.concat(P); g['chromosome'] = g.chromosome.astype(int); g = g[g.standard_error > 0]
if plink:
    b = pd.concat([pd.read_csv(x, sep=r'\s+', header=None, usecols=[0, 1, 3], names=['c', 'rs', 'cm', 'bp', 'a', 'b']) for x in glob.glob(f'{plink}/*.bim')])
    g = g.merge(b, left_on=['variant_id', 'chromosome'], right_on=['rs', 'c']); g['base_pair_location'] = g.bp
# módulo do z pelo p quando beta e ep vêm arredondados; sinal pelo beta
x = np.sqrt(chi2.isf(g.p_value.clip(lower=1e-300), 1)); zb = g.beta / g.standard_error; z = np.where(np.isfinite(x) & (g.beta != 0), np.sign(g.beta) * x, zb)
print(f, len(g), 'corr z(p) x z(beta)', np.corrcoef(z, zb)[0, 1], 'chi2 médio', np.mean(z ** 2), 'lambda', np.median(z ** 2) / .4549)
np.savez(s, chr=g.chromosome, bp=g.base_pair_location.astype(int), a1=g.effect_allele.str.upper().to_numpy(str), a2=g.other_allele.str.upper().to_numpy(str), z=z, ep=g.standard_error)
