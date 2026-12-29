"""O que a inflação faz com PRNP, STX6 e GAL3ST1: p corrigido, folga até 5e-8 e de que lado (casos ou controles) está o desvio de frequência.
Uso: python -I loci.py <GCST90001389.tsv.gz> tabela.npz resultados/p1.json resultados/loci.json"""
import json, sys
import numpy as np, pandas as pd
from scipy.stats import chi2
P = 4110 / 17679; LOCI = {'PRNP': (20, 3680251, 5680251), 'STX6': (1, 179961245, 181961245), 'GAL3ST1': (22, 29950360, 31950360)}
d = pd.read_csv(sys.argv[1], sep='\t', usecols=['chromosome', 'base_pair_location', 'effect_allele', 'other_allele', 'effect_allele_frequency', 'beta', 'standard_error', 'p_value']); d['x2'] = (d.beta / d.standard_error) ** 2
d = d[np.isfinite(d.x2)]; t = np.load(sys.argv[2]); a = json.load(open(sys.argv[3])); a = a.get('calibrado', a); A = {'a_central': a['a'], 'a_superior': a['ic'][1], 'intercepto_ldsc': 1.062}
e = t['fu']; f_ = np.where(np.abs(t['f'] - e) <= np.abs(1 - t['f'] - e), t['f'], 1 - t['f']); s_ = np.sqrt(f_ * (1 - f_)); X = np.stack([e] + [t[p] for p in ('CEU', 'FIN', 'GBR', 'IBS', 'TSI')] + [np.ones(len(e))], 1)
def resto(c):                                                    # frequência combinada menos a esperada pelas populações, ajuste fora do cromossomo
    m = (np.abs(e - .5) > .1) & (t['chr'] != c) & (np.minimum(f_, 1 - f_) >= .01); W = 1 / s_[m]; b = np.linalg.lstsq(X[m] * W[:, None], f_[m] * W, rcond=None)[0]; r = f_ - X @ b
    return r, float((r[m] * W).std())
r = {'divisores': A, 'loci': {}, 'sugestivos': {'arquivo': int((chi2.sf(d.x2, 1) < 1e-5).sum()), **{k: int((chi2.sf(d.x2 / v, 1) < 1e-5).sum()) for k, v in A.items()}}}; lim = chi2.isf(5e-8, 1)
for n, (c, x, y) in LOCI.items():
    q = d[(d.chromosome == c) & d.base_pair_location.between(x, y)]; i = q.x2.idxmax(); s = q.loc[i]; o = dict(chr=c, bp=int(s.base_pair_location), chi2=float(s.x2), p=float(chi2.sf(s.x2, 1)), p_corrigido={k: float(chi2.sf(s.x2 / v, 1)) for k, v in A.items()}, divisor_que_derruba=float(s.x2 / lim))
    m = (t['chr'] == c) & (t['bp'] >= x) & (t['bp'] <= y); z = (t['beta'][m] / t['ep'][m]) ** 2; j = np.flatnonzero(m)[np.argmax(z)]; fu = t['fu'][j]; f = min((t['f'][j], 1 - t['f'][j]), key=lambda v: abs(v - fu)); dl = t['beta'][j] * f * (1 - f)
    info = 1 / (2 * f * (1 - f) * t['ep'][j] ** 2) / (17679 * P * (1 - P)); o['snp_da_tabela'] = dict(bp=int(t['bp'][j]), omni=bool(t['omni'][j]), chi2=float(z.max()), informacao=float(info), f_uk=float(fu), f_casos=float(f + (1 - P) * dl), f_controles=float(f - P * dl), casos_menos_uk=float(f + (1 - P) * dl - fu), controles_menos_uk=float(f - P * dl - fu))
    r['loci'][n] = o; print(n, json.dumps(o))
    rs, dp = resto(c); o['snp_da_tabela'].update(desvio_casos=float(rs[j] + (1 - P) * dl), desvio_controles=float(rs[j] - P * dl), dp_tipico=dp * float(s_[j])); print('  desvio da população: casos %.4f controles %.4f (dp típico %.4f)' % (rs[j] + (1 - P) * dl, rs[j] - P * dl, dp * s_[j]))
    k = np.flatnonzero(m)[z > .5 * z.max()]; print('  tipados com chi2 > metade do líder:', int(t['omni'][k].sum()), 'de', len(k), 'maior tipado', float(((t['beta'][k] / t['ep'][k]) ** 2)[t['omni'][k]].max(initial=0))); o['maior_chi2_tipado'] = float(((t['beta'][k] / t['ep'][k]) ** 2)[t['omni'][k]].max(initial=0))
print(r['sugestivos']); json.dump(r, open(sys.argv[4], 'w'), indent=1, ensure_ascii=False)
