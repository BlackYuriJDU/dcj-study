"""H3: checagens de robustez da inclinação do AIM2 (cg10636246) com a gravidade (MRC) dentro dos casos.
(1) linearidade: spline cúbico natural com 3 graus de liberdade contra a reta (teste F de modelos aninhados);
(2) permutação: 2.000 permutações do MRC entre os casos, estatística = coeficiente do MRC.
Modelo: β ~ MRC + idade + sexo + 5 frações celulares (EpiDISH RPC; Neutro fora por colinearidade).
Uso: python h3_robustez.py BETAS_MIN.parquet METADADOS.tsv PROPORCOES_CELULARES.tsv SAIDA.txt"""
import sys, numpy as np, pandas as pd, statsmodels.formula.api as smf
from statsmodels.stats.anova import anova_lm
bmin_p, meta_p, cel_p, out = sys.argv[1:5]
meta = pd.read_csv(meta_p, sep='\t').set_index('gsm')
cels = pd.read_csv(cel_p, sep='\t', index_col=0)
B = pd.read_parquet(bmin_p, columns=list(meta.index))
d = meta.join(cels)
d = d[(d.caso == 1) & d.mrc.notna()].copy()
cov = 'idade + feminino + B + NK + CD4T + CD8T + Mono'
linhas = [f'Casos com MRC: n = {len(d)}']
for cg in ['cg10636246', 'cg17515347']:
    d['y'] = B.loc[cg, d.index].values
    lin = smf.ols(f'y ~ mrc + {cov}', data=d).fit()
    spl = smf.ols(f'y ~ cr(mrc, df=3, constraints="center") + {cov}', data=d).fit()
    f = anova_lm(lin, spl)
    rng = np.random.default_rng(20261211); obs = lin.params.mrc; cnt = 0; N = 2000
    for _ in range(N):
        dp = d.copy(); dp['mrc'] = rng.permutation(dp.mrc.values)
        if abs(smf.ols(f'y ~ mrc + {cov}', data=dp).fit().params.mrc) >= abs(obs): cnt += 1
    linhas.append(f'{cg}: inclinação {obs:+.5f} por ponto de MRC (p = {lin.pvalues.mrc:.2g}); spline 3 gl vs reta: F p = {f["Pr(>F)"].iloc[1]:.2f}; '
                  f'permutação bilateral: {cnt}/{N} ≥ |observado| → p = {(cnt + 1) / (N + 1):.4f}')
open(out, 'w').write('\n'.join(linhas) + '\n'); print('\n'.join(linhas))
