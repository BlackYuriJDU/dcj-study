"""H3: checagens de robustez da inclinação do AIM2 (cg10636246) com a gravidade (MRC) dentro dos casos.
(1) linearidade: spline cúbico natural com 3 graus de liberdade contra a reta (teste F de modelos aninhados);
(2) permutação de Freedman–Lane (2.000): ajusta o modelo sem o MRC, permuta os resíduos, soma-os aos valores ajustados
    e reajusta o modelo completo; estatística = t do MRC (preserva a relação do MRC com as covariáveis).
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
    dc = d.dropna(subset=['y', 'mrc', 'idade', 'feminino', 'B', 'NK', 'CD4T', 'CD8T', 'Mono'])
    lin = smf.ols(f'y ~ mrc + {cov}', data=dc).fit()
    spl = smf.ols(f'y ~ cr(mrc, df=3, constraints="center") + {cov}', data=dc).fit()
    f = anova_lm(lin, spl)
    rng = np.random.default_rng(20261211)
    N = 2000
    red = smf.ols(f'y ~ {cov}', data=dc).fit()
    X = lin.model.exog
    j = lin.model.exog_names.index('mrc')
    XtXi = np.linalg.inv(X.T @ X)
    gl = X.shape[0] - X.shape[1]
    def t_mrc(y):
        b = XtXi @ (X.T @ y)
        r = y - X @ b
        return b[j] / np.sqrt((r @ r / gl) * XtXi[j, j])
    obs = t_mrc(dc.y.values)
    assert np.isclose(obs, lin.tvalues.mrc)
    ajuste, res = red.fittedvalues.values, red.resid.values
    cnt = sum(abs(t_mrc(ajuste + rng.permutation(res))) >= abs(obs) for _ in range(N))
    linhas.append(f'{cg} (n completo = {len(dc)}): inclinação {lin.params.mrc:+.5f} por ponto de MRC (p = {lin.pvalues.mrc:.2g}); spline 3 gl vs reta: F p = {f["Pr(>F)"].iloc[1]:.2f}; '
                  f'Freedman–Lane bilateral (t do MRC): {cnt}/{N} ≥ |observado| → p = {(cnt + 1) / (N + 1):.4f}')
open(out, 'w').write('\n'.join(linhas) + '\n')
print('\n'.join(linhas))
