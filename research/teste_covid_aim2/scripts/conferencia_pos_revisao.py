"""Conferência pós-revisão: grave - leve no AIM2 com coorte como covariável (GSE179325) e classificador ancorado
nos próprios não-COVID do GSE174818. Uso: python conferencia_pos_revisao.py (usa os mesmos caminhos do teste_covid.py)"""
import runpy, sys, numpy as np, pandas as pd, statsmodels.formula.api as smf
sys.argv = ['x', '/tmp/work', '/tmp/dl/covid', '/tmp/dl/gse156994/GSE156994_series_matrix.txt.gz', '/tmp/work/h3/gse156994_betas_min.parquet',
            '/mnt/project-files/dcj-study/execucao_v2.1/dados/gse156994_metadados.tsv', '/tmp/dl/epidish/centDHSbloodDMC.m.rda', '/tmp/work/tmp_out']
import os; os.makedirs('/tmp/work/tmp_out', exist_ok=True)
g = runpy.run_path('/mnt/project-files/dcj-study/execucao_v2.1/teste_covid/scripts/teste_covid.py')
D, CEL = g['D'], g['CEL']; L = []
B, d = D['GSE179325']
for cg in ['cg10636246', 'cg17515347']:
    dd = d.copy(); dd['y'] = B.loc[cg, dd.index].values
    dd['grupo'] = pd.Categorical(dd.grupo, ['MILD', 'NEGATIVE', 'SEVERE'])
    m = smf.ols('y ~ C(grupo) + idade + feminino + C(coorte) + ' + ' + '.join(CEL), data=dd).fit()
    t = 'C(grupo)[T.SEVERE]'; ci = m.conf_int().loc[t]
    L.append(f'GSE179325 {cg} grave - leve (células + coorte): {m.params[t]:+.4f} [{ci[0]:+.4f}; {ci[1]:+.4f}] p={m.pvalues[t]:.3g}')
    t = 'C(grupo)[T.NEGATIVE]'; ci = m.conf_int().loc[t]
    L.append(f'GSE179325 {cg} negativo - leve (células + coorte): {m.params[t]:+.4f} [{ci[0]:+.4f}; {ci[1]:+.4f}] p={m.pvalues[t]:.3g}')
# classificador ancorado nos não-COVID do próprio GSE174818
from sklearn.linear_model import LogisticRegression
feats, A, meta = g['feats'], g['A'], g['meta']
ctl = A[meta.caso.values == 0]; med, sd = ctl.median(), ctl.std()
clf = LogisticRegression(C=1.0, max_iter=5000).fit(((A - med) / sd).fillna(0), meta.caso.values)
B4, d4 = D['GSE174818']; X4 = B4.loc[feats].T; ref4 = X4[d4.grupo == 'UTI_SEM_COVID']
p4 = clf.predict_proba(((X4 - ref4.median()) / sd).fillna(0))[:, 1]
for grp in ['UTI_SEM_COVID', 'UTI_COVID']:
    msk = d4.grupo.values == grp; L.append(f'GSE174818 ancorado nos próprios não-COVID: {grp} {int((p4[msk]>=0.5).sum())}/{int(msk.sum())}')
print('\n'.join(L)); open('/mnt/project-files/dcj-study/execucao_v2.1/teste_covid/dados/conferencia_pos_revisao.txt', 'w').write('\n'.join(L))
