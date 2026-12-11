"""Conferência pós-revisão: grave - leve no AIM2 com coorte como covariável (GSE179325) e classificador ancorado
nos próprios não-COVID do GSE174818.
Uso: python conferencia_pos_revisao.py DIR_RECORTES DIR_SERIES GSE156994_MATRIX.gz GSE156994_MIN.parquet GSE156994_META.tsv EPIDISH.rda SAIDA_DIR
(os mesmos argumentos do teste_covid.py; grava SAIDA_DIR/conferencia_pos_revisao.txt)"""
import os, runpy, sys, tempfile, numpy as np, pandas as pd, statsmodels.formula.api as smf
from sklearn.linear_model import LogisticRegression
args = sys.argv[1:8]
if len(args) != 7: sys.exit(__doc__)
saida = args[6]
with tempfile.TemporaryDirectory() as tmp:   # as saídas do teste principal não são sobrescritas aqui
    sys.argv = ['teste_covid.py'] + args[:6] + [tmp]
    g = runpy.run_path(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'teste_covid.py'))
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
feats, A, meta = g['feats'], g['A'], g['meta']
ctl = A[meta.caso.values == 0]; med, sd = ctl.median(), ctl.std()
clf = LogisticRegression(C=1.0, max_iter=5000).fit(((A - med) / sd).fillna(0), meta.caso.values)
B4, d4 = D['GSE174818']; X4 = B4.loc[feats].T; ref4 = X4[d4.grupo == 'UTI_SEM_COVID']
p4 = clf.predict_proba(((X4 - ref4.median()) / sd).fillna(0))[:, 1]
for grp in ['UTI_SEM_COVID', 'UTI_COVID']:
    msk = d4.grupo.values == grp; L.append(f'GSE174818 ancorado nos próprios não-COVID: {grp} {int((p4[msk]>=0.5).sum())}/{int(msk.sum())}')
print('\n'.join(L)); os.makedirs(saida, exist_ok=True)
open(os.path.join(saida, 'conferencia_pos_revisao.txt'), 'w').write('\n'.join(L))
