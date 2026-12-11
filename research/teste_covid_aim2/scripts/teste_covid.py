"""Teste pré-registrado (PRE_REGISTRO.md): AIM2 e classificador congelado dos 38 CpGs da sCJD em doença grave não priônica.
Entradas: recortes de CpGs (extrai_cpgs.py) de GSE179325, GSE199591, GSE174818; series matrix das três;
betas dos autores e betas mínimos do GSE156994; metadados do GSE156994; referência EpiDISH.
Uso: python teste_covid.py DIR_RECORTES DIR_SERIES GSE156994_MATRIX.gz GSE156994_MIN.parquet GSE156994_META.tsv EPIDISH.rda SAIDA_DIR"""
import sys, gzip, re, numpy as np, pandas as pd, statsmodels.api as sm, statsmodels.formula.api as smf, rdata
from statsmodels.stats.proportion import proportion_confint
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold
dsub, dser, m156, min156, meta156p, rda, out = sys.argv[1:8]
import os
CG38 = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'dados', 'cpgs38.txt')).read().split()
AIM2 = ['cg10636246', 'cg17515347']; CEL = ['Neutro', 'B', 'NK', 'CD4T', 'CD8T', 'Mono']
L = []
def log(s=''): L.append(s); print(s)
ref = rdata.conversion.convert(rdata.parser.parse_file(rda))['centDHSbloodDMC.m'].to_pandas()
def deconv(B):
    common = ref.index.intersection(B.index); R = ref.loc[common]; res = {}
    for g in B.columns:
        y = B.loc[common, g]; ok = y.notna()
        # como o EpiDISH::DoRPC: rlm(amostra ~ referência) com intercepto, descartado antes de truncar e normalizar
        X = sm.add_constant(R[ok].values, has_constant='add')
        w = np.clip(sm.RLM(y[ok].values, X, M=sm.robust.norms.HuberT()).fit(maxiter=200).params[1:], 0, None)
        res[g] = w / w.sum()
    return pd.DataFrame(res, index=R.columns).T, len(common)
def series_meta(path):
    rows = {}
    with gzip.open(path, 'rt') as f:
        for l in f:
            if l.startswith('!series_matrix_table_begin'): break
            if l.startswith('!Sample_title') or l.startswith('!Sample_description'):
                rows.setdefault(l.split('\t')[0], []).append([x.strip().strip('"') for x in l.rstrip('\n').split('\t')[1:]])
            if l.startswith('!Sample_characteristics_ch1'):
                v = [x.strip().strip('"') for x in l.rstrip('\n').split('\t')[1:]]
                rows[v[0].split(':')[0].strip()] = [[x.split(':', 1)[1].strip() if ':' in x else x for x in v]]
    return {k: v for k, v in rows.items()}
def load(g):
    B = pd.read_csv(f'{dsub}/sub_{g}.tsv', sep='\t', index_col=0).apply(pd.to_numeric, errors='coerce')
    return B
# ---------- metadados ----------
M = {}
s = series_meta(f'{dser}/GSE179325_series_matrix.txt.gz')
ids = [re.search(r'\[([^\]]+)\]', t).group(1) for t in s['!Sample_title'][0]]
M['GSE179325'] = pd.DataFrame({'id': ids, 'grupo': s['disease state'][0], 'idade': pd.to_numeric(s['age'][0], errors='coerce'),
                               'feminino': [int(x == 'F') for x in s['gender'][0]], 'coorte': s['cohort'][0]}).set_index('id')
s = series_meta(f'{dser}/GSE199591_series_matrix.txt.gz')
M['GSE199591'] = pd.DataFrame({'id': s['!Sample_title'][0], 'grupo': [x.upper() for x in s['clinical evolution'][0]],
                               'idade': pd.to_numeric(s['age'][0], errors='coerce'), 'feminino': [int(x == 'F') for x in s['Sex'][0]]}).set_index('id')
s = series_meta(f'{dser}/GSE174818_series_matrix.txt.gz')
desc = s['!Sample_description'][-1]
M['GSE174818'] = pd.DataFrame({'id': desc, 'grupo': ['UTI_COVID' if x == '1' else 'UTI_SEM_COVID' for x in s['covid status'][0]],
                               'obito': pd.to_numeric(s['death'][0]), 'idade': pd.to_numeric(s['age'][0], errors='coerce'),
                               'feminino': [int(x == 'F') for x in s['Sex'][0]]}).set_index('id')
D = {}
for g in M:
    B = load(g); cols = [c for c in B.columns if c in M[g].index]
    log(f'{g}: {len(cols)}/{len(M[g])} amostras casadas; grupos {M[g].loc[cols].grupo.value_counts().to_dict()}')
    CC, nref = deconv(B[cols]); log(f'   EpiDISH: {nref}/333 CpGs de referência')
    D[g] = (B[cols], M[g].loc[cols].join(CC))
# ---------- 1) AIM2 ----------
log('\n== 1) AIM2 (Δβ ajustado por idade, sexo e 6 frações celulares; sensibilidade sem células) ==')
rows = []
def contraste(g, ref_grp, alvo_grps, extra=''):
    B, d = D[g]
    for cg in AIM2 + ['cg03546163']:
        if cg not in B.index: log(f'{g} {cg}: ausente na matriz dos autores'); continue
        dd = d.copy(); dd['y'] = B.loc[cg, dd.index].values
        dd['grupo'] = pd.Categorical(dd.grupo, categories=[ref_grp] + alvo_grps)
        for cel, f in [('com_celulas', 'y ~ C(grupo) + idade + feminino + ' + ' + '.join(CEL) + extra), ('sem_celulas', 'y ~ C(grupo) + idade + feminino' + extra)]:
            m = smf.ols(f, data=dd).fit()
            for a in alvo_grps:
                t = f'C(grupo)[T.{a}]'; ci = m.conf_int().loc[t]
                rows.append(dict(coorte=g, cpg=cg, contraste=f'{a} - {ref_grp}', ajuste=cel, delta=m.params[t], ic_inf=ci[0], ic_sup=ci[1], p=m.pvalues[t], n=int(m.nobs)))
        med = dd.groupby('grupo', observed=True).y.median().round(4).to_dict()
        log(f'{g} {cg} medianas brutas: {med}')
contraste('GSE179325', 'NEGATIVE', ['MILD', 'SEVERE'])
contraste('GSE199591', 'MILD', ['SEVERE'])
contraste('GSE174818', 'UTI_SEM_COVID', ['UTI_COVID'])
# óbito em GSE174818
B, d = D['GSE174818']
for cg in AIM2:
    dd = d.copy(); dd['y'] = B.loc[cg, dd.index].values
    m = smf.ols('y ~ obito + C(grupo) + idade + feminino + ' + ' + '.join(CEL), data=dd).fit(); ci = m.conf_int().loc['obito']
    rows.append(dict(coorte='GSE174818', cpg=cg, contraste='óbito - sobrevida', ajuste='com_celulas', delta=m.params.obito, ic_inf=ci[0], ic_sup=ci[1], p=m.pvalues.obito, n=int(m.nobs)))
# tendência em GSE179325
B, d = D['GSE179325']
for cg in AIM2:
    dd = d.copy(); dd['y'] = B.loc[cg, dd.index].values; dd['ord'] = dd.grupo.map({'NEGATIVE': 0, 'MILD': 1, 'SEVERE': 2})
    m = smf.ols('y ~ ord + idade + feminino + ' + ' + '.join(CEL), data=dd).fit()
    log(f'GSE179325 {cg} tendência negativo→leve→grave: b={m.params.ord:.4f} por nível, p={m.pvalues.ord:.2e}')
T = pd.DataFrame(rows); T.to_csv(f'{out}/aim2_contrastes.tsv', sep='\t', index=False)
for _, r in T.iterrows():
    log(f"{r.coorte} {r.cpg} {r.contraste} [{r.ajuste}]: Δβ={r.delta:+.4f} [{r.ic_inf:+.4f}; {r.ic_sup:+.4f}] p={r.p:.2e} n={r.n}")
# células
for g in D:
    B, d = D[g]; log(f'{g} neutrófilos (mediana por grupo): {d.groupby("grupo").Neutro.median().round(3).to_dict()}')
# referência sCJD com o mesmo modelo
meta = pd.read_csv(meta156p, sep='\t').set_index('gsm')
Bmin = pd.read_parquet(min156)[meta.index]
Cs, _ = deconv(Bmin.loc[Bmin.index.intersection(ref.index)])
ds = meta.join(Cs)
for cg in AIM2:
    ds['y'] = Bmin.loc[cg, ds.index].values
    m = smf.ols('y ~ caso + idade + feminino + ' + ' + '.join(CEL), data=ds).fit(); ci = m.conf_int().loc['caso']
    log(f'Referência GSE156994 (betas mínimos, mesmo modelo sem chip) {cg} sCJD - controle: Δβ={m.params.caso:+.4f} [{ci[0]:+.4f}; {ci[1]:+.4f}]')
# ---------- 2) classificador congelado ----------
log('\n== 2) Classificador congelado (desfecho primário: taxa de falso-positivo) ==')
B179, d179 = D['GSE179325']
feats = [c for c in CG38 if c in B179.index]
log(f'Atributos: {len(feats)}/38 presentes no GSE179325; ausentes: {[c for c in CG38 if c not in B179.index]}')
A = {}
with gzip.open(m156, 'rt') as f:
    hdr = None
    for l in f:
        if l.startswith('"ID_REF"'): hdr = [x.strip('"') for x in l.rstrip('\n').split('\t')]; continue
        if hdr and l.split('\t')[0].strip('"') in feats:
            v = l.rstrip('\n').split('\t'); A[v[0].strip('"')] = pd.to_numeric(pd.Series(v[1:], index=hdr[1:]), errors='coerce') / 100
A = pd.DataFrame(A).loc[meta.index, feats]
def treina_aplica(Xtr_raw, ytr, rotulo):
    ctl = Xtr_raw[ytr == 0]; med, sd = ctl.median(), ctl.std()
    Xtr = ((Xtr_raw - med) / sd).fillna(0)
    clf = LogisticRegression(C=1.0, max_iter=5000)
    # validação cruzada de 10 partes
    skf = StratifiedKFold(10, shuffle=True, random_state=1); pred = np.zeros(len(ytr))
    for tr, te in skf.split(Xtr, ytr):
        Xa = Xtr_raw.iloc[tr]; ya = ytr[tr]; c = Xa[ya == 0]; mm, ss = c.median(), c.std()
        cl = LogisticRegression(C=1.0, max_iter=5000).fit(((Xa - mm) / ss).fillna(0), ya)
        pred[te] = cl.predict_proba(((Xtr_raw.iloc[te] - mm) / ss).fillna(0))[:, 1]
    sens = (pred[ytr == 1] >= 0.5).mean(); esp = (pred[ytr == 0] < 0.5).mean()
    from sklearn.metrics import roc_auc_score
    log(f'[{rotulo}] treino GSE156994, VC 10 partes: sensibilidade {sens:.3f}, especificidade {esp:.3f}, AUC {roc_auc_score(ytr, pred):.3f}')
    clf.fit(Xtr, ytr)
    # aplicação ao GSE179325 ancorado nos negativos (mediana) e escalado pelo DP dos controles do GSE156994
    X = B179.loc[feats].T
    neg = X[d179.grupo == 'NEGATIVE']
    Xc = ((X - neg.median()) / sd).fillna(0)
    p = clf.predict_proba(Xc)[:, 1]
    res = []
    for g in ['NEGATIVE', 'MILD', 'SEVERE']:
        k = int((p[d179.grupo.values == g] >= 0.5).sum()); n = int((d179.grupo.values == g).sum()); lo, hi = proportion_confint(k, n, method='wilson')
        res.append(dict(modelo=rotulo, grupo=g, positivos=k, n=n, taxa=k / n, ic_inf=lo, ic_sup=hi, prob_mediana=float(np.median(p[d179.grupo.values == g]))))
        log(f'[{rotulo}] GSE179325 {g}: {k}/{n} classificados como sCJD = {k/n:.3f} [{lo:.3f}; {hi:.3f}]; prob. mediana {np.median(p[d179.grupo.values == g]):.3f}')
    # exploratório GSE174818 (outro lote), ancorado nos negativos do GSE179325
    B4, d4 = D['GSE174818']; f4 = [c for c in feats if c in B4.index]
    if len(f4) == len(feats):
        X4 = ((B4.loc[feats].T - neg.median()) / sd).fillna(0); p4 = clf.predict_proba(X4)[:, 1]
        for g in ['UTI_SEM_COVID', 'UTI_COVID']:
            msk = d4.grupo.values == g; k = int((p4[msk] >= 0.5).sum()); n = int(msk.sum())
            res.append(dict(modelo=rotulo + ' (exploratório, outro lote)', grupo='GSE174818 ' + g, positivos=k, n=n, taxa=k / n, ic_inf=np.nan, ic_sup=np.nan, prob_mediana=float(np.median(p4[msk]))))
            log(f'[{rotulo}] exploratório GSE174818 {g}: {k}/{n} = {k/n:.3f}')
    else:
        log(f'[{rotulo}] GSE174818: faltam atributos {set(feats) - set(f4)}; não aplicado')
    coef = pd.Series(clf.coef_[0], index=feats).sort_values(key=abs, ascending=False)
    log(f'[{rotulo}] 5 maiores pesos: {coef.head(5).round(3).to_dict()}')
    return res, coef
y = meta.caso.values
r1, c1 = treina_aplica(A, y, 'pré-registrado: betas dos autores (corrigidos para célula)')
Xmin = Bmin.loc[feats].T.loc[meta.index]
r2, c2 = treina_aplica(Xmin, y, 'sensibilidade: betas mínimos (sem correção celular)')
pd.DataFrame(r1 + r2).to_csv(f'{out}/classificador_taxas.tsv', sep='\t', index=False)
pd.concat({'pre_registrado': c1, 'sensibilidade': c2}, axis=1).to_csv(f'{out}/classificador_pesos.tsv', sep='\t')
open(f'{out}/resumo_teste_covid.txt', 'w').write('\n'.join(L))
