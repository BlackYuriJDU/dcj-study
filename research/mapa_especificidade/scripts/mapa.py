"""Mapa de especificidade pré-registrado (../PRE_REGISTRO.md): AIM2, classificador congelado dos 38 CpGs e busca de CpG
sobrevivente em sepse, doença de Still, linfoma T, reação a droga (GSE229738), pós-operatório (GSE184047),
PSP/FTD/Alzheimer (GSE53740) e CCL/Alzheimer (GSE153712), com a sCJD (GSE156994) e a COVID (GSE179325) como referências.

Uso: python mapa.py DIR_RECORTES DIR_CABECALHOS DIR_SERIES_COVID GSE156994_MATRIX.gz GSE156994_MIN.parquet GSE156994_META.tsv EPIDISH.rda SAIDA_DIR
DIR_RECORTES: sub_<GSE>.tsv deste mapa e do teste COVID; DIR_CABECALHOS: <GSE>_header.txt (cabeçalho das series matrix);
o resto são as mesmas entradas do teste COVID (teste_covid.py), cuja pasta é achada ao lado desta."""
import sys, os, re, runpy, tempfile, collections, numpy as np, pandas as pd, statsmodels.formula.api as smf, statsmodels.api as sm
from statsmodels.stats.proportion import proportion_confint
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import roc_auc_score

if len(sys.argv) != 9: sys.exit(__doc__)
dsub, dhdr, dser, m156, min156, meta156, rda, out = sys.argv[1:9]
AQUI = os.path.dirname(os.path.abspath(__file__))
TC = next(os.path.join(AQUI, '..', '..', n) for n in ('teste_covid_aim2', 'teste_covid') if os.path.isdir(os.path.join(AQUI, '..', '..', n)))
CAMINHOS = dict(m156=m156, min156=min156, meta156=meta156, rda=rda, covid_ser=dser)
CG38 = open(os.path.join(TC, 'dados', 'cpgs38.txt')).read().split()
AIM2 = ['cg10636246', 'cg17515347']; CEL = ['Neutro', 'B', 'NK', 'CD4T', 'CD8T', 'Mono']; ELOVL2 = 'cg16867657'
L = []
def log(s=''): L.append(str(s)); print(s, flush=True)

# --- teste COVID: reaproveita deconvolução, metadados e o GSE156994 carregados por teste_covid.py ---
sys_argv = sys.argv
with tempfile.TemporaryDirectory() as tmp:   # as saídas do teste COVID não são sobrescritas
    sys.argv = ['teste_covid.py', dsub, dser, m156, min156, meta156, rda, tmp]
    G = runpy.run_path(os.path.join(TC, 'scripts', 'teste_covid.py'))
sys.argv = sys_argv
deconv, A156, meta, Bmin = G['deconv'], G['A'], G['meta'], G['Bmin']
L.clear()
log('Mapa de especificidade — saída do mapa.py (pré-registro: PRE_REGISTRO.md, SHA-256 a36089590db9...)\n')

def cab(g):
    """Metadados por amostra a partir do cabeçalho da series matrix, lendo 'chave: valor' de todas as linhas de características."""
    linhas = {}
    for l in open(os.path.join(dhdr, f'{g}_header.txt')):
        k = l.split('\t')[0]
        v = [x.strip().strip('"') for x in l.rstrip('\n').split('\t')[1:]]
        linhas.setdefault(k, []).append(v)
    n = len(linhas['!Sample_geo_accession'][0]); rec = [dict() for _ in range(n)]
    for v in linhas.get('!Sample_characteristics_ch1', []):
        for i, x in enumerate(v):
            if ':' in x: a, b = x.split(':', 1); rec[i][a.strip()] = b.strip()
    df = pd.DataFrame(rec)
    df['gsm'] = linhas['!Sample_geo_accession'][0]; df['titulo'] = linhas['!Sample_title'][0]
    for j, v in enumerate(linhas.get('!Sample_description', [])): df[f'desc{j}'] = v
    return df
def lesub(nome):
    return pd.read_csv(os.path.join(dsub, f'sub_{nome}.tsv'), sep='\t', index_col=0).apply(pd.to_numeric, errors='coerce')

D = {}; NOTAS = []
# ---------- GSE229738: dois arquivos normalizados à parte; ponte pelas 6 amostras de linfoma presentes nos dois ----------
h = cab('GSE229738'); h['amostra'] = h['desc1']
grp = {'normal': 'SAUDAVEL', "adult onset still's disease": 'STILL', 'T cell lymphoma': 'LINFOMA_T', 'drug eruption': 'REACAO_DROGA', 'sepsis': 'SEPSE'}
h['grupo'] = h['disease state'].map(grp); h['idade'] = pd.to_numeric(h['age']); h['feminino'] = (h['gender'] == 'female').astype(int)
h = h.set_index('amostra')
A1 = lesub('GSE229738_aosd'); A2 = lesub('GSE229738_dc')
A1 = A1.loc[:, [c for c in A1.columns if c.startswith('SAMPLE')]]           # 6 colunas sem nome e vazias no arquivo AOSD
A2.columns = [re.sub(r'\.$', '', c) for c in A2.columns]                   # 'SAMPLE 156.' -> 'SAMPLE 156'
dup = [c for c in A2.columns if re.match(r'SAMPLE \d+\.\d+$', c)]           # pandas renomeia a 2ª cópia de 'SAMPLE 169'
for c in dup:
    base = c.rsplit('.', 1)[0]; x = A2[[base, c]].dropna()
    log(f'GSE229738: "{base}" aparece duas vezes no arquivo de doenças-controle (correlação {np.corrcoef(x.T.values)[0,1]:.4f}); falta "SAMPLE 160"; as duas cópias saem')
    A2 = A2.drop(columns=[base, c])
ponte = [c for c in A1.columns if c in A2.columns]
log(f'GSE229738: amostras nos dois arquivos: {len(ponte)}. Saudáveis e Still estão só no arquivo AOSD; sepse, linfoma e reação a droga só no DC')
cpg = A1.index.intersection(A2.index)
B229 = pd.concat([A1.loc[cpg], A2.loc[cpg]], axis=1)
d229 = h.loc[B229.columns, ['grupo', 'idade', 'feminino']]
d229['arquivo'] = ['AOSD' if c in A1.columns else 'DC' for c in B229.columns]
log(f'GSE229738 grupos por arquivo: {d229.groupby(["arquivo","grupo"]).size().to_dict()}')
NOTAS.append('GSE229738: desvio — saudáveis e Still num arquivo, sepse/reação a droga/linfoma noutro, sem amostra-ponte; contrastes contra saudáveis misturam doença e arquivo; acrescentados contrastes dentro do arquivo DC (sepse e linfoma contra reação a droga)')
D['GSE229738'] = (B229, d229)
# ---------- GSE184047: pré e pós-operatório na mesma pessoa ----------
h = cab('GSE184047').set_index('gsm')
d = pd.DataFrame({'pessoa': h.titulo.str.split('-').str[0], 'tempo': h['timepoint'].map({'preoperative': 'PRE', 'postoperative': 'POS'}),
                  'pcr_grupo': h['crp group'], 'pcr_max': pd.to_numeric(h['crp highest level']), 'idade': pd.to_numeric(h['age']),
                  'feminino': (h['Sex'] == 'female').astype(int)}, index=h.index)
d['grupo'] = d.tempo.map({'PRE': 'PRE_OPERATORIO', 'POS': 'POS_OPERATORIO'})
B = lesub('GSE184047')
log(f'GSE184047: matriz dos autores em valores M (mín {B.min().min():.2f}, máx {B.max().max():.2f}; minfi + SWAN); convertida em β = 2^M/(2^M+1)')
B = 2 ** B / (2 ** B + 1); D['GSE184047'] = (B[d.index.intersection(B.columns)], d.loc[d.index.intersection(B.columns)])
# ---------- GSE53740: 450K, PSP/FTD/Alzheimer ----------
h = cab('GSE53740').set_index('gsm')
grp = {'Control': 'SAUDAVEL', 'PSP': 'PSP', 'FTD': 'FTD', 'AD': 'ALZHEIMER'}
d = pd.DataFrame({'grupo': h['diagnosis'].map(grp), 'idade': pd.to_numeric(h['age'], errors='coerce'),
                  'sexo': h['gender'].str.upper(), 'lote': h['batch']}, index=h.index)
d['feminino'] = (d.sexo == 'FEMALE').astype(int)
d = d[d.grupo.notna()]
B = lesub('GSE53740'); cols = d.index.intersection(B.columns); D['GSE53740'] = (B[cols], d.loc[cols])
# ---------- GSE153712: AIBL, sem idade ----------
h = cab('GSE153712')
h['amostra'] = h.titulo.str.split('_').str[:2].str.join('_')
grp = {'healthy control': 'SAUDAVEL', 'Mild Cognitive Impairment': 'CCL', "Alzheimer's disease": 'ALZHEIMER'}
h['grupo'] = h['disease status'].map(grp); h['feminino'] = (h['gender'] == 'Female').astype(int)
B = lesub('GSE153712')
chave = 'gsm' if h.gsm.isin(B.columns).sum() > h.amostra.isin(B.columns).sum() else 'amostra'
h = h.set_index(chave); cols = h.index.intersection(B.columns)
log(f'GSE153712: amostras casadas por {chave}: {len(cols)}/{len(h)}')
D['GSE153712'] = (B[cols], h.loc[cols, ['grupo', 'feminino']])
# ---------- células e resumo ----------
for g in list(D):
    B, d = D[g]
    CCc, nref = deconv(B)
    D[g] = (B, d.join(CCc))
    log(f'{g}: {B.shape[1]} amostras, {B.shape[0]} CpGs recortados; EpiDISH com {nref}/333 CpGs; grupos {d.grupo.value_counts().to_dict()}; '
        f'AIM2 presentes {[c for c in AIM2 if c in B.index]}; 38 CpGs presentes {sum(c in B.index for c in CG38)}')
    if 'idade' in d: log(f'   idade mediana por grupo: {d.groupby("grupo").idade.median().to_dict()}')
    log(f'   neutrófilos medianos por grupo: {D[g][1].groupby("grupo").Neutro.median().round(3).to_dict()}')

# ---------- modelo comum ----------
def contraste_grupo(B, d, cg, ref, alvo, cov, rotulo):
    if len(alvo) > 1:   # correção pós-revisão: um modelo por contraste (só o grupo-alvo e a referência)
        return [r for a in alvo for r in contraste_grupo(B, d, cg, ref, [a], cov, rotulo)]
    dd = d[d.grupo.isin([ref] + alvo)].copy(); dd['y'] = B.loc[cg, dd.index].values; dd = dd[dd.y.notna()]
    dd['grupo'] = pd.Categorical(dd.grupo, categories=[ref] + alvo)
    m = smf.ols('y ~ C(grupo)' + (' + ' + ' + '.join(cov) if cov else ''), data=dd).fit()
    r = []
    for a in alvo:
        t = f'C(grupo)[T.{a}]'
        if t not in m.params: continue
        ci = m.conf_int().loc[t]
        r.append(dict(cpg=cg, grupo=a, ajuste=rotulo, delta=m.params[t], ic_inf=ci[0], ic_sup=ci[1], p=m.pvalues[t],
                      n_grupo=int((dd.grupo == a).sum()), n_ref=int((dd.grupo == ref).sum())))
    return r
def pareado(B, d, cg, cel=True, so_pcr=None):
    pre = d[d.tempo == 'PRE'].reset_index().set_index('pessoa'); pos = d[d.tempo == 'POS'].reset_index().set_index('pessoa')
    pess = pre.index.intersection(pos.index)
    if so_pcr: pess = [p for p in pess if pre.loc[p, 'pcr_grupo'] == so_pcr]
    y = B.loc[cg, pos.loc[pess, 'gsm']].values - B.loc[cg, pre.loc[pess, 'gsm']].values
    dd = pd.DataFrame({'dy': y}, index=pess)
    for c in CEL: dd['d' + c] = pos.loc[pess, c].values - pre.loc[pess, c].values
    dd['pcr_alta'] = (pre.loc[pess, 'pcr_grupo'] == 'High').astype(int).values
    dd = dd[dd.dy.notna()]
    f = 'dy ~ 1' + (' + ' + ' + '.join('d' + c for c in CEL[1:]) if cel else '')   # Neutro fora: as 6 frações somam 1
    m = smf.ols(f, data=dd).fit(); ci = m.conf_int().loc['Intercept']
    return m, dd, dict(cpg=cg, grupo='POS_OPERATORIO' + (f'_PCR_{so_pcr}' if so_pcr else ''), ajuste='pareado_com_celulas' if cel else 'pareado_sem_celulas',
                       delta=m.params.Intercept, ic_inf=ci[0], ic_sup=ci[1], p=m.pvalues.Intercept, n_grupo=len(dd), n_ref=len(dd))
D['GSE184047'][1].index.name = 'gsm'

def todos_contrastes(cpgs, com_cel=True):
    rows = []
    cel = CEL[1:] if com_cel else []   # 5 frações (a sexta é colinear)
    aj = 'com_celulas' if com_cel else 'sem_celulas'
    B, d = D['GSE229738']
    for cg in cpgs:
        if cg in B.index: rows += [dict(r, coorte='GSE229738') for r in contraste_grupo(B, d, cg, 'SAUDAVEL', ['STILL', 'SEPSE', 'LINFOMA_T', 'REACAO_DROGA'], ['idade', 'feminino'] + cel, aj)]
    B, d = D['GSE184047']
    for cg in cpgs:
        if cg in B.index: rows.append(dict(pareado(B, d, cg, cel=com_cel)[2], coorte='GSE184047'))
    B, d = D['GSE53740']
    for cg in cpgs:
        if cg in B.index: rows += [dict(r, coorte='GSE53740') for r in contraste_grupo(B, d, cg, 'SAUDAVEL', ['PSP', 'FTD', 'ALZHEIMER'], ['idade', 'C(sexo)', 'C(lote)'] + cel, aj)]
    B, d = D['GSE153712']
    for cg in cpgs:
        if cg in B.index: rows += [dict(r, coorte='GSE153712') for r in contraste_grupo(B, d, cg, 'SAUDAVEL', ['CCL', 'ALZHEIMER'], ['feminino'] + cel, aj)]
    # COVID (GSE179325) e sCJD (GSE156994) com o mesmo modelo
    B, d = G['D']['GSE179325']; d = d.copy(); d['grupo'] = d.grupo.map({'NEGATIVE': 'SAUDAVEL_NEG', 'MILD': 'COVID_LEVE', 'SEVERE': 'COVID_GRAVE'})
    for cg in cpgs:
        if cg in B.index: rows += [dict(r, coorte='GSE179325') for r in contraste_grupo(B, d, cg, 'SAUDAVEL_NEG', ['COVID_LEVE', 'COVID_GRAVE'], ['idade', 'feminino'] + cel, aj)]
    Cs, _ = deconv(Bmin.loc[Bmin.index.intersection(G['ref'].index), meta.index])
    ds = meta.join(Cs); ds['grupo'] = np.where(ds.caso == 1, 'SCJD', 'CONTROLE')
    for cg in cpgs:
        if cg in Bmin.index: rows += [dict(r, coorte='GSE156994') for r in contraste_grupo(Bmin.loc[:, ds.index], ds, cg, 'CONTROLE', ['SCJD'], ['idade', 'feminino'] + cel, aj)]
    return pd.DataFrame(rows)

# ---------- 1) AIM2 ----------
log('\n== 1) AIM2: Δβ de cada doença contra os saudáveis da própria coorte (idade, sexo, células; GSE184047 pareado) ==')
T1 = pd.concat([todos_contrastes(AIM2 + ['cg03546163'], True), todos_contrastes(AIM2 + ['cg03546163'], False)])
T1.to_csv(f'{out}/aim2_mapa.tsv', sep='\t', index=False)
for _, r in T1[T1.ajuste.isin(['com_celulas', 'pareado_com_celulas'])].iterrows():
    log(f'{r.coorte:10s} {r.cpg} {r.grupo:15s}: Δβ={r.delta:+.4f} [{r.ic_inf:+.4f}; {r.ic_sup:+.4f}] p={r.p:.2e} (n={r.n_grupo} vs {r.n_ref})')
# PCR alta × baixa no pós-operatório
B, d = D['GSE184047']
for cg in AIM2:
    for s in ['High', 'Low']:
        r = pareado(B, d, cg, so_pcr=s)[2]; log(f'GSE184047 {cg} pós − pré, só PCR {s}: Δβ={r["delta"]:+.4f} [{r["ic_inf"]:+.4f}; {r["ic_sup"]:+.4f}] n={r["n_grupo"]}')
    m, dd, _ = pareado(B, d, cg); mi = smf.ols('dy ~ pcr_alta + ' + ' + '.join('d' + c for c in CEL[1:]), data=dd).fit()
    log(f'GSE184047 {cg} interação PCR alta − baixa na mudança: {mi.params.pcr_alta:+.4f} p={mi.pvalues.pcr_alta:.3g}')
# sensibilidades pré-declaradas
B, d = D['GSE53740']
for cg in AIM2:
    r = contraste_grupo(B, d[d.sexo != 'UNKNOWN'], cg, 'SAUDAVEL', ['PSP', 'FTD', 'ALZHEIMER'], ['idade', 'feminino', 'C(lote)'] + CEL[1:], 'so_sexo_conhecido')
    for x in r: log(f'GSE53740 {cg} {x["grupo"]} só sexo conhecido: Δβ={x["delta"]:+.4f} [{x["ic_inf"]:+.4f}; {x["ic_sup"]:+.4f}] n={x["n_grupo"]}')
B, d = D['GSE153712']
if ELOVL2 in B.index:
    d2 = d.copy(); d2['elovl2'] = B.loc[ELOVL2, d2.index].values
    for cg in AIM2:
        for x in contraste_grupo(B, d2, cg, 'SAUDAVEL', ['CCL', 'ALZHEIMER'], ['feminino', 'elovl2'] + CEL[1:], 'com_ELOVL2'):
            log(f'GSE153712 {cg} {x["grupo"]} com ELOVL2 como substituto da idade: Δβ={x["delta"]:+.4f} [{x["ic_inf"]:+.4f}; {x["ic_sup"]:+.4f}]')
    log(f'GSE153712 ELOVL2 mediana por grupo (idade aproximada): {d2.groupby("grupo").elovl2.median().round(3).to_dict()}')
else:
    log('GSE153712: cg16867657 (ELOVL2) ausente; sensibilidade de idade não feita')
B, d = D['GSE229738']
for cg in AIM2:
    dd = d[d.arquivo == 'DC']
    for x in contraste_grupo(B, dd, cg, 'REACAO_DROGA', ['SEPSE', 'LINFOMA_T'], ['idade', 'feminino'] + CEL[1:], 'dentro_do_arquivo_DC'):
        log(f'GSE229738 {cg} {x["grupo"]} − reação a droga, dentro do mesmo arquivo: Δβ={x["delta"]:+.4f} [{x["ic_inf"]:+.4f}; {x["ic_sup"]:+.4f}] p={x["p"]:.2e}')

# ---------- 2) classificador congelado ----------
log('\n== 2) Classificador congelado dos 38 CpGs (taxa de "sCJD" por grupo; IC95% de Wilson) ==')
import gzip
A38 = {}
with gzip.open(CAMINHOS['m156'], 'rt') as f:
    hdr = None
    for l in f:
        if l.startswith('"ID_REF"'): hdr = [x.strip('"') for x in l.rstrip('\n').split('\t')]; continue
        if hdr and l.split('\t')[0].strip('"') in CG38:
            v = l.rstrip('\n').split('\t'); A38[v[0].strip('"')] = pd.to_numeric(pd.Series(v[1:], index=hdr[1:]), errors='coerce') / 100
A38 = pd.DataFrame(A38).loc[meta.index]
log(f'GSE156994 (betas dos autores) com {A38.shape[1]}/38 atributos para o treino')
def treina(feats):
    X = A38[feats]; y = meta.caso.values
    ctl = X[y == 0]; med, sd = ctl.median(), ctl.std()
    skf = StratifiedKFold(10, shuffle=True, random_state=1); pred = np.zeros(len(y))
    for tr, te in skf.split(X, y):
        c = X.iloc[tr][y[tr] == 0]; mm, ss = c.median(), c.std()
        cl = LogisticRegression(C=1.0, max_iter=5000).fit(((X.iloc[tr] - mm) / ss).fillna(0), y[tr])
        pred[te] = cl.predict_proba(((X.iloc[te] - mm) / ss).fillna(0))[:, 1]
    sens = (pred[y == 1] >= .5).mean(); esp = (pred[y == 0] < .5).mean()
    clf = LogisticRegression(C=1.0, max_iter=5000).fit(((X - med) / sd).fillna(0), y)
    return clf, sd, sens, esp, roc_auc_score(y, pred)
rows = []
ancora = {'GSE229738': 'SAUDAVEL', 'GSE184047': 'PRE_OPERATORIO', 'GSE53740': 'SAUDAVEL', 'GSE153712': 'SAUDAVEL'}
for g in D:
    B, d = D[g]; feats = [c for c in CG38 if c in B.index and B.loc[c].notna().mean() > .9]
    clf, sd, sens, esp, auc = treina(feats)
    log(f'{g}: {len(feats)}/38 atributos; treino GSE156994 (VC 10 partes) sens {sens:.3f}, esp {esp:.3f}, AUC {auc:.3f}; ausentes {[c for c in CG38 if c not in feats]}')
    X = B.loc[feats].T; ref = X[d.grupo == ancora[g]]
    p = clf.predict_proba(((X - ref.median()) / sd).fillna(0))[:, 1]
    for grp in d.grupo.unique():
        msk = (d.grupo == grp).values; k = int((p[msk] >= .5).sum()); n = int(msk.sum()); lo, hi = proportion_confint(k, n, method='wilson')
        rows.append(dict(coorte=g, grupo=grp, n_atributos=len(feats), sens_treino=sens, positivos=k, n=n, taxa=k / n, ic_inf=lo, ic_sup=hi,
                         limiar_nao_especifico=0.5 * sens))
        log(f'   {grp:15s}: {k}/{n} = {k/n:.3f} [{lo:.3f}; {hi:.3f}]')
pd.DataFrame(rows).to_csv(f'{out}/classificador_mapa.tsv', sep='\t', index=False)

# ---------- 3) CpG sobrevivente ----------
log('\n== 3) Busca de CpG sobrevivente entre os 38 (critério pré-registrado) ==')
T3 = todos_contrastes(CG38, True)
T3.to_csv(f'{out}/contrastes_38cpg.tsv', sep='\t', index=False)
alvos = ['SEPSE', 'STILL', 'LINFOMA_T', 'REACAO_DROGA', 'POS_OPERATORIO', 'PSP', 'FTD', 'CCL', 'COVID_LEVE', 'COVID_GRAVE']
neuro = ['PSP', 'FTD', 'CCL', 'ALZHEIMER_GSE153712']
T3['grupo_id'] = np.where((T3.grupo == 'ALZHEIMER') & (T3.coorte == 'GSE153712'), 'ALZHEIMER_GSE153712',
                          np.where((T3.grupo == 'ALZHEIMER') & (T3.coorte == 'GSE53740'), 'ALZHEIMER_GSE53740_descritivo', T3.grupo))
alvos = alvos + ['ALZHEIMER_GSE153712']
res = []
for cg in CG38:
    s = T3[(T3.cpg == cg) & (T3.grupo == 'SCJD')]
    if s.empty: continue
    s = s.iloc[0]; sg = np.sign(s.delta); lim = 0.5 * abs(s.delta)
    linha = dict(cpg=cg, delta_scjd=s.delta, p_scjd=s.p, scjd_signif=s.p < 0.05 / 38)
    falhas, falhas_neuro, faltando = [], [], []
    for a in alvos:
        r = T3[(T3.cpg == cg) & (T3.grupo_id == a)]
        if r.empty: faltando.append(a); linha[a] = np.nan; continue
        r = r.iloc[0]; borda = max(sg * r.ic_inf, sg * r.ic_sup)
        linha[a] = sg * r.delta / abs(s.delta)   # fração do efeito da sCJD, no sentido da sCJD
        if not borda < lim:
            falhas.append(a)
            if a in neuro: falhas_neuro.append(a)
    linha.update(falha_global=','.join(falhas), falha_neuro=','.join(falhas_neuro), sem_dado=','.join(faltando),
                 sobrevivente_global=bool(linha['scjd_signif'] and not falhas and not faltando),
                 sobrevivente_neuro=bool(linha['scjd_signif'] and not falhas_neuro and not [x for x in faltando if x in neuro]))
    res.append(linha)
R = pd.DataFrame(res); R.to_csv(f'{out}/sobreviventes.tsv', sep='\t', index=False)
log(f'CpGs com sCJD significativa (p < 0,05/38): {int(R.scjd_signif.sum())}/{len(R)}')
log(f'Sobreviventes globais: {R[R.sobrevivente_global].cpg.tolist()}')
log(f'Sobreviventes contra neurodegeneração: {R[R.sobrevivente_neuro].cpg.tolist()}')
log('Quantos CpGs cada grupo "imita" (IC no sentido da sCJD alcança ≥ 50% do efeito), entre os significativos na sCJD:')
sig = R[R.scjd_signif]
for a in alvos: log(f'   {a:22s}: {int(sig.falha_global.str.contains(a).sum())}/{len(sig)}; fração mediana do efeito da sCJD {np.nanmedian(sig[a]):+.2f}')
log('\nNotas: ' + ' | '.join(NOTAS))
open(f'{out}/resumo_mapa.txt', 'w').write('\n'.join(L))

# ---------- 4) sensibilidade pós-hoc: efeito da sCJD com o chip como covariável ----------
log('\n== 4) Pós-hoc: sCJD com chip como efeito fixo (betas mínimos não normalizados carregam efeito de chip) ==')
Cs, _ = deconv(Bmin.loc[Bmin.index.intersection(G['ref'].index), meta.index])
ds = meta.join(Cs)
def efeito_scjd(M, rot):
    out_ = {}
    for cg in CG38:
        if cg not in M.columns: continue
        dd = ds.copy(); dd['y'] = M[cg].values
        m = smf.ols('y ~ caso + idade + feminino + ' + ' + '.join(CEL[1:]) + ' + C(chip)', data=dd).fit()
        out_[cg] = dict(delta=m.params.caso, p=m.pvalues.caso)
    return pd.DataFrame(out_).T.add_prefix(rot + '_')
E = efeito_scjd(Bmin.loc[CG38, meta.index].T, 'min_chip').join(efeito_scjd(A38, 'aut_chip'))
E = E.join(R.set_index('cpg')[['delta_scjd']])
log(f'Razão mediana |Δβ com chip| / |Δβ pré-registrado| entre os 38: {np.nanmedian(E.min_chip_delta.abs() / E.delta_scjd.abs()):.2f}; '
    f'correlação de sinal com os betas dos autores: {np.mean(np.sign(E.min_chip_delta) == np.sign(E.aut_chip_delta)):.2f}')
def sobrevive(ref_delta, ref_p, conjunto):
    linhas = []
    for cg in CG38:
        if cg not in ref_delta.index or np.isnan(ref_delta[cg]): continue
        dl, sg = ref_delta[cg], np.sign(ref_delta[cg]); lim = 0.5 * abs(dl); falhas, falt = [], []
        for a in conjunto:
            r = T3[(T3.cpg == cg) & (T3.grupo_id == a)]
            if r.empty: falt.append(a); continue
            r = r.iloc[0]
            if not max(sg * r.ic_inf, sg * r.ic_sup) < lim: falhas.append(a)
        linhas.append(dict(cpg=cg, delta=dl, signif=ref_p[cg] < 0.05 / 38, falhas=','.join(falhas), sem_dado=','.join(falt),
                           sobrevive=bool(ref_p[cg] < 0.05 / 38 and not falhas and not falt)))
    return pd.DataFrame(linhas)
for rot in ['min_chip', 'aut_chip']:
    g_ = sobrevive(E[rot + '_delta'], E[rot + '_p'], alvos); n_ = sobrevive(E[rot + '_delta'], E[rot + '_p'], neuro)
    g_.to_csv(f'{out}/sobreviventes_{rot}.tsv', sep='\t', index=False)
    log(f'[{rot}] sCJD significativa: {int(g_.signif.sum())}/{len(g_)}; sobreviventes globais: {g_[g_.sobrevive].cpg.tolist()}; '
        f'contra neurodegeneração: {n_[n_.sobrevive].cpg.tolist()}')
    for cg in ['cg15197458', 'cg04757081', 'cg10636246']:
        x = g_[g_.cpg == cg]
        if len(x): log(f'   {cg}: Δβ sCJD {x.delta.iloc[0]:+.4f}; falha contra {x.falhas.iloc[0] or "nenhum"}')
E.to_csv(f'{out}/efeito_scjd_com_chip.tsv', sep='\t')
# ---------- 5) pós-revisão: critério em escala padronizada (Δ / DP dos saudáveis de cada coorte) ----------
log('\n== 5) Pós-revisão: critério de sobrevivente com efeitos padronizados pelo DP dos saudáveis de cada coorte ==')
REF = {'GSE229738': ('SAUDAVEL', D['GSE229738']), 'GSE53740': ('SAUDAVEL', D['GSE53740']), 'GSE153712': ('SAUDAVEL', D['GSE153712']),
       'GSE184047': ('PRE_OPERATORIO', D['GSE184047']), 'GSE179325': ('SAUDAVEL_NEG', None)}
B179, d179 = G['D']['GSE179325']
def dp_ref(coorte, cg):
    if coorte == 'GSE179325': return B179.loc[cg, d179.index[d179.grupo == 'NEGATIVE']].std() if cg in B179.index else np.nan
    if coorte == 'GSE156994': return Bmin.loc[cg, meta.index[meta.caso == 0]].std()
    ref_, (B_, d_) = REF[coorte][0], REF[coorte][1]
    return B_.loc[cg, d_.index[d_.grupo == ref_]].std() if cg in B_.index else np.nan
Z = T3.copy(); Z['dp'] = [dp_ref(c, g) for c, g in zip(Z.coorte, Z.cpg)]
for c_ in ['delta', 'ic_inf', 'ic_sup']: Z[c_] = Z[c_] / Z.dp
Ez = E.copy(); Ez['z_scjd'] = [E.loc[cg, 'aut_chip_delta'] / A38.loc[meta.caso == 0, cg].std() for cg in E.index]
T3_orig = T3; T3 = Z
for conj, nome in [(alvos, 'global'), (neuro, 'neuro')]:
    z_ = sobrevive(Ez['z_scjd'], E['aut_chip_p'], conj)
    log(f'[padronizado, sCJD dos autores com chip] sobreviventes {nome}: {z_[z_.sobrevive].cpg.tolist()}')
T3 = T3_orig
# ---------- 6) pós-revisão: classificador no GSE53740 ancorado nos controles de cada lote ----------
log('\n== 6) Pós-revisão: GSE53740 com ancoragem por lote ==')
B, d = D['GSE53740']; feats = [c for c in CG38 if c in B.index]
clf, sd, sens, esp, auc = treina(feats); X = B.loc[feats].T; p = pd.Series(np.nan, index=X.index)
for lote in d.lote.unique():
    idx = d.index[d.lote == lote]; ref = X.loc[idx][d.loc[idx].grupo == 'SAUDAVEL']
    p[idx] = clf.predict_proba(((X.loc[idx] - ref.median()) / sd).fillna(0))[:, 1]
for grp in ['SAUDAVEL', 'PSP', 'FTD', 'ALZHEIMER']:
    for lote in sorted(d.lote.unique()):
        msk = (d.grupo == grp) & (d.lote == lote); k = int((p[msk] >= .5).sum()); n = int(msk.sum())
        log(f'   lote {lote} {grp:10s}: {k}/{n}')
    msk = d.grupo == grp; k = int((p[msk] >= .5).sum()); n = int(msk.sum()); lo, hi = proportion_confint(k, n, method='wilson')
    log(f'   total {grp:10s}: {k}/{n} = {k/n:.3f} [{lo:.3f}; {hi:.3f}]')
log(f'GSE53740 sexo UNKNOWN por grupo: {d[d.sexo == "UNKNOWN"].grupo.value_counts().to_dict()}')
log(f'GSE229738 idade mínima por grupo: {D["GSE229738"][1].groupby("grupo").idade.min().to_dict()}')
open(f'{out}/resumo_mapa.txt', 'w').write('\n'.join(L))
