# Pós-hoc: impacto do intercepto da deconvolução EpiDISH RPC (como o DoRPC) no AIM2 da sCJD e do Still.
import os as _os, sys as _sys
def caminho(nome):  # entradas por variável de ambiente (ver README.md do mapa)
    v = _os.environ.get(nome)
    if not v: _sys.exit(f'defina a variável de ambiente {nome} (ver README.md)')
    return v

import pandas as pd, numpy as np, statsmodels.api as sm, statsmodels.formula.api as smf, rdata
ref=rdata.conversion.convert(rdata.parser.parse_file(caminho('DCJ_EPIDISH')))['centDHSbloodDMC.m'].to_pandas()
def deconv(B, intercept):
    com=ref.index.intersection(B.index); R=ref.loc[com]; res={}
    for g in B.columns:
        y=B.loc[com,g]; ok=y.notna(); X=R[ok].values
        if intercept: X=sm.add_constant(X,has_constant='add')
        w=sm.RLM(y[ok].values,X,M=sm.robust.norms.HuberT()).fit(maxiter=200).params
        if intercept: w=w[1:]
        w=np.clip(w,0,None); res[g]=w/w.sum()
    return pd.DataFrame(res,index=R.columns).T
CEL=['B','NK','CD4T','CD8T','Mono']
meta=pd.read_csv(caminho('DCJ_META156'),sep='\t').set_index('gsm')
Bmin=pd.read_parquet(caminho('DCJ_MIN_PARQUET'))[meta.index]
for ic in [False,True]:
    Cx=deconv(Bmin.loc[Bmin.index.intersection(ref.index)],ic); d=meta.join(Cx); d['y']=Bmin.loc['cg10636246',d.index].values
    m=smf.ols('y ~ caso + idade + feminino + '+'+'.join(CEL),data=d).fit()
    print('GSE156994 intercepto',ic,'neutro mediano',round(Cx.Neutro.median(),3),'AIM2 sCJD',round(m.params.caso,4),m.conf_int().loc['caso'].round(4).tolist())
a=pd.read_csv(_os.path.join(caminho('DCJ_RECORTES'), 'sub_GSE229738_aosd.tsv'),sep='\t',index_col=0).apply(pd.to_numeric,errors='coerce'); a=a[[c for c in a.columns if c.startswith('SAMPLE')]]
h=[l for l in open(_os.path.join(caminho('DCJ_CABECALHOS'), 'GSE229738_header.txt')) if l.startswith('!Sample_description') or l.startswith('!Sample_characteristics_ch1')]
rows={}
for l in h:
    v=[x.strip('"') for x in l.rstrip('\n').split('\t')[1:]]; rows.setdefault(l.split('\t')[0],[]).append(v)
ch=rows['!Sample_characteristics_ch1']; de=rows['!Sample_description']
md=pd.DataFrame({'amostra':de[1],'grupo':[x.split(': ')[1] for x in ch[3]],'idade':[float(x.split(': ')[1]) for x in ch[1]],'feminino':[int('female' in x) for x in ch[0]]}).set_index('amostra')
md=md.loc[a.columns]
for ic in [False,True]:
    Cx=deconv(a,ic); d=md.join(Cx); d['y']=a.loc['cg10636246',d.index].values; d['still']=(d.grupo!='normal').astype(int)
    m=smf.ols('y ~ still + idade + feminino + '+'+'.join(CEL),data=d).fit()
    print('GSE229738 intercepto',ic,'neutro mediano',round(Cx.Neutro.median(),3),'AIM2 Still',round(m.params.still,4),m.conf_int().loc['still'].round(4).tolist())
