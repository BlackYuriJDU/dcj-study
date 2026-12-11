# Pós-hoc: efeito da sCJD com e sem chip, betas dos autores e betas mínimos.
import os as _os, sys as _sys
def caminho(nome):  # entradas por variável de ambiente (ver README.md do mapa)
    v = _os.environ.get(nome)
    if not v: _sys.exit(f'defina a variável de ambiente {nome} (ver README.md)')
    return v

import pandas as pd, numpy as np, gzip, statsmodels.formula.api as smf, rdata, statsmodels.api as sm
meta=pd.read_csv(caminho('DCJ_META156'),sep='\t').set_index('gsm')
want=['cg15197458','cg04757081','cg10636246','cg17515347']
A={}
with gzip.open(caminho('DCJ_MATRIX156'),'rt') as f:
    hdr=None
    for l in f:
        if l.startswith('"ID_REF"'): hdr=[x.strip('"') for x in l.rstrip('\n').split('\t')]; continue
        if hdr and l.split('\t')[0].strip('"') in want:
            v=l.rstrip('\n').split('\t'); A[v[0].strip('"')]=pd.to_numeric(pd.Series(v[1:],index=hdr[1:]),errors='coerce')/100
A=pd.DataFrame(A).loc[meta.index]
Bmin=pd.read_parquet(caminho('DCJ_MIN_PARQUET'))
ref=rdata.conversion.convert(rdata.parser.parse_file(caminho('DCJ_EPIDISH')))['centDHSbloodDMC.m'].to_pandas()
com=ref.index.intersection(Bmin.index); R=ref.loc[com]; res={}
for g in meta.index:
    y=Bmin.loc[com,g]; ok=y.notna(); w=np.clip(sm.RLM(y[ok].values,sm.add_constant(R[ok].values,has_constant="add"),M=sm.robust.norms.HuberT()).fit(maxiter=200).params[1:],0,None); res[g]=w/w.sum()
CELS=pd.DataFrame(res,index=R.columns).T; d0=meta.join(CELS)
for fonte,M in [('autores',A),('minimos',Bmin.loc[want,meta.index].T)]:
    for cg in want:
        d=d0.copy(); d['y']=M[cg].values
        for f in ['y ~ caso + idade + feminino + B + NK + CD4T + CD8T + Mono','y ~ caso + idade + feminino + B + NK + CD4T + CD8T + Mono + C(chip)']:
            m=smf.ols(f,data=d).fit(); ci=m.conf_int().loc['caso']
            print(f'{fonte:8s} {cg} {"com chip" if "chip" in f else "sem chip"}: {m.params.caso:+.4f} [{ci[0]:+.4f}; {ci[1]:+.4f}] p={m.pvalues.caso:.2g}')
