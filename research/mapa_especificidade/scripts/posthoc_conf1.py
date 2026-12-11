# Pós-hoc (não pré-registrado): efeito de chip no GSE156994 para os 2 CpGs "sobreviventes" e o AIM2; gradiente de MRC.
import os as _os, sys as _sys
def caminho(nome):  # entradas por variável de ambiente (ver README.md do mapa)
    v = _os.environ.get(nome)
    if not v: _sys.exit(f'defina a variável de ambiente {nome} (ver README.md)')
    return v

import pandas as pd, numpy as np, statsmodels.formula.api as smf, runpy, sys
meta=pd.read_csv(caminho('DCJ_META156'),sep='\t').set_index('gsm')
Bmin=pd.read_parquet(caminho('DCJ_MIN_PARQUET'))
print(pd.crosstab(meta.chip, meta.caso).describe())
mixed=pd.crosstab(meta.chip, meta.caso); print('chips com casos e controles:', ((mixed>0).all(1)).sum(), 'de', len(mixed), '; amostras nesses chips', mixed[(mixed>0).all(1)].sum().to_dict())
man=pd.read_csv(caminho('DCJ_MANIFESTO'), usecols=lambda c: c in ['IlmnID','Name','CHR','MAPINFO','UCSC_RefGene_Name','UCSC_RefGene_Group','Relation_to_UCSC_CpG_Island'], low_memory=False)
k='Name' if 'Name' in man else 'IlmnID'
print(man[man[k].isin(['cg15197458','cg04757081','cg10636246'])].to_string())
for cg in ['cg15197458','cg04757081','cg10636246']:
    d=meta.copy(); d['y']=Bmin.loc[cg,d.index].values
    m=smf.ols('y ~ caso + idade + feminino + C(chip)',data=d).fit(); print(cg,'sCJD-controle com chip fixo:',round(m.params.caso,4),m.conf_int().loc['caso'].round(4).tolist(),'p=%.2g'%m.pvalues.caso)
    dc=d[d.caso==1].dropna(subset=['mrc'])
    m2=smf.ols('y ~ mrc + idade + feminino',data=dc).fit(); print('   dentro dos casos, por ponto de MRC:',round(m2.params.mrc,5),'p=%.2g'%m2.pvalues.mrc,'n',int(m2.nobs))
    print('   medianas', d.groupby('caso').y.median().round(4).to_dict())
