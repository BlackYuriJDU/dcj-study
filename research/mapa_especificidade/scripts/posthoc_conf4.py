# Pós-hoc: detalhes dos CpGs que sobrevivem só contra neurodegeneração; anotação e gradiente de MRC.
import os as _os, sys as _sys
def caminho(nome):  # entradas por variável de ambiente (ver README.md do mapa)
    v = _os.environ.get(nome)
    if not v: _sys.exit(f'defina a variável de ambiente {nome} (ver README.md)')
    return v

import pandas as pd, numpy as np, statsmodels.formula.api as smf
pd.set_option('display.width',250)
S=['cg05740793','cg13965201','cg17714703','cg21393135','cg05343106','cg05001044']
E=pd.read_csv(_os.path.join(caminho('DCJ_SAIDA_MAPA'), 'efeito_scjd_com_chip.tsv'),sep='\t',index_col=0)
T=pd.read_csv(_os.path.join(caminho('DCJ_SAIDA_MAPA'), 'contrastes_38cpg.tsv'),sep='\t')
man=pd.read_csv(caminho('DCJ_MANIFESTO'), usecols=lambda c: c in ['Name','CHR','MAPINFO','UCSC_RefGene_Name','UCSC_RefGene_Group','Relation_to_UCSC_CpG_Island'], low_memory=False).set_index('Name')
for cg in S:
    a=man.loc[cg]; e=E.loc[cg]
    print(f"\n{cg} chr{a.CHR}:{int(a.MAPINFO)} {a.UCSC_RefGene_Name} {a.UCSC_RefGene_Group} {a.Relation_to_UCSC_CpG_Island} | sCJD Δβ com chip: mín {e.min_chip_delta:+.4f} (p={e.min_chip_p:.1g}), autores {e.aut_chip_delta:+.4f} (p={e.aut_chip_p:.1g})")
    t=T[T.cpg==cg][['coorte','grupo','delta','ic_inf','ic_sup','n_grupo']]
    t['fracao_scjd']=t.delta/e.aut_chip_delta
    print(t.round(4).to_string(index=False))
meta=pd.read_csv(caminho('DCJ_META156'),sep='\t').set_index('gsm')
Bmin=pd.read_parquet(caminho('DCJ_MIN_PARQUET'))
for cg in S:
    d=meta[meta.caso==1].copy(); d['y']=Bmin.loc[cg,d.index].values; d=d.dropna(subset=['mrc','y'])
    m=smf.ols('y ~ mrc + idade + feminino + C(chip)',data=d).fit(); print(cg,'MRC dentro dos casos (chip):',f'{m.params.mrc:+.5f} p={m.pvalues.mrc:.2g}')
