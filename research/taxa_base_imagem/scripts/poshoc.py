"""Checagens pós-hoc (não pré-registradas) da taxa de base.
Uso: python poshoc.py UNIVERSO.parquet CS_GWAS.parquet COLOC_DIR STUDY_DIR ESTUDOS_IMAGEM.tsv SAIDA.txt"""
import sys, glob, os, numpy as np, pandas as pd, pyarrow.parquet as pq, pyarrow as pa, pyarrow.compute as pc
import statsmodels.formula.api as smf
univ_p, cs_p, coloc_dir, study_dir, img_p, out = sys.argv[1:7]
d = pd.read_parquet(univ_p)
st = pd.concat([pq.read_table(p, columns=['studyId','projectId','publicationFirstAuthor','cohorts','traitFromSource']).to_pandas() for p in glob.glob(os.path.join(study_dir, '*.parquet'))]).set_index('studyId')
img = set(pd.read_csv(img_p, sep='\t').studyId)
cs = pq.read_table(cs_p, columns=['id','studyId']).to_pandas()
img_cs = pa.array(sorted(set(cs.id[cs.studyId.isin(img)])))
# Y1 estrito: só COLOC com h4 >= 0.8
L=[]
nl=[]
for p in glob.glob(os.path.join(coloc_dir, '*.gwas.parquet')):
    t = pq.read_table(p, columns=['leftLocusId','rightLocusId','colocalisationMethod','h4'])
    t = t.filter(pc.greater_equal(t['h4'], 0.8))  # na 26.12 há um só método (COLOC_PIP_ECAVIAR) com h4 e clpp
    nl.append(t.filter(pc.is_in(t['rightLocusId'], value_set=img_cs))['leftLocusId'].to_pandas())
    nl.append(t.filter(pc.is_in(t['leftLocusId'], value_set=img_cs))['rightLocusId'].to_pandas())
ns = pd.concat(nl).value_counts()
d['Yc'] = (ns.reindex(d.index).fillna(0) >= 1).astype(int)
d['proj'] = d.studyId.map(st.projectId).astype(str)
coh = d.studyId.map(st.cohorts)
d['ukb'] = coh.apply(lambda c: c is not None and any('UKB' in str(x).upper() or 'UK BIOBANK' in str(x).upper() for x in (c if hasattr(c,'__iter__') and not isinstance(c,str) else [c])))
def pb(ps,k):
    v=np.array([1.]); [v:=np.convolve(v,[1-p,p]) for p in ps]; return v[k:].sum()
def bloco(rot, uu, y='Y1'):
    s = d[d.studyId=='GCST90001389']; u = uu[uu.studyId!='GCST90001389']
    m = smf.logit(f'{y} ~ cr(maf, df=3, constraints="center") + mlp + lnvar + lN + C(metodo) + qtl', data=u).fit(disp=0, maxiter=200)
    p = m.predict(s); obs=int(s[y].sum())
    L.append(f'[pós-hoc {rot}] {y}: taxa {u[y].mean():.4f} (n={len(u)}); sCJD {obs}/3 ({", ".join(str(int(v)) for v in s[y])}); previstos {", ".join(f"{v:.3f}" for v in p)}; P(X≥obs) = {pb(p.values,obs):.4g}')
bloco('só linhas com h4 ≥ 0,8', d, 'Yc')
bloco('sem estudos com UK Biobank nas coortes', d[~d.ukb])
bloco('só projeto GCST (GWAS Catalog)', d[d.proj=='GCST'])
L.append(f'Estudos com UK Biobank no universo: {d.ukb.mean():.3f} dos credible sets; projetos: {d.proj.value_counts().head(5).to_dict()}')
# a sCJD inclui UK Biobank?
L.append(f'Coortes do GWAS da sCJD no Open Targets: {st.loc["GCST90001389","cohorts"]}')
# quantis de -log10p e nvar da sCJD no universo
s = d[d.studyId=='GCST90001389']
for c in ['mlp','nvar','maf','lN']:
    L.append(f'quantil da sCJD em {c}: ' + ', '.join(f'{(d[c] < v).mean():.2f}' for v in s[c]))
open(out, 'w').write('\n'.join(L)+'\n'); print('\n'.join(L))
