"""Taxa de base pareada da colocalização com imagem cerebral (pré-registro em ../PRE_REGISTRO.md).

Entradas (Open Targets 26.12, FTP do EBI), já reduzidas por scripts/reduz_coloc.py e scripts/reduz_credible_set_variant.py:
  CS_GWAS      credible sets GWAS (id, studyId, leadVariantId, fineMappingMethod, chromosome)
  CSV_DIR      por parte do credible_set_variant: *.nvar.parquet e *.lead.parquet
  COLOC_DIR    por parte do colocalisation: *.gwas.parquet (GWAS-GWAS) e *.qtl.parquet (loci com QTL)
  STUDY_DIR    study/0000000{0,1}.parquet
Uso: python taxa_base.py CS_GWAS CSV_DIR COLOC_DIR STUDY_DIR SAIDA_DIR
"""
import sys, glob, os, numpy as np, pandas as pd, pyarrow.parquet as pq
import statsmodels.formula.api as smf
cs_p, csv_dir, coloc_dir, study_dir, out = sys.argv[1:6]
os.makedirs(out, exist_ok=True)
SCJD = 'GCST90001389'
IMG_AUTORES = ['Smith SM', 'Fu J']
# Lista fixada antes de rodar (pré-registro, análise 3)
NEURO = ['alzheimer', 'parkinson', 'amyotrophic', 'multiple sclerosis', 'epilep', 'schizophren', 'bipolar', 'depress',
         'migraine', 'dementia', 'autis', 'attention deficit', 'huntington', 'neuropathy', 'narcolep', 'restless legs',
         'glioma', 'stroke', 'progressive supranuclear', 'lewy', 'frontotemporal', 'creutzfeldt', 'essential tremor', 'dystonia']
L = []
def log(s): L.append(s); print(s)

st = pd.concat([pq.read_table(p, columns=['studyId', 'studyType', 'traitFromSource', 'publicationFirstAuthor', 'nCases', 'nSamples']).to_pandas()
                for p in sorted(glob.glob(os.path.join(study_dir, '*.parquet')))])
st = st[st.studyType == 'gwas']
img_studies = set(st.studyId[st.publicationFirstAuthor.isin(IMG_AUTORES)])
doenca = st[(st.nCases.fillna(0) > 0) & ~st.studyId.isin(img_studies)].copy()
doenca['neuro'] = doenca.traitFromSource.str.lower().apply(lambda t: any(k in t for k in NEURO))
pd.DataFrame({'studyId': sorted(img_studies)}).to_csv(os.path.join(out, 'estudos_imagem.tsv'), sep='\t', index=False)
log(f'Estudos GWAS: {len(st)}; de imagem (Smith SM, Fu J): {len(img_studies)}; de doença (nCases > 0, sem imagem): {len(doenca)}; neurológicos/psiquiátricos: {int(doenca.neuro.sum())}')

cs = pq.read_table(cs_p, columns=['id', 'studyId', 'leadVariantId', 'fineMappingMethod', 'chromosome']).to_pandas()
img_cs = set(cs.id[cs.studyId.isin(img_studies)])
nvar = pd.concat([pq.read_table(p).to_pandas() for p in glob.glob(os.path.join(csv_dir, '*.nvar.parquet'))]).groupby('credibleSetId').nvar.sum()
lead = pd.concat([pq.read_table(p).to_pandas() for p in glob.glob(os.path.join(csv_dir, '*.lead.parquet'))]).drop_duplicates('credibleSetId').set_index('credibleSetId')

import pyarrow as pa, pyarrow.compute as pc
img_arr = pa.array(sorted(img_cs))
partes, ntot, nimg_l = sorted(glob.glob(os.path.join(coloc_dir, '*.gwas.parquet'))), 0, []
for pth in partes:  # uma parte por vez, para caber na memória
    t = pq.read_table(pth, columns=['leftLocusId', 'rightLocusId'])
    ntot += t.num_rows
    nimg_l.append(t.filter(pc.is_in(t['rightLocusId'], value_set=img_arr))['leftLocusId'].to_pandas())
    nimg_l.append(t.filter(pc.is_in(t['leftLocusId'], value_set=img_arr))['rightLocusId'].to_pandas())
    del t
nimg = pd.concat(nimg_l).value_counts()
qtl = set()
for pth in glob.glob(os.path.join(coloc_dir, '*.qtl.parquet')):
    qtl |= set(pq.read_table(pth)['leftLocusId'].to_pylist())
log(f'Partes de colocalização: {len(partes)}; linhas GWAS-GWAS: {ntot}; pares (credible set, imagem) contados nas duas direções: {int(nimg.sum())} (linhas imagem-imagem entram duas vezes, sem efeito sobre Y1/Y20); loci com QTL: {len(qtl)}')

d = cs[cs.studyId.isin(set(doenca.studyId))].copy().set_index('id')
d = d.join(nvar.rename('nvar')).join(lead[['pValueMantissa', 'pValueExponent', 'effectAlleleFrequency', 'sampleSize']])
d['n_img'] = nimg.reindex(d.index).fillna(0).astype(int)
d['Y1'] = (d.n_img >= 1).astype(int); d['Y20'] = (d.n_img >= 20).astype(int)
d['qtl'] = d.index.isin(qtl).astype(int)
d['maf'] = np.minimum(d.effectAlleleFrequency, 1 - d.effectAlleleFrequency)
d['mlp'] = -(np.log10(d.pValueMantissa.astype(float)) + d.pValueExponent)
d['lnvar'] = np.log(d.nvar); d['lN'] = np.log(d.studyId.map(st.set_index('studyId').nSamples).astype(float))  # tamanho amostral do estudo (pré-registro)
d['pos'] = d.leadVariantId.str.split('_').str[1].astype(float)
d['neuro'] = d.studyId.map(doenca.set_index('studyId').neuro)
d['metodo'] = d.fineMappingMethod.astype(str)
n0 = len(d)
d = d.dropna(subset=['maf', 'mlp', 'lnvar', 'lN'])
d = d[(d.maf > 0) & np.isfinite(d.mlp)]
log(f'Credible sets de doença: {n0}; com covariáveis completas: {len(d)}')
d.drop(columns=['leadVariantId']).to_parquet(os.path.join(out, 'universo.parquet'))

s = d[d.studyId == SCJD]
log('sCJD: ' + '; '.join(f'{r.chromosome}:{int(r.pos)} n_img={r.n_img} maf={r.maf:.3f} -log10p={r.mlp:.1f} nvar={r.nvar} metodo={r.metodo} qtl={r.qtl}' for _, r in s.iterrows()))
u = d[d.studyId != SCJD]

def poisson_binom_ge(ps, k):
    dist = np.array([1.0])
    for p in ps: dist = np.convolve(dist, [1 - p, p])
    return dist[k:].sum()

def ajusta(dd, y, qtl_ok=True):
    f = f'{y} ~ cr(maf, df=3, constraints="center") + mlp + lnvar + lN + C(metodo)' + (' + qtl' if qtl_ok else '')
    return smf.logit(f, data=dd).fit(disp=0, maxiter=200)

def bloco(rot, uu, ss, y='Y1', qtl_ok=True):
    ss = ss[ss.metodo.isin(set(uu.metodo))]
    m = ajusta(uu, y, qtl_ok)
    p = m.predict(ss)
    obs = int(ss[y].sum())
    P = poisson_binom_ge(p.values, obs)
    log(f'[{rot}] {y}: taxa no universo {uu[y].mean():.4f} (n={len(uu)}); sCJD observado {obs}/{len(ss)}; '
        f'previstos {", ".join(f"{v:.3f}" for v in p.values)}; esperado {p.sum():.2f}; P(X ≥ obs) = {P:.4g}')
    return P

P1 = bloco('primária', u, s)
# pareamento
from numpy.linalg import inv
X = ['maf', 'mlp', 'lnvar', 'lN']
taxas_viz = []
for _, r in s.iterrows():
    pool = u[u.metodo == r.metodo]
    V = inv(np.cov(pool[X].values.T)); dlt = pool[X].values - r[X].values.astype(float)
    dist = np.einsum('ij,jk,ik->i', dlt, V, dlt)
    viz = pool.iloc[np.argsort(dist)[:200]]
    taxas_viz.append(viz.Y1.mean())
    log(f'[pareamento] sCJD {r.chromosome}:{int(r.pos)} (Y1={r.Y1}): taxa de Y1 nos 200 vizinhos = {viz.Y1.mean():.3f}; Y20 = {viz.Y20.mean():.3f}; com QTL {viz.qtl.mean():.2f}; estudos distintos {viz.studyId.nunique()}')
viz_ok = max(taxas_viz) < s.Y1.mean()
log(f'[pareamento] Poisson-binomial com as taxas dos vizinhos (informativo): P(X ≥ {int(s.Y1.sum())}) = {poisson_binom_ge(np.array(taxas_viz), int(s.Y1.sum())):.4g}')
log(f'[estrato neuro] taxa de Y1 em doenças neurológicas/psiquiátricas: {u[u.neuro == True].Y1.mean():.4f} (n={int((u.neuro == True).sum())}); demais: {u[u.neuro != True].Y1.mean():.4f}')
bloco('estrato neuro', u[u.neuro == True], s)
fora = lambda x: ~(((x.chromosome == '6') & x.pos.between(25e6, 34e6)) | ((x.chromosome == '17') & x.pos.between(45e6, 47e6)))
Pa = bloco('sens a: sem MHC e MAPT', u[fora(u)], s[fora(s)])
bloco('sens b: Y20', u, s, 'Y20')
bloco('sens c: sem QTL', u, s, qtl_ok=False)
uu = u.assign(reg=u.chromosome + ':' + (u.pos // 1e6).astype(int).astype(str)).sort_values('mlp', ascending=False).drop_duplicates(['studyId', 'reg'])
bloco('sens d: 1 por região de 1 Mb por estudo', uu, s)
crit = [P1 <= 0.05, viz_ok, Pa <= 0.05]
dec = 'enriquecimento sustentado' if all(crit) else ('não sustentado' if P1 > 0.05 else 'indeterminado')
log(f'Critério pré-registrado: primária P = {P1:.4g} (≤ 0,05: {crit[0]}); vizinhos abaixo da fração observada {s.Y1.mean():.3f}: {crit[1]}; sensibilidade (a) P = {Pa:.4g} (≤ 0,05: {crit[2]}) → {dec}')
open(os.path.join(out, 'resumo_taxa_base.txt'), 'w').write('\n'.join(L) + '\n')
