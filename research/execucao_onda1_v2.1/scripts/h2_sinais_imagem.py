"""H2: direção do efeito dos alelos de risco de sCJD (STX6, GAL3ST1) em traços de imagem cerebral,
a partir das colocalizações GWAS-GWAS do Open Targets (betaRatioSignAverage).
Convenção (conferida à mão, ver relatorio): sinal +1 = o alelo de RISCO de sCJD aumenta o traço.
Uso: python h2_sinais_imagem.py ot_coloc_scjd.tsv SAIDA_DIR"""
import sys, re, pandas as pd, numpy as np
from scipy.stats import binomtest
df = pd.read_csv(sys.argv[1], sep='\t'); out = sys.argv[2]
img_auth = {'Smith SM', 'Fu J'}
def familia(t):
    t2 = t.replace('IDP ', '')
    if 'intensity-contrast' in t2: return 'contraste_cinza_branca'
    m = re.search(r'dMRI (?:TBSS|ProbtrackX) (FA|MD|MO|L1|L2|L3|ICVF|OD|ISOVF)\b', t2)
    if m: return 'dMRI_' + m.group(1)
    m = re.search(r'DTI (?:TBSS|autoptx)\S* (FA|MD|MO|L1|L2|L3)\b', t2) or re.search(r'dMRI \S+ (FA|MD|MO|L1|L2|L3|ICVF|OD|ISOVF)\b', t2)
    if m: return 'dMRI_' + m.group(1)
    if re.search(r'NODDI|ICVF', t2): return 'dMRI_ICVF'
    if 'thickness' in t2: return 'espessura'
    if re.search(r'\bintensity\b', t2): return 'intensidade_T1'   # ex.: "aseg lh intensity Accumbens-area" mede intensidade, não área
    if 'aseg' in t2 and 'Holes' not in t2: return 'volume'   # estruturas do aseg são volumes (ex.: "Left-Accumbens-area")
    if re.search(r'\barea\b', t2): return 'area'
    if re.search(r'volume|Vol\b|vol\b|FAST|FIRST', t2): return 'volume'
    if re.search(r'SWI|T2star|QSM', t2): return 'ferro_T2*'
    return 'outro'
im = df[df.author.isin(img_auth)].copy()
im['familia'] = im.trait.map(familia)
tab = im.groupby(['familia', 'locus']).sign.agg(n='size', n_sinal='count', pos=lambda s: (s > 0).sum(), neg=lambda s: (s < 0).sum()).unstack('locus')
tab.to_csv(f'{out}/h2_familias_sinal.tsv', sep='\t')
print(tab.to_string())
# traços com nome idêntico nos dois loci (teste direto da previsão)
w = im.dropna(subset=['sign']).groupby(['trait', 'locus']).sign.mean().unstack('locus').dropna()
w['concorda'] = np.sign(w['stx6']) == np.sign(w['gal'])
w.to_csv(f'{out}/h2_tracos_compartilhados.tsv', sep='\t')
k = int(w.concorda.sum()); n = len(w)
print('\ntraços ainda em outro:', im[im.familia=='outro'].trait.tolist())
print(f'\ntraços idênticos com sinal nos dois loci: {n}; concordantes: {k}')
# famílias independentes: unidade de inferência = família (traços dentro da família são muito correlacionados)
fam = im[im.familia != 'outro'].dropna(subset=['sign']).groupby(['familia', 'locus']).sign.mean().unstack('locus').dropna()
fam['concorda'] = np.sign(fam['stx6']) == np.sign(fam['gal'])
print('\npor família (média do sinal):'); print(fam.to_string())
kf, nf = int(fam.concorda.sum()), len(fam)
print(f'famílias concordantes {kf}/{nf}; binomial bilateral p={binomtest(kf, nf, 0.5).pvalue:.3g}')
fam.to_csv(f'{out}/h2_familias_concordancia.tsv', sep='\t')
