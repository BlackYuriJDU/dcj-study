"""H3: a assinatura de metilação do sangue na sCJD é de prion ou de doença grave?
Entradas: betas mínimos (h3_preprocessa_idat_minimo.py), betas dos autores (series matrix, ChAMP+BMIQ+ComBat+RefBase),
metadados, referência EpiDISH centDHSbloodDMC.m (7 tipos celulares; Zheng et al. 2018).
Uso: python h3_analise.py BETAS_MIN.parquet SERIES_MATRIX_GZ METADADOS.tsv EPIDISH.rda SAIDA_DIR"""
import sys, gzip, numpy as np, pandas as pd, statsmodels.api as sm, statsmodels.formula.api as smf, rdata
bmin_p, smx, meta_p, rda, out = sys.argv[1:6]
CPG38 = ['cg10636246','cg02481950','cg14427590','cg05740793','cg13965201','cg21540367','cg05001044','cg09048334','cg22519265',
 'cg02448796','cg17641710','cg03819286','cg10855342','cg15197458','cg00832928','cg22688566','cg25966751','cg20056593','cg27229664',
 'cg22505006','cg05343106','cg17714703','cg07081759','cg13444131','cg22434506','cg17515347','cg20003976','cg09007354','cg20285559',
 'cg19769147','cg24843003','cg03393322','cg04757081','cg01084918','cg01101459','cg03546163','cg21393135','cg21155515']
FOCO = {'cg10636246': 'AIM2_1', 'cg17515347': 'AIM2_2', 'cg03546163': 'FKBP5'}
meta = pd.read_csv(meta_p, sep='\t').set_index('gsm')
B = pd.read_parquet(bmin_p)[meta.index]
# 1) deconvolução celular (EpiDISH RPC = regressão robusta de Huber com intercepto; intercepto descartado, truncar em 0 e normalizar)
ref = rdata.conversion.convert(rdata.parser.parse_file(rda))['centDHSbloodDMC.m'].to_pandas()
common = ref.index.intersection(B.index); R = ref.loc[common]
cells = {}
for g in B.columns:
    y = B.loc[common, g]; ok = y.notna()
    # como o EpiDISH::DoRPC: rlm(amostra ~ referência) COM intercepto, que é descartado antes de truncar e normalizar
    fit = sm.RLM(y[ok].values, sm.add_constant(R[ok].values, has_constant='add'), M=sm.robust.norms.HuberT()).fit(maxiter=200)
    w = np.clip(fit.params[1:], 0, None); cells[g] = w / w.sum()
CEL = pd.DataFrame(cells, index=R.columns).T
CEL['Gran'] = CEL.Neutro + CEL.Eosino
CEL.to_csv(f'{out}/h3_proporcoes_celulares.tsv', sep='\t')
D = meta.join(CEL)
from scipy.stats import mannwhitneyu, spearmanr
lin = ['== Proporções celulares (EpiDISH RPC sobre betas mínimos) ==', f'CpGs de referência usados: {len(common)}/333']
for c in ['Neutro', 'Gran', 'CD4T', 'B', 'NK', 'Mono', 'CD8T']:
    a, b = D.loc[D.caso == 1, c], D.loc[D.caso == 0, c]
    lin.append(f'{c}: sCJD mediana {a.median():.3f} vs controle {b.median():.3f}; Mann-Whitney p={mannwhitneyu(a, b).pvalue:.2e}')
cs = D[(D.caso == 1) & D.mrc.notna()]
r, p = spearmanr(cs.mrc, cs.Neutro); lin.append(f'Dentro dos casos (n={len(cs)}): Spearman MRC x neutrófilos rho={r:.3f} p={p:.2e} (MRC baixo = mais grave)')
lin.append(f'Granulócitos > 0,75: sCJD {(D[D.caso==1].Gran>0.75).sum()}, controles {(D[D.caso==0].Gran>0.75).sum()} (artigo: 58 e 16)')
# 2) betas dos autores para os 38 CpGs
A = {}
with gzip.open(smx, 'rt') as f:
    hdr = None
    for l in f:
        if l.startswith('"ID_REF"'): hdr = [x.strip('"') for x in l.rstrip('\n').split('\t')]; continue
        if hdr and l.split('\t')[0].strip('"') in CPG38:
            v = l.rstrip('\n').split('\t'); A[v[0].strip('"')] = pd.to_numeric(pd.Series(v[1:], index=hdr[1:]), errors='coerce') / 100
A = pd.DataFrame(A)
# 3) modelos por CpG
cel = 'Neutro + B + NK + CD4T + CD8T + Mono'
rows = []
for cg in CPG38:
    if cg not in B.index: continue
    d = D.copy(); d['y'] = B.loc[cg, D.index].values; d['ya'] = A.loc[D.index, cg].values if cg in A else np.nan
    d['grav'] = 20 - d.mrc  # 0 = sem incapacidade (controles), 20 = moribundo
    def fit(f, data, term):
        try:
            m = smf.ols(f, data=data).fit(); return m.params.get(term, np.nan), m.bse.get(term, np.nan), m.pvalues.get(term, np.nan), int(m.nobs)
        except Exception: return (np.nan,) * 4
    row = {'cpg': cg, 'rotulo': FOCO.get(cg, '')}
    for nome, f, data, term in [
        ('min_caso_sem_celula', 'y ~ caso + idade + feminino + C(chip)', d, 'caso'),
        ('min_caso_com_celula', f'y ~ caso + idade + feminino + C(chip) + {cel}', d, 'caso'),
        ('autores_caso', 'ya ~ caso + idade + feminino', d, 'caso'),
        ('min_mrc_casos_sem_celula', 'y ~ mrc + idade + feminino', d[(d.caso == 1) & d.mrc.notna()], 'mrc'),
        ('min_mrc_casos_com_celula', f'y ~ mrc + idade + feminino + {cel}', d[(d.caso == 1) & d.mrc.notna()], 'mrc'),
        ('autores_mrc_casos', 'ya ~ mrc + idade + feminino', d[(d.caso == 1) & d.mrc.notna()], 'mrc'),
        # caso e gravidade juntos (controles com grav=0): se o termo 'caso' some e 'grav' fica, o sinal segue a gravidade
        ('autores_caso|grav', 'ya ~ caso + grav + idade + feminino', d[d.mrc.notna()], 'caso'),
        ('autores_grav|caso', 'ya ~ caso + grav + idade + feminino', d[d.mrc.notna()], 'grav'),
        ('min_caso|grav_cel', f'y ~ caso + grav + idade + feminino + C(chip) + {cel}', d[d.mrc.notna()], 'caso'),
        ('min_grav|caso_cel', f'y ~ caso + grav + idade + feminino + C(chip) + {cel}', d[d.mrc.notna()], 'grav')]:
        b, se, p, n = fit(f, data, term); row[f'{nome}_b'] = b; row[f'{nome}_p'] = p; row[f'{nome}_n'] = n
    rows.append(row)
T = pd.DataFrame(rows); T.to_csv(f'{out}/h3_modelos_38cpg.tsv', sep='\t', index=False)
lin.append('\n== 38 CpGs: resumo ==')
for k in ['min_caso_sem_celula', 'min_caso_com_celula', 'autores_caso', 'min_mrc_casos_com_celula', 'autores_mrc_casos', 'autores_caso|grav', 'autores_grav|caso', 'min_caso|grav_cel', 'min_grav|caso_cel']:
    lin.append(f'{k}: p<0,05 em {(T[k+"_p"] < 0.05).sum()}/{len(T)}; p<0,05/38 em {(T[k+"_p"] < 0.05/38).sum()}')
# concordância de sinal: o efeito da gravidade dentro dos casos aponta para o mesmo lado do efeito caso-controle?
s = np.sign(T['autores_caso_b']) == np.sign(-T['autores_mrc_casos_b'])
lin.append(f'Sinal de (menor MRC = mais grave) igual ao sinal caso-controle (betas dos autores): {s.sum()}/{len(T)}')
s2 = np.sign(T['min_caso_com_celula_b']) == np.sign(-T['min_mrc_casos_com_celula_b'])
lin.append(f'Idem, betas mínimos com ajuste celular: {s2.sum()}/{len(T)}')
lin.append('\n== CpGs em foco ==')
cols = [c for c in T.columns if c.endswith('_b') or c.endswith('_p')]
for cg in FOCO:
    r = T[T.cpg == cg].iloc[0]
    lin.append(f'{cg} ({FOCO[cg]}): ' + '; '.join(f'{c}={r[c]:.3g}' for c in cols))
# 4) estratos de gravidade (sem supor linearidade): controles, casos leves (MRC>=10), casos graves (MRC<10)
lin.append('\n== Estratos de gravidade (betas dos autores, já corrigidos para célula; média e IC95% bootstrap) ==')
D['estrato'] = np.where(D.caso == 0, '0_controle', np.where(D.mrc >= 10, '1_caso_MRC>=10', np.where(D.mrc < 10, '2_caso_MRC<10', '3_caso_MRC_ausente')))
rng = np.random.default_rng(1)
for cg in FOCO:
    y = A.loc[D.index, cg]
    partes = []
    for e, g in y.groupby(D.estrato):
        bs = [rng.choice(g.values, len(g)).mean() for _ in range(2000)]
        partes.append(f'{e} n={len(g)} média={g.mean():.4f} [{np.percentile(bs,2.5):.4f}; {np.percentile(bs,97.5):.4f}]')
    lin.append(f'{cg} ({FOCO[cg]}): ' + ' | '.join(partes))
    leve = y[D.estrato == '1_caso_MRC>=10']; ctl = y[D.estrato == '0_controle']; grave = y[D.estrato == '2_caso_MRC<10']
    lin.append(f'   leve vs controle: Mann-Whitney p={mannwhitneyu(leve, ctl).pvalue:.3g}; grave vs leve: p={mannwhitneyu(grave, leve).pvalue:.3g}')
pd.DataFrame({'estrato': D.estrato}).to_csv(f'{out}/h3_estratos.tsv', sep='\t')
open(f'{out}/h3_resumo.txt', 'w').write('\n'.join(lin)); print('\n'.join(lin))
