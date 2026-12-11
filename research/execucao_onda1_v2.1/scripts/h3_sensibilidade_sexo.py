"""H3: checagem de sexo pelo cromossomo X e sensibilidade sem as amostras discordantes.
A saída traz só a contagem das discordantes, sem rótulos de amostra.
Uso: python h3_sensibilidade_sexo.py BETAS_MIN.parquet MANIFESTO_LIMPO_CSV METADADOS.tsv CELULAS.tsv SAIDA_TXT"""
import sys, numpy as np, pandas as pd, statsmodels.formula.api as smf
bp, manp, metap, celp, out = sys.argv[1:6]
B = pd.read_parquet(bp); meta = pd.read_csv(metap, sep='\t').set_index('gsm'); cel = pd.read_csv(celp, sep='\t', index_col=0)
lines = open(manp).read().split('\n'); ic = [k for k, l in enumerate(lines) if l.startswith('[Controls]')][0]
man = pd.read_csv(manp, nrows=ic - 1, usecols=['IlmnID', 'CHR'], dtype=str).set_index('IlmnID')
x = man.index[(man.CHR == 'X') & man.index.str.startswith('cg')].intersection(B.index)
medx = B.loc[x, meta.index].median()
meta['sexo_x'] = np.where(medx > 0.4, 'female', 'male')
disc = meta[meta.sexo.str.lower() != meta.sexo_x]
L = [f'CpGs do X: {len(x)}; mediana do beta no X: homens anotados {medx[meta.feminino==0].median():.3f}, mulheres {medx[meta.feminino==1].median():.3f}',
     # só contagens: os rótulos e diagnósticos por amostra não são publicados
     f'Discordantes (sexo anotado vs X): {len(disc)} ({int((disc.caso == 1).sum())} caso(s), {int((disc.caso == 0).sum())} controle(s)); '
     f'chips com mais de uma discordante: {int((disc.chip.value_counts() > 1).sum())}']
d = meta.join(cel); d['grav'] = 20 - d.mrc
for rot, dd in [('todos', d), ('sem discordantes de sexo', d.drop(disc.index))]:
    for cg in ['cg10636246', 'cg17515347', 'cg03546163']:
        dd = dd.copy(); dd['y'] = B.loc[cg, dd.index].values
        a = smf.ols('y ~ caso + idade + feminino + C(chip) + Neutro + B + NK + CD4T + CD8T + Mono', data=dd).fit()
        c = dd[(dd.caso == 1) & dd.mrc.notna()]
        m = smf.ols('y ~ mrc + idade + feminino + Neutro + B + NK + CD4T + CD8T + Mono', data=c).fit()
        L.append(f'[{rot}] {cg}: caso-controle b={a.params.caso:.4f} p={a.pvalues.caso:.2e} (n={int(a.nobs)}); MRC nos casos b={m.params.mrc:.4f}/ponto p={m.pvalues.mrc:.2e} (n={int(m.nobs)})')
open(out, 'w').write('\n'.join(L)); print('\n'.join(L))
