"""chi2 médio por faixa de LD score. Uso: python -I figura.py hm3.npz|- resultados/h2.json dados/faixas_ld.tsv resultados/figura1.png"""
import csv, json, pathlib, sys
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.path.insert(0, str(pathlib.Path(__file__).parent))
import estima as E
npz, h2, tsv, png = sys.argv[1:5]
if npz != '-':                                    # '-' redesenha só com o TSV versionado
    d = E.carrega(npz); m = E.fora(d, 'PRNP') & (d['maf'] >= .01) & (d['chi2'] <= 80)
    l, x, blo = d['l_eur'][m], d['chi2'][m], (np.arange(m.sum()) * 200) // m.sum()
    q = np.quantile(l, np.linspace(0, 1, 21)); f = np.clip(np.searchsorted(q, l, 'right') - 1, 0, 19)
    with open(tsv, 'w') as o:
        o.write('faixa\tn\tld_score\tchi2\tep\n')
        for i in range(20):
            s = f == i; a = np.bincount(blo[s], x[s], 200); b = np.bincount(blo[s], minlength=200)
            j = (a.sum() - a) / (b.sum() - b); ep = np.sqrt(199 / 200 * ((j - j.mean()) ** 2).sum())
            o.write(f'{i+1}\t{s.sum()}\t{l[s].mean():.4f}\t{x[s].mean():.5f}\t{ep:.5f}\n')
t = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(open(tsv), delimiter='\t')]
e = json.load(open(h2))['estimadores']['E1_sem_PRNP']; k = E.N / e['M']
INK, SEC = '#191919', '#666666'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 10, 'text.color': INK})
fig, ax = plt.subplots(figsize=(7.2, 4.4), dpi=200)
X = np.array([r['ld_score'] for r in t]); g = np.array([0, X.max() * 1.03])
ax.plot(g, 1 + .26 * k * g, color='#f47230', lw=2, ls=(0, (5, 3)), label='Esperado com h² = 0,26 e sem confundimento (modelo do LDSC)')
ax.plot(g, e['a'] + e['h2'] * k * g, color='#257de0', lw=2, label='Ajuste com intercepto livre: h² = 0,04, intercepto 1,06')
ax.errorbar(X, [r['chi2'] for r in t], [1.96 * r['ep'] for r in t], fmt='o', ms=6, color=INK, ecolor='#9c9c9c', elinewidth=1, mec='white', mew=.8, label='GWAS da sCJD (20 faixas, IC95%)')
ax.axhline(1, color='#9c9c9c', lw=.8); ax.text(g[1], 1.002, 'sem associação', ha='right', va='bottom', color=SEC, fontsize=8.5)
ax.set_xlabel('LD score do SNP (quanta variação vizinha ele representa)', color=SEC); ax.set_ylabel('χ² médio', color=SEC)
ax.set_xlim(*g); ax.set_ylim(.985, None); ax.grid(axis='y', color='#e6e6e6', lw=.7); ax.set_axisbelow(True)
for s in ('top', 'right'): ax.spines[s].set_visible(False)
for s in ('left', 'bottom'): ax.spines[s].set_color('#c8c8c8')
ax.tick_params(colors=SEC); ax.yaxis.set_major_formatter(lambda v, _: f'{v:.2f}'.replace('.', ','))
ax.legend(frameon=False, loc='upper left', fontsize=9)
ax.set_title('A inflação do χ² já aparece inteira nos SNPs de LD baixo', loc='left', fontsize=12, color=INK, pad=12)
fig.tight_layout(); fig.savefig(png, metadata={'Software': None})
