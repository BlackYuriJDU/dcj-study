"""Figura 1. A: excesso nas direções de autovalor baixo, seis GWAS. B: sCJD calibrada por faixa, contra o melhor ajuste de cada explicação sozinha.
Uso: python -I figura.py resultados/baixas.json resultados/p1.json resultados/figura1.png"""
import json, sys
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

INK, SEC, G, AZ, LA = '#191919', '#666666', '#9c9c9c', '#257de0', '#f47230'
b = json.load(open(sys.argv[1]))['comum']['0,3–0,8']; p = json.load(open(sys.argv[2]))['calibrado']; vg = lambda v, _=0: f'{v:.2f}'.replace('.', ',')
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 10, 'text.color': INK}); fig, (a, c) = plt.subplots(1, 2, figsize=(10.4, 4.5), dpi=200, gridspec_kw={'width_ratios': [1, 1.25]})
N = {'scjd': 'sCJD', 'crohn': 'Crohn', 'idade': 'Idade de início*', 'lbd': 'Corpos de Lewy', 'als': 'ELA', 'duracao': 'Duração*'}
for y, g in enumerate(list(N)[::-1]):
    v, e = b['F'][g]; cor = AZ if g == 'scjd' else SEC; a.errorbar(v, y, xerr=1.96 * e, fmt='o', ms=8, color=cor, ecolor=cor, elinewidth=2, mec='white', mew=1); a.text(1.056, y, vg(v), va='center', color=INK if g == 'scjd' else SEC, fontsize=9)
a.axvline(1, color=G, lw=1); a.set_yticks(range(6), list(N.values())[::-1]); a.set_xlim(.945, 1.068); a.set_xlabel('Variância observada ÷ esperada só com ruído (IC95%)', color=SEC); a.set_title('A. Onde quase não cabe genética,\nsó a sCJD tem excesso', loc='left', fontsize=11.5)
a.text(.945, -1.55, '* GWAS só entre os casos de sCJD', color=SEC, fontsize=8.5)
x = np.arange(8); F, ep = np.array(p['F']), np.array(p['ep'])
c.plot(x, p['1/l']['previsto_a1'], color=LA, lw=2, label='Só genética, variância ∝ 1/LD (melhor ajuste)'); a0 = p['so_inflacao']['a']; c.plot(x, np.full(8, a0), color=AZ, lw=2, ls=(0, (5, 3)), label='Só inflação do ruído (melhor ajuste)')
c.errorbar(x, F, 1.96 * ep, fmt='o', ms=8, color=INK, ecolor=G, elinewidth=1.5, mec='white', mew=1, label='sCJD calibrada (IC95%)'); c.axhline(1, color=G, lw=1)
c.set_xticks(x, ['0,3–\n0,5', '0,5–\n0,8', '0,8–\n1,2', '1,2–\n2', '2–4', '4–8', '8–16', '>16']); c.set_xlabel('Autovalor da direção (baixo = contraste entre SNPs vizinhos)', color=SEC); c.set_ylim(.985, 1.215); c.set_title('B. O excesso não some nas direções baixas,\ncomo a genética sozinha faria', loc='left', fontsize=11.5); c.legend(frameon=False, loc='upper left', fontsize=9)
for q in (a, c):
    q.set_axisbelow(True); q.grid(axis='x' if q is a else 'y', color='#e6e6e6', lw=.7); q.tick_params(colors=SEC, length=0); [q.spines[s].set_visible(False) for s in ('top', 'right', 'left')]; q.spines['bottom'].set_color('#c8c8c8')
a.xaxis.set_major_formatter(vg); c.yaxis.set_major_formatter(vg); a.tick_params(axis='y', labelcolor=INK)
fig.tight_layout(w_pad=3); fig.savefig(sys.argv[3], metadata={'Software': None})
