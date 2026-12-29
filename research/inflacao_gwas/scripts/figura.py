"""Figura 1: excesso por faixa de autovalor (sCJD, Lewy e o esperado sob as duas explicações). Uso: python -I figura.py dados resultados resultados/figura1.png"""
import json, pathlib, sys
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.path.insert(0, str(pathlib.Path(__file__).parent))
import ajuste as A, simula as Si, testa as T

D, R, png = sys.argv[1:4]
B, S, L = (dict(np.load(f'{D}/{f}.npz')) for f in ('base', 'somas_scjd', 'somas_lbd')); t = json.load(open(f'{R}/teste.json')); a = json.load(open(f'{R}/ataques.json'))
s, mcl, _ = T.dados(B, S); tot, C, W = A.pesos(s)
INK, SEC, GR = '#191919', '#666666', '#9c9c9c'; AZ, LA = '#257de0', '#f47230'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 9.5, 'text.color': INK})
fig, (ax, bx) = plt.subplots(1, 2, figsize=(10.4, 4.7), dpi=200, gridspec_kw=dict(width_ratios=[1.5, 1]))
x = np.arange(len(T.FAIXAS)); z = a['razao_sem_ajuste']; m = tot[1]
# forma esperada só com genética em LD baixo (variância ∝ 1/LD) no h² que daria a inflação observada, média das réplicas simuladas
Z = dict(np.load(f'{D}/simulacao_medias.npz')); g = Z['ld_baixo']
ax.plot(x, g, color=LA, lw=2, ls=(0, (5, 3))); ax.plot(x, np.full(len(x), 1 + t['principal']['c_so_c']), color=AZ, lw=2)
q = z['scjd']; ax.errorbar(x, q['razao'], 1.96 * np.array(q['ep']), fmt='o', ms=6.5, color=INK, ecolor=GR, elinewidth=1, mec='white', mew=.8, zorder=5)
q = z['lewy']; ax.errorbar(x + .16, q['razao'], 1.96 * np.array(q['ep']), fmt='s', ms=5, color=GR, ecolor='#c8c8c8', elinewidth=1, mec='white', mew=.8, zorder=4)
ax.axhline(1, color=GR, lw=.8); ax.set_xticks(x, [f'{v:g}'.replace('.', ',') for v in T.FAIXAS]); ax.set_ylim(.975, None)
ax.set_xlabel('autovalor do LD da direção (limite inferior da faixa)', color=SEC); ax.set_ylabel('variância de z ÷ variância prevista pelo LD', color=SEC)
ax.set_title('O excesso não some onde a genética teria de sumir', loc='left', fontsize=11.5, pad=30)
h = [plt.Line2D([], [], color=INK, marker='o', ls='', mec='white', ms=7), plt.Line2D([], [], color=GR, marker='s', ls='', mec='white', ms=6), plt.Line2D([], [], color=AZ, lw=2), plt.Line2D([], [], color=LA, lw=2, ls=(0, (3, 1.5)))]
ax.legend(h, ['sCJD (IC95%)', 'Lewy, controle negativo', 'inflação plana', 'genética em LD baixo (simulada)'], frameon=False, ncol=2, fontsize=8.5, loc='lower left', bbox_to_anchor=(-.01, .99), borderaxespad=0)
J = json.load(open(f'{R}/simulacao.json')); nomes = [('LD baixo (g=1)', 'genética em LD baixo\nh² 0,64'), ('LD baixo, HapMap3 (T6)', 'idem, cenário T6\nh² 0,37'), ('deriva 0,062', 'inflação plana\nde 0,062')]
rng = np.random.default_rng(1)
for i, (k, _) in enumerate(nomes):
    v = np.array(J[k]['h2min']); bx.plot(v, 3 - i + rng.uniform(-.16, .16, len(v)), 'o', ms=4, color=AZ if 'deriva' in k else LA, alpha=.55, mec='none')
bx.plot([t['principal']['h2min']], [0], 'o', ms=9, color=INK, mec='white')
bx.annotate(f"{t['principal']['h2min']:.1f}".replace('.', ','), (t['principal']['h2min'], 0), xytext=(9, 0), textcoords='offset points', va='center')
for v, r in ((1., 'teto\nplausível'), (2.68, 'máximo\npossível')):
    bx.axvline(v, color=GR, lw=1, ls=(0, (2, 2))); bx.text(v, 3.62, r, ha='center', va='bottom', color=SEC, fontsize=8)
bx.set_yticks([3, 2, 1, 0], [n for _, n in nomes] + ['sCJD']); bx.set_ylim(-.5, 3.55); bx.set_xlim(0, 5.2); bx.set_xlabel('h²min observado (um ponto por réplica)', color=SEC)
bx.set_title('Quanta herdabilidade seria preciso', loc='left', fontsize=11.5, pad=30)
for e in (ax, bx):
    [e.spines[k].set_visible(False) for k in ('top', 'right')]; [e.spines[k].set_color('#c8c8c8') for k in ('left', 'bottom')]; e.tick_params(colors=SEC); e.set_axisbelow(True)
ax.grid(axis='y', color='#e6e6e6', lw=.7); bx.grid(axis='x', color='#e6e6e6', lw=.7); ax.yaxis.set_major_formatter(lambda v, _: f'{v:.2f}'.replace('.', ','))
fig.tight_layout(w_pad=2.5); fig.savefig(png, metadata={'Software': None})
