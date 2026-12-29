"""Controle positivo e negativo com dado real: nas direções de autovalor baixo, quanto sobra de cada GWAS? Crohn tem muita genética; se ela não aparece ali, o excesso da sCJD ali não é genética comum.
Exploratório (visto depois de P1). Uso: python -I baixas.py dados/totais.json resultados/baixas.json nome=p1_blocos.npz ..."""
import json, sys, pathlib
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).parent))
import modelo as M

OUTROS = ['idade', 'duracao', 'crohn', 'als', 'lbd']


def h2_por_classe(d, tot, nf, exc):
    """h2 observada que cada classe de SNP causal precisaria ter, sozinha, para gerar `exc` nessas direções, e o excesso que isso daria na faixa mais alta (>16)."""
    k = np.isfinite(d['num'][:, :, 0]).all(1); S, D = d['S'][k].sum(0), d['den'][k].sum(0); T = np.array(tot['classes']); x = M.N_SCJD * S[:nf].sum(0) / D[:nf].sum() / T; y = M.N_SCJD * S[-1] / D[-1] / T
    return {n: [float(exc / a) if a > 0 else None, float(exc / a * b) if a > 0 else None] for n, a, b in zip(M.CLASSES + ['1/l'], x, y)}


def conta(d, nf):
    """F agregado nas nf faixas de autovalor mais baixas, por GWAS, e a diferença da sCJD para cada controle (jackknife pareado)."""
    nm = list(d['nomes']); k = np.isfinite(d['num'][:, :, 0]).all(1); n = d['num'][k][:, :, :nf].sum(2); D = d['den'][k][:, :nf].sum(1); B = len(n); J = (n.sum(0) - n) / (D.sum() - D)[:, None]; F = n.sum(0) / D.sum(); J = J - J.mean(0)
    ep = lambda v: float(np.sqrt((B - 1) / B * (v ** 2).sum())); s = nm.index('scjd'); o = {'blocos': B, 'F': {g: [float(F[i]), ep(J[:, i])] for i, g in enumerate(nm)}, 'diferenca': {}}
    for g in OUTROS:
        i = nm.index(g); o['diferenca'][g] = [float(F[s] - F[i]), ep(J[:, s] - J[:, i])]
    i = [nm.index(g) for g in OUTROS]; o['diferenca_media'] = [float(F[s] - F[i].mean()), ep(J[:, s] - J[:, i].mean(1))]; o['dp_entre_controles'] = float(F[i].std(ddof=1)); return o


if __name__ == '__main__':
    r = {}; tot = json.load(open(sys.argv[1]))
    for a in sys.argv[3:]:
        n, p = a.split('='); d = np.load(p); d = {k: d[k] for k in d.files}; r[n] = {}
        for nome, nf in (('0,3–0,5', 1), ('0,3–0,8', 2), ('0,3–1,2', 3)):
            r[n][nome] = o = conta(d, nf); o['h2_necessaria'] = h2_por_classe(d, tot, nf, o['diferenca_media'][0]); print(n, nome, {g: np.round(v, 3).tolist() for g, v in o['F'].items()}, 'dif média', np.round(o['diferenca_media'], 3), 'dp controles', round(o['dp_entre_controles'], 4)); print('   h2obs', {a: np.round(b, 2).tolist() for a, b in o['h2_necessaria'].items() if b[0]})
    json.dump(r, open(sys.argv[2], 'w'), indent=1, ensure_ascii=False)
