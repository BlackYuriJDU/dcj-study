"""Segunda rota: ajusta a + genética livre às razões por classe de r2 (só r2 < 0,6; e com 0,6–0,8 como sensibilidade).
Uso: python -I pares_ajuste.py dados/pares_maf40.npz dados/pares_todos.npz resultados/pares_previsto.json resultados/pares.json"""
import json, sys, pathlib
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).parent))
import modelo as M

NGW = {'scjd': 17679, 'crohn': 40266, 'als': 80610, 'lbd': 6618, 'idade': 3767, 'duracao': 3773}; K = [0, 2, 3, 4, 5]; CLASSES = ['SNP sozinho', 'r2 0,2–0,4', 'r2 0,4–0,6', 'r2 0,6–0,8', 'r2 0,8–0,95']


def razao(d, alvo, cal=()):
    nm = list(d['nomes']); n = d['num'][:, nm.index(alvo)][:, K]; D = d['den'][:, K]; C = [d['num'][:, nm.index(c)][:, K] for c in cal]
    r = lambda t, dd, cs: t / dd / (np.mean([c / dd for c in cs], 0) if cs else 1.)
    J = r(n.sum(0) - n, D.sum(0) - D, [c.sum(0) - c for c in C]); J = J - J.mean(0); B = len(n)
    return r(n.sum(0), D.sum(0), [c.sum(0) for c in C]), (B - 1) / B * J.T @ J


if __name__ == '__main__':
    d, t = ({k: x[k] for k in x.files} for x in map(np.load, sys.argv[1:3])); S = json.load(open(sys.argv[3])); L = np.array(S['classes']); U, U1 = np.array(S['uniforme'])[:, None], np.array(S['1/l'])[:, None]; res = {'classes': CLASSES}
    for nome, x in (('maf40', d), ('todos', t)):
        res[nome] = {}
        for g in NGW:
            F, V = razao(x, g); res[nome][g] = dict(F=F.tolist(), ep=np.sqrt(np.diag(V)).tolist())
    for g, cal in (('scjd', ()), ('scjd', ('idade', 'duracao')), ('scjd', ('lbd',)), ('crohn', ('idade', 'duracao')), ('als', ('idade', 'duracao')), ('lbd', ('idade', 'duracao'))):
        F, V = razao(d, g, cal); o = res.setdefault('ajustes', {})[g + (' / ' + '+'.join(cal) if cal else '')] = dict(F=F.tolist(), ep=np.sqrt(np.diag(V)).tolist(), relativo=((F - 1) / (F[0] - 1)).tolist())
        for q in (3, 4):
            s = slice(0, q); f = NGW[g] / M.N_SCJD; r = M.perfil(F[s], V[s][:, s], L[s] * f, np.ones(12), larg=.6); p = lambda X, a=None: M.ajusta(F[s], V[s][:, s], X[s] * f, np.ones(1), a=a); Vi = np.linalg.inv(V[s][:, s]); a_ = Vi.sum(1) @ F[s] / Vi.sum()
            o[f'{q} classes'] = dict(a=r['a'], ic=r['ic'], h2=r['h2'], Q=r['Q'], Q_a1=r['Q_a1'], Q_so_inflacao=float((F[s] - a_) @ Vi @ (F[s] - a_)), Q_1l_a1=p(U1, 1.)[0], h2_1l_a1=float(p(U1, 1.)[2][0]), Q_unif_a1=p(U, 1.)[0])
        print(g, cal, np.round(F, 3), np.round(np.sqrt(np.diag(V)), 3), 'rel', np.round((F - 1) / (F[0] - 1), 2)); [print('   ', q, {k: np.round(v, 3).tolist() for k, v in o[f'{q} classes'].items()}) for q in (3, 4)]
    json.dump(res, open(sys.argv[4], 'w'), indent=1, ensure_ascii=False)
