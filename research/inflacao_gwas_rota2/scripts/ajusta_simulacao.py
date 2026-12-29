"""Aplica o ajuste do P1 às réplicas simuladas e resume a validação exigida pelo PLANO.
Uso: python -I ajusta_simulacao.py <pasta c*.npz> <pasta s*.npz> <saida.json> [n réplicas]"""
import glob, json, sys, pathlib
import numpy as np
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0, str(pathlib.Path(__file__).parent))
import modelo as M, simula_direcoes as SD

GL = 489 - 5


def carrega(bl, sim):
    num, den, S, tam = [], [], [], []
    for c in range(1, 23):
        s = np.load(f'{sim}/s{c}.npz'); d = np.load(f'{bl}/c{c}.npz'); b = M.faixa(d['lam']); ok = b >= 0; num.append(s['num']); den.append(s['den']); tam.append(d['tam'])
        for k, ib in enumerate(s['bloco']):
            m = (d['bloco'] == ib) & ok; il = 1 / d['lam'][m]
            # na simulação a população é o próprio painel: cov^2 sem a correção de amostra
            bruto = (d['S'][m] * (GL + 1) + d['C'][m][:, None] * d['tam'][k][None]) / GL
            S.append(np.stack([np.bincount(b[m], bruto[:, x] * il, 8) for x in range(bruto.shape[1])], 1))
    return np.concatenate(num), np.concatenate(den), np.array(S), np.concatenate(tam)


def um(a):
    num, den, X = a; F, V = M.momentos(num, den); r = M.perfil(F, V, X[:, :12], np.ones(12)); r1 = M.ajusta(F, V, X[:, :1] * 0 + X[:, 13:14], np.ones(1))
    return [r['a'], *r['ic'], r['Q'], r['h2'], r['Q_a1'], r1[0], *F]


if __name__ == '__main__':
    bl, sim, saida = sys.argv[1:4]; num, den, S, tam = carrega(bl, sim); R = min(int(sys.argv[4]) if len(sys.argv) > 4 else 100, num.shape[-1])
    D = den.sum(0); Mt = tam.sum(0); X = M.N_SCJD * S.sum(0) / D[:, None] / Mt[None]
    X = np.c_[X, M.N_SCJD * S[:, :, :12].sum(2).sum(0) / D / Mt[:12].sum()]          # coluna 13: arquitetura uniforme
    res = {}
    with ProcessPoolExecutor(4) as ex:
        for i, nome in enumerate(SD.CEN):
            v = np.array(list(ex.map(um, [(num[:, i, :, r].astype(float), den, X) for r in range(R)], chunksize=5))); a, lo, hi = v[:, 0], v[:, 1], v[:, 2]
            real = SD.CEN[nome][2]
            res[nome] = dict(a_verdadeiro=real, h2=SD.CEN[nome][1], a_medio=float(a.mean()), a_dp=float(a.std()), exclui_1=float(np.mean((lo > 1) | (hi < 1))), exclui_1_acima=float(np.mean(lo > 1)),
                             cobertura=float(np.mean((lo <= real) & (hi >= real))), F=v[:, 7:].mean(0).round(4).tolist(), h2_medio=float(v[:, 4].mean()), ic_medio=[float(lo.mean()), float(hi.mean())], replicas=R)
            print(f"{nome:32s} a {a.mean():.4f} dp {a.std():.4f} IC médio [{lo.mean():.3f}; {hi.mean():.3f}] exclui 1: {res[nome]['exclui_1']:.2f} cobertura {res[nome]['cobertura']:.2f} h2 {v[:,4].mean():.2f} F", np.round(v[:, 7:].mean(0), 3), flush=True)
    json.dump(res, open(saida, 'w'), indent=1, ensure_ascii=False)
