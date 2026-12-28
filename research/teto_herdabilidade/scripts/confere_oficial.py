"""Compara ldsc_min com o pacote oficial `ldsc` (PyPI 2.0.1), nos mesmos SNPs.
Uso: python -I confere_oficial.py hm3.npz <pasta com o wheel aberto> resultados/oficial.json"""
import json, pathlib, sys
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).parent)); sys.path.insert(0, sys.argv[2])
import estima as E
import ldscore.regressions as reg
d = E.carrega(sys.argv[1]); dg = json.loads(str(d['diag'])); d |= {k: dg[k] for k in ('M_eur', 'M_ukb')}
out = {}
for nome, ex in (('genoma', ()), ('sem_PRNP', ('PRNP',))):
    for q in ('E1', 'E2', 'E3'):
        m = E.fora(d, *ex) & (d['maf'] >= .01) & (d['chi2'] <= 80)
        l, M = (d['l_ukb'], d['M_ukb']) if q == 'E3' else (d['l_eur'], d['M_eur'])
        m &= np.isfinite(l); c = lambda v: np.asarray(v, float).reshape(-1, 1)
        h = reg.Hsq(c(d['chi2'][m]), c(l[m]), c(d['l_eur'][m]), c(np.full(m.sum(), E.N)), np.array([[float(M)]]), n_blocks=200,
                    intercept=1 if q == 'E2' else None, twostep=None if q == 'E2' else 30)
        meu = E.estimador(d, q, E.fora(d, *ex))[0]
        out[f'{q}_{nome}'] = dict(oficial_h2=float(h.tot), oficial_ep=float(h.tot_se), oficial_a=float(h.intercept), meu_h2=meu['h2'], meu_ep=meu['ep'], meu_a=meu['a'])
        print(f'{q}_{nome}', out[f'{q}_{nome}'])
json.dump(out, open(sys.argv[3], 'w'), indent=1)
