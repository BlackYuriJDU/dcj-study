"""Estimadores E1 a E4 do PLANO, sensibilidades e controle por embaralhamento.

Uso: python -I estima.py hm3.npz resultados/h2.json dados/blocos.json
"""
import json, pathlib, sys
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).parent))
import ldsc_min as L

CASOS, CONTROLES = 4110, 13569
N = CASOS + CONTROLES
P129 = 4680251                                     # rs1799990, GRCh37
JAN = {'PRNP': (20, P129 - 1_000_000, P129 + 1_000_000),
       'STX6': (1, 180961245 - 1_000_000, 180961245 + 1_000_000),
       'GAL3ST1': (22, 30950360 - 1_000_000, 30950360 + 1_000_000),
       'MHC': (6, 25_000_000, 35_000_000)}
H2_LDAK = 675003.6667                              # soma de Base sobre o genoma, última linha do arquivo de taggings


def carrega(p):
    d = np.load(p)
    return {k: d[k] for k in d.files}


def fora(d, *nomes):
    m = np.ones(len(d['bp']), bool)
    for n in nomes:
        c, a, b = JAN[n]
        m &= ~((d['chr'] == c) & (d['bp'] >= a) & (d['bp'] <= b))
    return m


def estimador(d, qual, m, maf=.01, xmax=80., nb=200, chi2=None):
    m = m & (d['maf'] >= maf) & (d['chi2'] <= xmax)
    if qual in ('E1', 'E2'):
        l, lw, M = d['l_eur'], d['l_eur'], float(d['M_eur'])
    elif qual == 'E3':
        l, lw, M = d['l_ukb'], d['l_eur'], float(d['M_ukb'])
    else:
        l, lw, M = d['ldak_base'], d['ldak_tag'], H2_LDAK
    m = m & np.isfinite(l) & np.isfinite(lw)
    x = d['chi2'] if chi2 is None else chi2
    b = L.blocos(x[m], l[m], lw[m], N, M, intercepto=None if qual in ('E1', 'E3', 'E4livre') else 1.0, nb=nb)
    r = L.h2_dos_blocos(b)
    return r | dict(n_snps=int(m.sum()), chi2_medio=float(x[m].mean()), l_medio=float(l[m].mean()), M=M), b


if __name__ == '__main__':
    d = carrega(sys.argv[1]); diag = json.loads(str(d['diag'])); d |= {k: diag[k] for k in ('M_eur', 'M_ukb')}
    tudo, sem = fora(d), fora(d, 'PRNP')
    res = dict(diag=diag, N=N, P=CASOS / N, estimadores={}, sensibilidade={}); bl = {}
    for q in ('E1', 'E2', 'E3', 'E4'):
        for nome, m in (('genoma', tudo), ('sem_PRNP', sem)):
            r, b = estimador(d, q, m)
            res['estimadores'][f'{q}_{nome}'] = r
            bl[f'{q}_{nome}'] = {k: (np.round(v, 12).tolist() if isinstance(v, np.ndarray) else v) for k, v in b.items()}
    s = res['sensibilidade']
    s['E1 sem os 3 loci'] = estimador(d, 'E1', fora(d, 'PRNP', 'STX6', 'GAL3ST1'))[0]
    s['E1 sem PRNP e MHC'] = estimador(d, 'E1', fora(d, 'PRNP', 'MHC'))[0]
    s['E1 sem PRNP, MAF 5%'] = estimador(d, 'E1', sem, maf=.05)[0]
    s['E1 sem PRNP, chi2 até 30'] = estimador(d, 'E1', sem, xmax=30.)[0]
    s['E1 sem PRNP, 100 blocos'] = estimador(d, 'E1', sem, nb=100)[0]
    s['E1 sem PRNP, 400 blocos'] = estimador(d, 'E1', sem, nb=400)[0]
    s['E4 sem PRNP, intercepto livre'] = estimador(d, 'E4livre', sem)[0]
    rng = np.random.default_rng(20261228)
    emb = [estimador(d, 'E1', sem & (d['chi2'] <= 80), chi2=np.where(sem, 0, 0) + rng.permutation(d['chi2']))[0] for _ in range(20)]
    res['embaralhado'] = dict(h2=[e['h2'] for e in emb], z=[e['h2'] / e['ep'] for e in emb], a=[e['a'] for e in emb])
    json.dump(res, open(sys.argv[2], 'w'), indent=1, ensure_ascii=False)
    json.dump(bl, open(sys.argv[3], 'w'))
    for k, r in {**res['estimadores'], **s}.items():
        print(f"{k:34s} h2 {r['h2']:.4f} (ep {r['ep']:.4f}) a {r['a']:.4f} ({r['ep_a'] or 0:.4f}) n {r['n_snps']} chi2 {r['chi2_medio']:.4f}")
    print('embaralhado: h2 médio %.4f, máx |z| %.2f, a médio %.4f' % (np.mean(res['embaralhado']['h2']), np.abs(res['embaralhado']['z']).max(), np.mean(res['embaralhado']['a'])))
