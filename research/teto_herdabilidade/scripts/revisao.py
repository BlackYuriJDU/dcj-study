"""Emenda 3: condições do veredito D2, o h2 de 0,18 publicado, incerteza dos 80% e a curva do teto na escala de suscetibilidade.

Uso: python -I revisao.py resultados/h2.json resultados/teto.json dados/blocos.json ../teto_prevencao/resultados/teto.json ../onda2_prnp/dados/sombra_resumo.json resultados/revisao.json
"""
import itertools, json, pathlib, sys
import numpy as np
from scipy.optimize import brentq
from scipy.stats import norm
sys.path.insert(0, str(pathlib.Path(__file__).parent))
import ldsc_min as L, teto as T

LDSC_HUMMERICH = .18                               # tabela S6, 10.1371/journal.pone.0304528
K = 1 / 7000


def condicoes(cen, f, r):
    """Participantes por estimador, duração, estrato e efeito."""
    o = []
    for c, anos, q, hr in itertools.product(('E1 central', 'E1 sup95', 'E4 central', 'E4 sup95'), (5, 10), (.01, .001), (.5, .7)):
        n = T.tp.ensaio(T.topo(cen[c]['s2'], f, r, q), T.INC65, anos=anos, hr=hr)['n_participantes']
        o.append(dict(cenario=c, anos=anos, topo=q, hr=hr, participantes=n, genotipar=n / q))
    return o


def intercepto_para(h2, b, escala_n=1.0):
    """Intercepto fixo que daria `h2`, pelas somas por bloco de E1 (aproximação linear do passo 2). escala_n = N usado / N total."""
    e = L.h2_dos_blocos(b)
    a = e['a'] + (e['h2'] / escala_n - h2) * escala_n * b['N'] / (b['M'] * b['c'])
    return dict(h2_livre=e['h2'] / escala_n, ep=e['ep'] / escala_n, intercepto=a, eps_do_estimado=(e['a'] - a) / e['ep_a'],
                h2_acima_do_livre_em_ep=(h2 - e['h2'] / escala_n) / (e['ep'] / escala_n))


def r2_loci(pub, loci, K):
    """Variância da suscetibilidade explicada por genótipos discretos: v = V0/(1+V0), V0 = Var(probit da penetrância)."""
    c = pub['codon129']
    comps = [list(zip(c['freq_129_MM_MV_VV'], np.log([c['rMM_vs_MV'], 1.0, c['rVV_vs_MV']])))]
    for g in loci:
        b, p = abs(pub['loci_gwas'][g]['beta']), pub['loci_gwas'][g]['eaf']
        comps.append([((1 - p) ** 2, 0.0), (2 * p * (1 - p), b), (p * p, 2 * b)])
    f, x = np.array([(np.prod([a[0] for a in k]), sum(a[1] for a in k)) for k in itertools.product(*comps)]).T
    f = f / f.sum(); rr = np.exp(x); rr /= (f * rr).sum(); z = norm.ppf(rr * K); v = (f * z * z).sum() - (f * z).sum() ** 2
    return float(v / (1 + v))


if __name__ == '__main__':
    H, TE, BL, PUB, SOM = (json.load(open(p, encoding='utf-8')) for p in sys.argv[1:6])
    f, r = T.comp129(SOM); e1 = H['estimadores']['E1_genoma']; b = BL['E1_genoma']; P = H['P']; exc = e1['chi2_medio'] - 1
    part = lambda R2, anos=5: T.tp.ensaio(T.topo_liab(R2, K, .01), T.INC65, anos=anos)['n_participantes']
    out = dict(
        condicoes=condicoes(TE['cenarios'], f, r),
        ldsc_018={'N total': intercepto_para(LDSC_HUMMERICH, b), 'N efetivo 4NP(1-P)': intercepto_para(LDSC_HUMMERICH, b, 4 * P * (1 - P))},
        fracao_intercepto=dict(valor=(e1['a'] - 1) / exc, ic95=[(e1['a'] - 1 + s * 1.96 * e1['ep_a']) / exc for s in (-1, 1)]),
        suscetibilidade=dict(
            loci3=r2_loci(PUB, ('STX6', 'GAL3ST1'), K), so129=r2_loci(PUB, (), K),
            publicado={str(h): {f'1/{round(1/k)}': T.liab(h, P, k) for k in (1/5000, 1/7000, 1/10000)} for h in (.18, .24, .26)},
            curva=[dict(R2=v, rr1=T.topo_liab(v, K, .01), participantes=part(v)) for v in (.02, .05, .1, .2, .3, .5)],
            R2_para_100_mil={str(a): brentq(lambda v: part(v, a) - T.CORTE, .01, .95) for a in (5, 10)}))
    json.dump(out, open(sys.argv[6], 'w', encoding='utf-8'), indent=1, ensure_ascii=False)
    for c in out['condicoes']: print(f"{c['cenario']:11s} {c['anos']:2d} anos topo {c['topo']:g} HR {c['hr']} N {c['participantes']:>10,.0f} genotipar {c['genotipar']:>13,.0f}")
    print(json.dumps({k: v for k, v in out.items() if k != 'condicoes'}, indent=1, ensure_ascii=False))
