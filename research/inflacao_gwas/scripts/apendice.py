"""Confere as conclusões contra o apêndice de Jones 2020 (posterior aos dados): arrays, composição, escala do h² publicado e QQ.

Uso: python -I scripts/apendice.py dados resultados/loci.json ../teto_herdabilidade/resultados/h2.json resultados/apendice.json
"""
import json, math, pathlib, sys
from statistics import NormalDist
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).parent))
import testa as T

GRUPO = {'Italy': 'TSI', 'Spain': 'IBS'}                              # o resto entra como noroeste
SUL_AMPLO = GRUPO | {'France': 'IBS', 'Switzerland': 'TSI'}           # extremo oposto: França e Suíça contadas como sul
_N = NormalDist()


def composicao(n, mapa):
    """frações (NW, FIN, TSI, IBS) a partir de amostras por país"""
    t = sum(n.values()); f = lambda g: sum(v for p, v in n.items() if mapa.get(p, 'NW') == g) / t
    return tuple(f(g) for g in ('NW', 'FIN', 'TSI', 'IBS'))


def fator_liab(K, P):
    """h² de suscetibilidade = fator × h² observada (Lee 2011)"""
    z = _N.pdf(_N.inv_cdf(1 - K)); return (K * (1 - K)) ** 2 / (z ** 2 * P * (1 - P))


def esperado(k, n):
    return -math.log10(k / n)


def main(D, loci, h2, saida):
    J = json.load(open(f'{D}/jones2020_apendice.json', encoding='utf-8')); t = J['tabela_s1_descoberta']; cs = t['casos']; ct = {}
    for c in t['controles']:
        ct[c['pais']] = ct.get(c['pais'], 0) + c['n']
    nc, n0 = sum(cs.values()), sum(ct.values()); mesmo = sum(c['n'] for c in t['controles'] if c['array'] == t['array_dos_casos'])
    r = dict(casos=nc, controles=n0, controles_no_array_dos_casos=mesmo, fracao_no_array_dos_casos=mesmo / n0,
             casos_sem_controle_do_pais=sum(v for p, v in cs.items() if p not in ct), reino_unido=dict(casos=cs['UK'] / nc, controles=ct['UK'] / n0))
    todos = {p: cs.get(p, 0) + ct.get(p, 0) for p in cs}
    B, S = dict(np.load(f'{D}/base.npz')), dict(np.load(f'{D}/somas_scjd.npz')); r['composicao'] = {}
    for nome, mapa in (('país = grupo', GRUPO), ('França e Suíça como sul', SUL_AMPLO)):
        m = composicao(todos, mapa); s, mcl, _ = T.dados(B, S, mistura=m); q = T.testa(s, 17679., mcl, jack=False)
        r['composicao'][nome] = dict(mistura=m, **{k: q[k] for k in ('h2min', 'c_so_c', 'theta', 'chi2_livre', 'ganho_genetica', 'veredito')}); print(nome, r['composicao'][nome])
    E = json.load(open(h2))['estimadores']; u = J['sumher']; f = fator_liab(u['prevalencia'], u['proporcao_de_casos']); r['escala'] = dict(fator=f)
    for nome, pub, e in (('LDAK', u['h2_ldak'], E['E4_genoma']), ('GCTA', u['h2_gcta'], E['E2_genoma'])):
        obs = pub / f; r['escala'][nome] = dict(publicado=pub, nosso_observado=e['h2'], observado_se_publicado_fosse_suscetibilidade=obs,
                                                chi2_medio_exigido=1 + (e['chi2_medio'] - 1) * obs / e['h2'], chi2_medio_do_arquivo=e['chi2_medio'])
    v = json.load(open(loci))['variantes']; n = 6314492
    r['qq'] = dict(arquivo={'observado 5': esperado(v['p<1e-5'][0], n), 'observado 3': esperado(v['p<1e-3'][0], n)},
                   se_lambda_1_026={'observado 3': -math.log10(2 * _N.cdf(_N.inv_cdf(5e-4) / math.sqrt(1.026)))})
    json.dump(r, open(saida, 'w', encoding='utf-8'), indent=1, ensure_ascii=False); print({k: r[k] for k in r if k != 'composicao'})


if __name__ == '__main__':
    main(*sys.argv[1:5])
