"""Do h2 observado ao teto de previsão: RR do topo, AUC, ensaio de prevenção e GWAS necessário.

O risco é o genótipo do códon 129 (modelo sombra) vezes um escore log-normal de variância s2, o escore PERFEITO
dos demais SNPs comuns. s2 = h2obs * N / n_ef, com n_ef = N P(1-P) medido nos erros-padrão do arquivo.

Uso: python -I teto.py resultados/h2.json ../onda2_prnp/dados/sombra_resumo.json resultados/teto.json
"""
import importlib.util, json, pathlib, sys
import numpy as np
from scipy.optimize import brentq
from scipy.stats import norm

R = pathlib.Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location('tp', R / 'teto_prevencao/scripts/teto_genetico.py')
tp = importlib.util.module_from_spec(_s); _s.loader.exec_module(tp)
INC65 = 5.9e-6 * 0.85                              # igual a teto_prevencao
CORTE = 100_000                                    # PLANO, D2


def comp129(s):
    f = np.array(s['freq_129_MM_MV_VV']); r = np.array([s['rMM_vs_MV'], 1.0, s['rVV_vs_MV']])
    return f / f.sum(), r / (f * r).sum()


def topo(s2, f, r, q):
    """RR médio na fração q de maior risco; log do risco = log r_g + Normal(-s2/2, s2)."""
    if s2 <= 0:
        fr = np.argsort(-r); return tp.topo(f[fr], r[fr], q)['rr_medio']
    sd = np.sqrt(s2); m = np.log(r) - s2 / 2
    t = brentq(lambda t: (f * norm.sf((t - m) / sd)).sum() - q, -60, 60)
    return float((f * r * norm.sf((t - m - s2) / sd)).sum() / q)


def auc(s2, f, r):
    sd = np.sqrt(max(s2, 1e-12)); m = np.log(r); w = f * r
    return float((w[:, None] * f[None] * norm.cdf((m[:, None] - m[None] + s2) / (sd * np.sqrt(2)))).sum())


def cenario(s2, f, r):
    s2 = max(s2, 0.0); o = dict(s2=s2, auc=auc(s2, f, r), topos={})
    for q in (.001, .01, .05, .10):
        rr = topo(s2, f, r, q); n = tp.ensaio(rr, INC65)['n_participantes']
        o['topos'][f'{q:g}'] = dict(rr=rr, fracao_casos=rr * q, participantes=n, a_genotipar=n / q)
    return o


def liab(h2obs, P, K):
    """Lee 2011: h2 na escala de suscetibilidade."""
    return h2obs * (K * (1 - K) / norm.pdf(norm.isf(K))) ** 2 / (P * (1 - P))


def topo_liab(h2l, K, q):
    """RR médio do topo no modelo de limiar, sem o códon 129 (integração numérica)."""
    u = np.linspace(norm.isf(q), 9, 20001); g = u * np.sqrt(h2l)
    y = norm.pdf(u) * norm.sf((norm.isf(K) - g) / np.sqrt(1 - h2l))
    return float(((y[1:] + y[:-1]) / 2 * np.diff(u)).sum() / q / K)


if __name__ == '__main__':
    H = json.load(open(sys.argv[1])); f, r = comp129(json.load(open(sys.argv[2]))); N, P = H['N'], H['P']
    nef = H['diag']['nef_mediana']; k = N / nef
    out = dict(N=N, P=P, n_ef=nef, n_ef_teorico=N * P * (1 - P), fator=k, so_129=cenario(0, f, r), cenarios={}, suscetibilidade={}, gwas={})
    for e in ('E1', 'E2', 'E3', 'E4'):
        x = H['estimadores'][f'{e}_sem_PRNP']
        for nome, h in (('central', x['h2']), ('sup95', x['h2'] + 1.96 * x['ep'])):
            out['cenarios'][f'{e} {nome}'] = dict(h2obs=h) | cenario(h * k, f, r)
            out['suscetibilidade'][f'{e} {nome}'] = {f'1/{round(1/K)}': dict(h2l=liab(h, P, K), rr1=topo_liab(liab(h, P, K), K, .01)) for K in (1/5000, 1/7000, 1/10000)}
    fav = max((c for c in out['cenarios'] if 'sup95' in c), key=lambda c: out['cenarios'][c]['s2'])
    n_fav, n_cen = (out['cenarios'][c]['topos']['0.01']['participantes'] for c in (fav, 'E1 central'))
    z1 = H['estimadores']['E1_genoma']['h2'] / H['estimadores']['E1_genoma']['ep']
    out['D2'] = dict(mais_favoravel=fav, participantes_mais_favoravel=n_fav, participantes_E1_central=n_cen, z_E1=z1,
                     veredito='inviável mesmo com genética perfeita' if n_fav > CORTE else 'viável em princípio' if n_cen < CORTE and z1 >= 2 else 'indeterminado')
    # Estresse (emenda 2, posterior): se toda a inflação for herdabilidade em LD baixo (g = 1), h2 verdadeiro = 0,3737 reproduz E2;
    # sup95 herda o erro relativo de E2. E o h2 que faria o ensaio caber no corte.
    e2 = H['estimadores']['E2_sem_PRNP']; hs = .3737 * (1 + 1.96 * e2['ep'] / e2['h2'])
    out['estresse'] = {'LD baixo g=1, central': dict(h2obs=.3737) | cenario(.3737 * k, f, r), 'LD baixo g=1, sup95': dict(h2obs=hs) | cenario(hs * k, f, r)}
    out['h2obs_que_vira_D2'] = brentq(lambda h: tp.ensaio(topo(h * k, f, r, .01), INC65)['n_participantes'] - CORTE, .05, 2)
    out['D1'] = dict(h2obs_se_026_fosse_suscetibilidade=.26 / liab(1, P, 1/7000), chi2_medio_previsto=1 + N * (.26 / liab(1, P, 1/7000)) * H['estimadores']['E1_genoma']['l_medio'] / H['estimadores']['E1_genoma']['M'],
                     chi2_medio_observado=H['estimadores']['E1_genoma']['chi2_medio'], publicado_em_suscetibilidade={f'1/{round(1/K)}': liab(.26, P, K) for K in (1/5000, 1/7000, 1/10000)})
    # GWAS com controles ilimitados: n* = casos. Fração capturada = 1/(1 + Me/(n* s2))
    for c in ('E1 sup95', 'E4 central', fav):
        s2 = out['cenarios'][c]['s2']; out['gwas'][c] = {}
        for Me in (30_000, 60_000, 100_000):
            g = {}
            for casos in (4110, 10_000, 20_000, 50_000, 100_000):
                n_ = nef if casos == 4110 else casos
                fr = 1 / (1 + Me / (n_ * s2)); g[str(casos)] = dict(fracao=fr, rr1=topo(fr * s2, f, r, .01), participantes=tp.ensaio(topo(fr * s2, f, r, .01), INC65)['n_participantes'])
            out['gwas'][c][str(Me)] = dict(casos_para_metade=Me / s2, por_casos=g)
    json.dump(out, open(sys.argv[3], 'w'), indent=1, ensure_ascii=False)
    print('só 129', out['so_129']['auc'], out['so_129']['topos']['0.01'])
    for c, v in out['cenarios'].items():
        t = v['topos']; print(f"{c:11s} h2 {v['h2obs']:.3f} s2 {v['s2']:.2f} AUC {v['auc']:.2f} RR1% {t['0.01']['rr']:.2f} N {t['0.01']['participantes']:,.0f} | RR0,1% {t['0.001']['rr']:.1f} N {t['0.001']['participantes']:,.0f} genotipar {t['0.001']['a_genotipar']:,.0f} | h2l {out['suscetibilidade'][c]['1/7000']['h2l']:.3f} rr1 {out['suscetibilidade'][c]['1/7000']['rr1']:.1f}")
    for c, v in out['estresse'].items(): print(c, round(v['h2obs'], 3), 's2', round(v['s2'], 2), 'RR1%', round(v['topos']['0.01']['rr'], 1), 'N', round(v['topos']['0.01']['participantes']))
    print('h2obs que vira D2', out['h2obs_que_vira_D2'])
    print(out['D1']); print(out['D2'])
    for c, v in out['gwas'].items():
        print(c, {m: round(x['casos_para_metade']) for m, x in v.items()}, {n: (round(x['fracao'], 2), round(x['rr1'], 2), round(x['participantes'])) for n, x in v['60000']['por_casos'].items()})
