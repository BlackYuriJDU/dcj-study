"""T2 e T3 (emenda 1): o que o LDSC devolve neste N quando a herdabilidade é conhecida.

População = haplótipos do painel 1000G, LD em blocos de 400 SNPs do HapMap3. Em cada bloco,
z = sqrt(N) R b + X' g / sqrt(n), com R = X'X/n: a média e a covariância exatas de um GWAS com N pessoas.
A regressão usa os LD scores PUBLICADOS, como no dado real.

Uso: python -I simula.py hm3.npz painel saida.json arquitetura h2 inflacao painel_pop replicas semente
"""
import json, pathlib, sys
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).parent))
import estima as E

POPS = {'EUR': None, 'sul': ('TSI', 'IBS'), 'FIN': ('FIN',)}


def efeitos(arq, l, maf, rng, R):
    n = len(l)
    if arq.startswith('esparsa'):
        b = rng.standard_normal((n, R), np.float32) * (rng.random((n, R), np.float32) < float(arq[7:]))
    else:
        b = rng.standard_normal((n, R), np.float32)
        if arq.startswith('gama'):                  # emenda 2: variância por SNP proporcional a l^-g
            b *= (np.maximum(l, 1) ** (-float(arq[4:]) / 2)).astype(np.float32)[:, None]
        if arq == 'ld_baixo':
            b *= np.sqrt((maf * (1 - maf)) ** .75 / np.maximum(l, 1)).astype(np.float32)[:, None]
    return b


def simula(d, G, j, col, arq, h2, infl, R, semente, tam=400):
    rng = np.random.default_rng(semente)
    ordem = np.lexsort((d['bp'][j], d['chr'][j]))
    sinal = np.empty((len(j), R), np.float32); ruido = np.empty_like(sinal); var = np.zeros(R)
    chr_o = d['chr'][j][ordem]
    lim = np.unique(np.r_[0, np.flatnonzero(np.diff(chr_o)) + 1, np.arange(0, len(j), tam), len(j)])
    for a, b in zip(lim[:-1], lim[1:]):
        i = ordem[a:b]
        X = np.asarray(G[i], np.float32)
        X = X if col is None else X[:, col]
        X -= X.mean(1, keepdims=True); dp = X.std(1, keepdims=True); mono = dp[:, 0] == 0; X /= np.where(dp == 0, 1, dp)
        n = X.shape[1]
        ef = efeitos(arq, d['l_eur'][j][i], d['maf'][j][i], rng, R); ef[mono] = 0
        g = X.T @ ef                                  # escore genético de cada pessoa neste bloco
        var += (g ** 2).mean(0); sinal[a:b] = X @ g / n
        e = X @ rng.standard_normal((n, R), np.float32) / np.sqrt(n)
        e[mono] = rng.standard_normal((mono.sum(), R)); ruido[a:b] = e
    z = sinal * (np.sqrt(E.N * h2 / np.where(var > 0, var, 1)))[None].astype(np.float32) + np.float32(np.sqrt(infl)) * ruido
    s = {k: d[k][j][ordem] for k in ('chr', 'bp', 'maf', 'l_eur')} | {'M_eur': d['M_eur'], 'l_ukb': d['l_ukb'][j][ordem], 'M_ukb': d['M_ukb']}
    m = E.fora(s, 'PRNP'); out = []
    for r in range(R):
        s['chi2'] = z[:, r].astype(float) ** 2
        a, c = E.estimador(s, 'E1', m)[0], E.estimador(s, 'E2', m)[0]
        out.append([a['h2'], a['ep'], a['a'], a['ep_a'], c['h2'], c['ep']])
    return np.array(out)


if __name__ == '__main__':
    hm3, painel, saida, arq, h2, infl, pop, R, sem = sys.argv[1:10]
    d = E.carrega(hm3); dg = json.loads(str(d['diag'])); d |= {k: dg[k] for k in ('M_eur', 'M_ukb')}
    G = np.load(painel + '.npy', mmap_mode='r'); m = np.load(painel + '_meta.npz')
    col = None if POPS[pop] is None else np.flatnonzero(np.isin(m['pop'], POPS[pop]))
    o = np.concatenate([simula(d, G, m['j'], col, arq, float(h2), float(infl), min(25, int(R) - k), [int(sem), k]) for k in range(0, int(R), 25)])
    json.dump(dict(arquitetura=arq, h2=float(h2), inflacao=float(infl), ld=pop, replicas=len(o), colunas=['E1_h2', 'E1_ep', 'E1_a', 'E1_ep_a', 'E2_h2', 'E2_ep'],
                   valores=np.round(o, 5).tolist()), open(saida, 'w'))
    cob = np.mean(np.abs(o[:, 0] - float(h2)) <= 1.96 * o[:, 1])
    print(f"{arq:13s} ld {pop:4s} h2 {h2} infl {infl}: E1 h2 {o[:,0].mean():.3f} (dp {o[:,0].std():.3f}, ep médio {o[:,1].mean():.3f}, cobertura {cob:.2f}) "
          f"a {o[:,2].mean():.4f} (dp {o[:,2].std():.4f}, máx {o[:,2].max():.4f}); E2 h2 {o[:,4].mean():.3f}; extremos {int(((o[:,0]<=.0415)&(o[:,2]>=1.0617)).sum())}/{len(o)}")
