"""Da fonte até a base espectral. Todas as etapas leem e escrevem na pasta de trabalho D; precisa de h5py e pandas.

Entradas em D (origem e SHA-256 em dados/sha256_entradas.txt):
  ukbld/ldblk_ukbb_eur/   LD do UK Biobank por bloco (PRS-CS)      kg/euro_only_qc/, kg/painel.txt   1000 Genomas, 503 europeus
  gw/{crohn,als,lbd}.gz   GWAS de controle                         nb/*.gz                           GWAS do UK Biobank (Neale, rodada 2)
  arr/*.gz                listas de SNPs de quatro arrays (UCSC)

Uso: python -I prepara.py D ld | scjd GWAS.tsv.gz | controles | composicao | subconjuntos | base {todos,comum,tipado} [cromossomos...]
"""
import os
for _k in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ.setdefault(_k, '1')
import sys
from functools import partial
from multiprocessing import Pool
import numpy as np, pandas as pd

TAB = np.array([[2, -1, 1, 0][(b >> (2 * k)) & 3] for b in range(256) for k in range(4)], np.int8).reshape(256, 4)   # cópias do alelo 1
COMP = str.maketrans('ACGT', 'TGCA')
FAIXAS = [.02, .05, .1, .2, .35, .6, 1, 2, 4, 8, 16]
CLASSES_LD, CLASSES_MAF = [5, 12, 25, 50, 100, 200], [.05, .2]         # 7 x 3 classes de variantes causais
MISTURA = dict(NW=.72, FIN=.03, TSI=.16, IBS=.09)


def populacoes(D):
    p = np.load(f'{D}/pop.npy').astype(str)
    return {'NW': np.isin(p, ['GBR', 'CEU']), 'FIN': p == 'FIN', 'TSI': p == 'TSI', 'IBS': p == 'IBS', 'GBR': p == 'GBR'}


def info(D):
    return pd.read_csv(f'{D}/ukbld/ldblk_ukbb_eur/snpinfo_ukbb_hm3', sep='\t')


def bed(D, c):
    return np.memmap(f'{D}/kg/euro_only_qc/chr{c}.bed', np.uint8, 'r', offset=3).reshape(-1, 126)


def sentido(e, o, a1, a2):
    """+1 se o alelo e é o a1, -1 se é o a2 (também na outra fita), 0 se não casa."""
    e, o = e.str.upper(), o.str.upper(); ce, co = e.str.translate(COMP), o.str.translate(COMP)
    return np.where((e == a1) & (o == a2) | (ce == a1) & (co == a2), 1, np.where((e == a2) & (o == a1) | (ce == a2) & (co == a1), -1, 0))


def ld(D, c):
    """interseção do LD do UKB com o 1000G, por bloco, com os genótipos orientados para o mesmo alelo"""
    import h5py
    i = info(D); i = i[i.CHR == c].set_index('SNP')
    bim = pd.read_csv(f'{D}/kg/euro_only_qc/chr{c}.bim', sep='\t', header=None, names=['chr', 'snp', 'cm', 'bp', 'a1', 'a2'])
    bim = bim[~bim.snp.duplicated(keep=False)]; linha = pd.Series(bim.index, bim.snp); B = bed(D, c); f = h5py.File(f'{D}/ukbld/ldblk_ukbb_eur/ldblk_ukbb_chr{c}.hdf5'); o = []
    for k in range(1, len(f) + 1):
        b = f[f'blk_{k}']; s = np.array([x.decode() for x in np.atleast_1d(b['snplist'][()])]) if b['snplist'].shape[0] else np.array([])
        if not len(s):
            continue
        m = i.reindex(s); ok = (linha.index.get_indexer(s) >= 0) & (m.MAF >= .01).to_numpy()
        if not ok.any():
            continue
        kb = bim.loc[linha.reindex(s[ok]).astype(int)]; sg = sentido(kb.a1.reset_index(drop=True), kb.a2.reset_index(drop=True), m.A1[ok].reset_index(drop=True), m.A2[ok].reset_index(drop=True))
        ix = np.flatnonzero(ok)[sg != 0]; G = TAB[B[kb.index.to_numpy()]].reshape(len(kb), -1)[:, :503][sg != 0]
        G = np.where(sg[sg != 0][:, None] == -1, 2 - G, G).astype(np.int8)
        o.append(dict(snp=s[ix], R=b['ldblk'][()][np.ix_(ix, ix)].astype(np.float32), G=G, bp=i.BP.reindex(s[ix]).to_numpy()))
    os.makedirs(f'{D}/bl', exist_ok=True); np.save(f'{D}/bl/{c}.npy', np.array(o, dtype=object), allow_pickle=True); return c, len(o)


def frequencias(D):
    fam = pd.read_csv(f'{D}/kg/euro_only_qc/chr1.fam', sep=r'\s+', header=None)[1]
    p = pd.read_csv(f'{D}/kg/painel.txt', sep=r'\s+').set_index('sample')['pop'].reindex(fam).to_numpy(str); np.save(f'{D}/pop.npy', p); g = populacoes(D); F, S = [], []
    for c in range(1, 23):
        for b in np.load(f'{D}/bl/{c}.npy', allow_pickle=True):
            F.append(np.stack([b['G'][:, g[q]].mean(1) / 2 for q in MISTURA], 1)); S.append(b['snp'])
    F = pd.DataFrame(np.concatenate(F), index=np.concatenate(S), columns=list(MISTURA)); F.to_pickle(f'{D}/freq.pkl'); return F


def scjd(D, gwas):
    m = info(D).merge(pd.read_csv(gwas, sep='\t'), left_on=['CHR', 'BP'], right_on=['chromosome', 'base_pair_location']); s = sentido(m.effect_allele, m.other_allele, m.A1, m.A2)
    m['z'] = s * m.beta / m.standard_error; m = m[s != 0].drop_duplicates('SNP').reset_index(drop=True)
    # a coluna de frequência do arquivo é a do alelo MENOR (ver CORRECOES.md): o alelo sai da frequência do 1000G
    e = m.effect_allele_frequency.to_numpy(); F = frequencias(D).mean(axis=1).reindex(m.SNP).to_numpy(); m['f1'] = np.where(np.isfinite(F), np.where(np.abs(e - F) <= np.abs(1 - e - F), e, 1 - e), np.nan)
    m[['SNP', 'CHR', 'BP', 'z', 'f1']].to_pickle(f'{D}/scjd2.pkl'); return len(m)


def controle(D, k):
    from scipy.stats import norm
    g = pd.read_csv(f'{D}/gw/{k}.gz', sep='\t', dtype={'chromosome': str, 'variant_id': str}, usecols=['variant_id', 'chromosome', 'base_pair_location', 'effect_allele', 'other_allele', 'beta', 'p_value', 'effect_allele_frequency'])
    if k == 'lbd':                                                    # GRCh38: casa por rsID
        m = info(D).merge(g, left_on='SNP', right_on='variant_id')
    else:
        g = g[g.chromosome.isin([str(i) for i in range(1, 23)])]; g['chromosome'] = g.chromosome.astype(int); m = info(D).merge(g, left_on=['CHR', 'BP'], right_on=['chromosome', 'base_pair_location'])
    s = sentido(m.effect_allele, m.other_allele, m.A1, m.A2); m['z'] = s * np.sign(m.beta) * norm.isf(m.p_value.clip(lower=1e-300) / 2)
    m['f1'] = np.where(s == 1, m.effect_allele_frequency, 1 - m.effect_allele_frequency); m = m[(s != 0) & np.isfinite(m.z)].drop_duplicates('SNP').set_index('SNP')
    m.z.to_pickle(f'{D}/{k}.pkl'); m[['f1']].to_pickle(f'{D}/{k}_f.pkl'); return k, len(m)


def composicao(D):
    """proporções de NW, FIN, TSI e IBS que reproduzem as frequências do GWAS, descontado o ruído das frequências do 1000G"""
    from scipy.optimize import minimize
    F, n = pd.read_pickle(f'{D}/freq.pkl'), {k: int(v.sum()) for k, v in populacoes(D).items()}; r = {}
    for k in ('scjd', 'lbd', 'als'):
        y = (pd.read_pickle(f'{D}/scjd2.pkl').set_index('SNP') if k == 'scjd' else pd.read_pickle(f'{D}/{k}_f.pkl')).f1.dropna(); i = F.index.intersection(y.index)
        X, v = F.loc[i].to_numpy(), y[i].to_numpy(); g = np.abs(v - X.mean(1)) < .15; X, v = X[g], v[g]
        Q = X.T @ X / len(v) - np.diag([(X[:, j] * (1 - X[:, j])).mean() / (2 * n[p] - 1) for j, p in enumerate(F)]); b = X.T @ v / len(v)
        w = minimize(lambda w: w @ Q @ w - 2 * w @ b, np.ones(4) / 4, bounds=[(0, 1)] * 4, constraints=dict(type='eq', fun=lambda w: w.sum() - 1), tol=1e-14).x
        r[k] = dict(snps=len(v), **{p: round(float(x), 3) for p, x in zip(F, w)})
    return r


def subconjuntos(D):
    i = info(D); np.save(f'{D}/sub_comum.npy', i.SNP[i.MAF >= .2].to_numpy(str)); t = set(i.SNP)
    for k in ('Illumina550', 'IlluminaHuman660W_Quad', 'IlluminaHumanOmni1_Quad', 'Illumina1M'):
        t &= set(pd.read_csv(f'{D}/arr/{k}.gz', sep='\t', header=None, dtype=str)[4])
    np.save(f'{D}/sub_tipado.npy', np.array(sorted(t))); return len(t)


def centra(G, gr):
    G = G.astype(np.float32)
    for g in ('NW', 'FIN', 'TSI', 'IBS'):
        G[:, gr[g]] -= G[:, gr[g]].mean(1, keepdims=True)
    return G


def conjunto(D, nome):
    s = set(pd.read_pickle(f'{D}/scjd2.pkl').SNP) & set(pd.read_pickle(f'{D}/crohn.pkl').index) & set(pd.read_pickle(f'{D}/lbd.pkl').index) & set(pd.read_csv(f'{D}/nb/1707_2.gz', sep='\t').dropna().SNP)
    return np.array(sorted(s if nome == 'todos' else s & set(np.load(f'{D}/sub_{nome}.npy').astype(str))))


def base(D, nome, usa, c):
    """autovetores, variância de cada direção em cada população e R²(causal, direção) por faixa e classe"""
    gr = populacoes(D); o, T = [], []; bim = np.loadtxt(f'{D}/kg/euro_only_qc/chr{c}.bim', usecols=3, dtype=np.int64); B = bed(D, c); usa = pd.Index(usa)
    for k, b in enumerate(np.load(f'{D}/bl/{c}.npy', allow_pickle=True)):
        ok = usa.get_indexer(b['snp']) >= 0
        if ok.sum() < 30:
            continue
        w, V = np.linalg.eigh(b['R'][np.ix_(ok, ok)].astype(float)); s = w >= FAIXAS[0]; w, V = w[s], V[:, s].astype(np.float32)
        G = centra(b['G'][ok], gr); dp = np.sqrt(sum(MISTURA[g] * G[:, gr[g]].var(1) for g in MISTURA))[:, None]; Y = V.T @ (G / dp)
        kg = [(Y[:, gr[g]] ** 2).sum(1) / (gr[g].sum() - 1) for g in MISTURA]                     # LD de cada população na escala da mistura
        for g in ('NW', 'GBR'):                                                                  # e na escala da própria população
            H = G[:, gr[g]]; H = H - H.mean(1, keepdims=True); sd = H.std(1, ddof=1, keepdims=True); sd[sd == 0] = 1; kg.append(((V.T @ (H / sd)) ** 2).sum(1) / (gr[g].sum() - 1))
        Y = V.T @ (G / G.std(1, keepdims=True)); ke = (Y ** 2).mean(1); bp = b['bp'][ok]; j = np.flatnonzero((bim >= bp.min()) & (bim <= bp.max()))
        X = TAB[B[j]].reshape(len(j), -1)[:, :503]; f = X.mean(1) / 2; X = centra(X, gr); X /= X.std(1, keepdims=True); n = 499; l = np.zeros(len(j))
        for q in range(0, len(j), 2000):
            r2 = (X[q:q + 2000] @ X.T / 503) ** 2; l[q:q + 2000] = (r2 - (1 - r2) / (n - 2)).sum(1)
        r = (Y @ X.T / 503) ** 2 / w[:, None] - (ke / w / n)[:, None]                            # desconta o viés de n = 503
        cl = np.digitize(l, CLASSES_LD) * 3 + np.digitize(np.minimum(f, 1 - f), CLASSES_MAF)
        T.append((c, k, np.eye(len(FAIXAS), dtype=np.float32)[np.digitize(w, FAIXAS) - 1].T @ r @ np.eye(21, dtype=np.float32)[cl], np.bincount(cl, minlength=21)))
        o.append(dict(c=c, b=k, snp=b['snp'][ok], bp0=bp.min(), bp1=bp.max(), w=w, V=V, kg=np.stack(kg + [ke], 1)))
    os.makedirs(f'{D}/base', exist_ok=True); np.save(f'{D}/base/{nome}_{c}.npy', np.array(o, dtype=object), allow_pickle=True); return T


if __name__ == '__main__':
    D, etapa, resto = sys.argv[1], sys.argv[2], sys.argv[3:]
    with Pool(4) as p:
        if etapa == 'ld':
            print(p.map(partial(ld, D), range(1, 23), chunksize=1))
        elif etapa == 'scjd':
            print(scjd(D, resto[0]))
        elif etapa == 'controles':
            print(p.map(partial(controle, D), ('crohn', 'als', 'lbd')))
        elif etapa == 'base':
            cs = [int(x) for x in resto[1:]] or range(1, 23); T = [t for r in p.map(partial(base, D, resto[0], conjunto(D, resto[0])), cs, chunksize=1) for t in r]
            np.savez(f'{D}/base/{resto[0]}_T.npz', c=[t[0] for t in T], b=[t[1] for t in T], T=np.stack([t[2] for t in T]), m=np.stack([t[3] for t in T]))
        else:
            print({'composicao': composicao, 'subconjuntos': subconjuntos}[etapa](D))
