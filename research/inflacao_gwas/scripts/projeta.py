"""Projeta os z de um GWAS nos autovetores do LD e guarda, por bloco e faixa de autovalor, as somas que bastam para o teste.

n = número de direções; u = soma de (v'z)²/λ. O desajuste m (por população do 1000G) e a transferência T das variantes
causais não dependem do GWAS e ficam em `dados/base.npz`, gravado com --base.

Uso: python -I projeta.py <pasta de trabalho> --base dados/base.npz
     python -I projeta.py <pasta de trabalho> nome saida.npz        (nome: scjd, crohn, lbd, als ou código do UK Biobank)
"""
import json, pathlib, sys
import numpy as np, pandas as pd

FAIXAS = np.array([.02, .05, .1, .2, .35, .6, 1, 2, 4, 8, 16]); K = len(FAIXAS)
POPS = ['NW', 'FIN', 'TSI', 'IBS', 'NW_ld_proprio', 'GBR', 'EUR']
BASES = ('todos', 'comum', 'tipado')


def base(D, nome):
    return [b for c in range(1, 23) for b in np.load(f'{D}/base/{nome}_{c}.npy', allow_pickle=True)]


def faixa(b):
    return np.digitize(b['w'], FAIXAS) - 1


def le_z(D, nome):
    """z por SNP, orientado para o alelo A1 da referência do UK Biobank."""
    if nome == 'scjd':
        return pd.read_pickle(f'{D}/scjd2.pkl').set_index('SNP').z
    if nome in ('crohn', 'lbd', 'als'):
        return pd.read_pickle(f'{D}/{nome}.pkl')
    i = pd.read_csv(f'{D}/ukbld/ldblk_ukbb_eur/snpinfo_ukbb_hm3', sep='\t').set_index('SNP')
    g = pd.read_csv(f'{D}/nb/{nome}.gz', sep='\t').dropna().drop_duplicates('SNP').set_index('SNP')
    g = g[g.index.isin(i.index)]; i = i.loc[g.index]
    s = np.where((g.A1 == i.A1) & (g.A2 == i.A2), 1, np.where((g.A1 == i.A2) & (g.A2 == i.A1), -1, np.nan))
    return (g.Z * s).dropna()


def grava_base(D, saida):
    o = {}
    for nome in BASES:
        B = base(D, nome); t = np.load(f'{D}/base/{nome}_T.npz')
        ix = {(int(c), int(b)): k for k, (c, b) in enumerate(zip(t['c'], t['b']))}; ix = [ix[b['c'], b['b']] for b in B]
        o[nome + '_id'] = np.array([[b['c'], b['b'], b['bp0'], b['bp1'], len(b['snp'])] for b in B], np.int32)
        o[nome + '_n'] = np.stack([np.bincount(faixa(b), minlength=K) for b in B]).astype(np.int16)
        o[nome + '_m'] = np.stack([np.stack([np.bincount(faixa(b), weights=b['kg'][:, g] / b['w'], minlength=K) for g in range(7)], 1) for b in B]).astype(np.float16)
        o[nome + '_iw'] = np.stack([np.bincount(faixa(b), weights=1 / b['w'], minlength=K) for b in B]).astype(np.float32)
        o[nome + '_T'] = t['T'][ix].astype(np.float16); o[nome + '_M'] = t['m'][ix].astype(np.int32)
    np.savez_compressed(saida, **o)


def projeta(D, nome, saida):
    z = le_z(D, nome); o = {}
    for q in BASES:
        B = base(D, q); u = np.zeros((len(B), K)); mx = np.zeros(len(B)); falta = 0
        for i, b in enumerate(B):
            x = z.reindex(b['snp']).to_numpy(float); falta += int(np.isnan(x).sum()); mx[i] = np.nanmax(x ** 2)
            u[i] = np.bincount(faixa(b), weights=(b['V'].T @ np.nan_to_num(x)) ** 2 / b['w'], minlength=K)
        o[q + '_u'] = u.astype(np.float32); o[q + '_max'] = mx.astype(np.float32); o[q + '_falta'] = falta
    np.savez_compressed(saida, **o)


if __name__ == '__main__':
    if sys.argv[2] == '--base':
        grava_base(sys.argv[1], sys.argv[3])
    else:
        projeta(*sys.argv[1:4])
