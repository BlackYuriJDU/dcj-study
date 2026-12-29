"""Os GWAS só de casos (GCST90435377, GCST90435378) trazem o beta do alelo MENOR, qualquer que seja o "effect_allele".
Vira o sinal onde o alelo de efeito é o maior no UK Biobank; fora SNP sem referência ou com frequência entre 0,49 e 0,51.
Uso: python -I orienta_casos.py entrada.npz tabela.npz saida.npz"""
import sys
import numpy as np, pandas as pd
d = np.load(sys.argv[1]); t = np.load(sys.argv[2]); ch = lambda c, b: c.astype(np.int64) * 10 ** 9 + b.astype(np.int64)
i = pd.Series(np.arange(len(t['bp'])), ch(t['chr'], t['bp'])).reindex(ch(d['chr'], d['bp'])).to_numpy(); ok = np.isfinite(i); i = np.where(ok, i, 0).astype(int)
f = np.where(d['a1'] == t['a1'][i], t['fu'][i], 1 - t['fu'][i]); ok &= np.abs(f - .5) > .01; s = np.where(f < .5, 1, -1)
np.savez(sys.argv[3], **{k: (d[k] * s if k == 'z' else d[k])[ok] for k in d.files}); print('SNPs', ok.sum(), 'virados', float((s[ok] < 0).mean()))
