"""Genótipos do HapMap3 em 503 europeus do 1000 Genomas (Zenodo 4709547), a partir dos arquivos PLINK.
Uso: python -I painel.py hm3.npz <pasta euro_only_qc> integrated_call_samples.panel painel   -> painel.npy + painel_meta.npz"""
import sys
import numpy as np, pandas as pd
hm3, pasta, amostras, saida = sys.argv[1:5]
d = np.load(hm3); alvo = pd.Index(d['snp'])
TAB = np.array([[2, -1, 1, 0][(b >> (2 * k)) & 3] for b in range(256) for k in range(4)], np.int8).reshape(256, 4)   # cópias de A1
G, meta = [], []
for c in range(1, 23):
    bim = pd.read_csv(f'{pasta}/chr{c}.bim', sep='\t', header=None, names=['chr', 'snp', 'cm', 'bp', 'a1', 'a2'])
    n = sum(1 for _ in open(f'{pasta}/chr{c}.fam')); nb = (n + 3) // 4
    bed = np.memmap(f'{pasta}/chr{c}.bed', np.uint8, 'r', offset=3, shape=(len(bim), nb))
    i = np.flatnonzero((bim.snp.isin(alvo) & ~bim.snp.duplicated(keep=False)).to_numpy())
    G.append(TAB[bed[i]].reshape(len(i), -1)[:, :n]); meta.append(bim.iloc[i])
G = np.concatenate(G); m = pd.concat(meta)
fam = pd.read_csv(f'{pasta}/chr1.fam', sep=r'\s+', header=None)[1]
pop = pd.read_csv(amostras, sep=r'\s+').set_index('sample')['pop'].reindex(fam).to_numpy(str)
j = alvo.get_indexer(m.snp)
np.save(saida + '.npy', G)
np.savez(saida + '_meta.npz', j=j, a1=m.a1.to_numpy(str), a2=m.a2.to_numpy(str), pop=pop)
print(G.shape, dict(zip(*np.unique(pop, return_counts=True))), 'faltantes', float((G < 0).mean()))
