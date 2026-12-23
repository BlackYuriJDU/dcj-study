#!/usr/bin/env python3
"""Poda aleatória por LD (PRE_REGISTRO.md): 100 iterações; em cada uma, as variantes são
visitadas em ordem aleatória e cada variante mantida remove as vizinhas a até 500 kb com
r² > 0,1 no 1000 Genomes europeu (503 pessoas). Semente fixa por iteração e cromossomo.

Saída: <saida>/poda_chr<N>.npy, matriz booleana (iterações x variantes da referência).
Uso: python3 -I poda_aleatoria.py <dir_ref> <saida> <chr> [iteracoes]
"""
import sys
from pathlib import Path
import numpy as np
from numba import njit

JANELA = 500_000
R2 = 0.1

@njit(cache=True, fastmath=True)
def poda(G, lo, hi, ordem):
    m, n = G.shape
    fora = np.zeros(m, np.bool_)
    fica = np.zeros(m, np.bool_)
    for k in range(m):
        i = ordem[k]
        if fora[i]:
            continue
        fica[i] = True
        fora[i] = True
        gi = G[i]
        for j in range(lo[i], hi[i]):
            if fora[j]:
                continue
            s = 0.0
            gj = G[j]
            for t in range(n):
                s += gi[t] * gj[t]
            r = s / n
            if r * r > R2:
                fora[j] = True
    return fica

def main(dref, saida, ch, it=100):
    it = int(it)
    d = np.load(Path(dref) / f"chr{ch}.npz")
    pos, g = d["pos"], d["geno"].astype(np.float32)
    o = np.argsort(pos, kind="stable")
    assert (o == np.arange(len(pos))).all(), "referência fora de ordem"
    mu = g.mean(1, keepdims=True); sd = g.std(1, keepdims=True)
    G = ((g - mu) / sd).astype(np.float32)
    lo = np.searchsorted(pos, pos - JANELA, side="left").astype(np.int64)
    hi = np.searchsorted(pos, pos + JANELA, side="right").astype(np.int64)
    out = np.zeros((it, len(pos)), np.bool_)
    for k in range(it):
        rng = np.random.default_rng(1000 * int(ch) + k)
        out[k] = poda(G, lo, hi, rng.permutation(len(pos)).astype(np.int64))
    Path(saida).mkdir(parents=True, exist_ok=True)
    np.save(Path(saida) / f"poda_chr{ch}.npy", np.packbits(out, axis=1))
    print(ch, len(pos), int(out.sum(1).mean()), flush=True)

if __name__ == "__main__":
    main(*sys.argv[1:])
