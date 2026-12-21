#!/usr/bin/env python3
"""Referência de LD: 1000 Genomes fase 3, 503 europeus (PRE_REGISTRO.md, seção do método).

Para um cromossomo, guarda as dosagens (0/1/2 do ALT) das variantes bialélicas do VCF
que casam com o conjunto harmonizado por rsID, posição GRCh37 e o par de alelos.
Saída: <saida>/chr<N>.npz com rsid, pos e geno (int8, variantes x 503).

Uso: python3 -I ref_ld_1000g.py <vcf.gz> <painel> <lista_rsid_pos_alelos.tsv.gz> <saida> <chr>
"""
import gzip, sys
from pathlib import Path
import numpy as np
from cyvcf2 import VCF

def main(vcf, painel, lista, saida, ch):
    eur = [l.split("\t")[0] for l in open(painel).read().splitlines()[1:] if l.split("\t")[2] == "EUR"]
    assert len(eur) == 503, len(eur)
    alvo = {}
    with gzip.open(lista, "rt") as f:
        next(f)
        for l in f:
            rs, c, pos, ea, oa = l.rstrip("\n").split("\t")[:5]
            if c == ch:
                alvo[int(pos)] = (rs, ea, oa)
    v = VCF(vcf, samples=eur, gts012=True, lazy=True, threads=1)
    assert len(v.samples) == 503
    rs_out, pos_out, geno = [], [], []
    for r in v:
        if not r.is_snp or len(r.ALT) != 1:
            continue
        a = alvo.get(r.POS)
        if a is None:
            continue
        rs, ea, oa = a
        if {r.REF, r.ALT[0]} != {ea, oa}:
            continue
        g = np.asarray(r.gt_types, dtype=np.int8)  # 0 ref, 1 het, 2 alt, 3 desconhecido
        if (g == 3).any():
            continue
        s = int(g.sum())
        if s == 0 or s == 2 * 503:
            continue
        rs_out.append(rs); pos_out.append(r.POS); geno.append(g)
    Path(saida).mkdir(parents=True, exist_ok=True)
    np.savez(Path(saida) / f"chr{ch}.npz", rsid=np.array(rs_out), pos=np.array(pos_out, dtype=np.int64),
             geno=np.vstack(geno) if geno else np.zeros((0, 503), np.int8))
    print(ch, len(alvo), len(rs_out), flush=True)

if __name__ == "__main__":
    main(*sys.argv[1:6])
