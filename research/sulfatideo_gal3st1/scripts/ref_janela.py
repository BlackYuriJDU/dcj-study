#!/usr/bin/env python3
"""Dosagens europeias do 1000 Genomas numa janela, guardando tambem os alelos, para que a
analise condicional possa orientar o sinal de r pelo alelo de efeito de cada GWAS.

Uso: python3 -I ref_janela.py <vcf.gz> <painel> <chr> <ini_b37> <fim_b37> <saida.npz>
"""
import sys
import numpy as np
from cyvcf2 import VCF


def main(vcf, painel, ch, ini, fim, saida):
    eur = [l.split("\t")[0] for l in open(painel).read().splitlines()[1:] if l.split("\t")[2] == "EUR"]
    assert len(eur) == 503, len(eur)
    v = VCF(vcf, samples=eur, gts012=True, lazy=True, threads=1)
    assert len(v.samples) == 503
    pos, ref, alt, geno = [], [], [], []
    ini, fim = int(ini), int(fim)
    for r in v:
        if r.CHROM != ch or not (ini <= r.POS <= fim):
            continue
        if not r.is_snp or len(r.ALT) != 1:
            continue
        g = np.asarray(r.gt_types, dtype=np.int8)
        if (g == 3).any():
            continue
        pos.append(r.POS); ref.append(r.REF); alt.append(r.ALT[0]); geno.append(g)
    np.savez_compressed(saida, pos=np.array(pos, dtype=np.int64), ref=np.array(ref),
                        alt=np.array(alt), geno=np.array(geno, dtype=np.int8))
    print(saida, len(pos), flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
