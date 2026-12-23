#!/usr/bin/env python3
"""Correção (21/12/2026): no arquivo harmonizado do Catalog (.h.tsv.gz) da sCJD, a coluna
base_pair_location já vem em GRCh38, não em GRCh37. Este script recupera a posição GRCh37
de cada rsID casando a linha harmonizada com o arquivo original GRCh37 do Catalog
(GCST90001389_buildGRCh37.tsv.gz) por cromossomo, alelos, p e beta, e reescreve a coluna
pos37 dos arquivos harmonizados (a posição antiga vira pos38).

Uso: python3 -I posicoes_grch37.py <h.tsv.gz> <buildGRCh37.tsv.gz> <dir_harm>
"""
import sys
from pathlib import Path
import pandas as pd

def main(h, b37, dh):
    usa = ["chromosome", "base_pair_location", "effect_allele", "other_allele", "p_value", "beta"]
    H = pd.read_csv(h, sep="\t", usecols=usa + ["hm_rsid"], dtype=str)
    R = pd.read_csv(b37, sep="\t", usecols=usa, dtype=str)
    chave = ["chromosome", "effect_allele", "other_allele", "p_value", "beta"]
    R = R.drop_duplicates(chave, keep=False)
    H = H.drop_duplicates(chave, keep=False)
    M = H.merge(R, on=chave, suffixes=("_38", "_37"))
    M = M[M["hm_rsid"].str.startswith("rs", na=False)].drop_duplicates("hm_rsid", keep=False)
    mapa = dict(zip(M["hm_rsid"], M["base_pair_location_37"].astype(int)))
    print("linhas harmonizadas:", len(H), "casadas com GRCh37:", len(M), flush=True)
    assert mapa.get("rs11586493") == 180961245, mapa.get("rs11586493")
    for f in sorted(Path(dh).glob("harm_sCJD_*.tsv.gz")):
        d = pd.read_csv(f, sep="\t", dtype={"chr": str})
        d = d.rename(columns={"pos37": "pos38"})
        d["pos37"] = d["rsid"].map(mapa)
        n0 = len(d)
        d = d.dropna(subset=["pos37"])
        d["pos37"] = d["pos37"].astype(int)
        cols = ["rsid", "chr", "pos37", "pos38"] + [c for c in d.columns if c not in ("rsid", "chr", "pos37", "pos38")]
        d[cols].to_csv(f, sep="\t", index=False, compression="gzip")
        print(f.name, n0, "->", len(d), flush=True)

if __name__ == "__main__":
    main(*sys.argv[1:])
