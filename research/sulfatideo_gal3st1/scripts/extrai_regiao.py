#!/usr/bin/env python3
"""Recorta a janela de um locus de um sumário do GWAS Catalog, em GRCh37 ou GRCh38.

Uso: python3 -I extrai_regiao.py <arquivo.tsv.gz> <chr> <ini_b37> <fim_b37> <saida.tsv> [b38]
Com "b38", as posições do arquivo são tratadas como GRCh38 e a janela é convertida
pelo deslocamento informado em DESLOC (só para as regiões usadas aqui).
"""
import csv, gzip, sys

# deslocamento b38 - b37 nas janelas usadas (conferido variante a variante pelo rsID)
DESLOC = {"22": 30554373 - 30950360}  # b38 = b37 + DESLOC (conferido por rsID: rs2267158, rs2267160, rs2267161, rs8142452)

def main(arq, ch, ini, fim, saida, build="b37"):
    ini, fim = int(ini), int(fim)
    if build == "b38":
        d = DESLOC[ch]
        ini, fim = ini + d, fim + d
    with gzip.open(arq, "rt") as f:
        r = csv.DictReader(f, delimiter="\t")
        cols = r.fieldnames
        cc = "chromosome" if "chromosome" in cols else "hm_chrom"
        cp = "base_pair_location" if "base_pair_location" in cols else "hm_pos"
        out = [d for d in r if d[cc] == ch and ini <= int(d[cp]) <= fim]
    with open(saida, "w", newline="") as g:
        w = csv.DictWriter(g, fieldnames=cols, delimiter="\t")
        w.writeheader()
        w.writerows(out)
    print(saida, len(out), flush=True)

if __name__ == "__main__":
    main(*sys.argv[1:])
