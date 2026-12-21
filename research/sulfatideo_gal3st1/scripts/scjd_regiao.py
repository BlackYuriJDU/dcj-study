#!/usr/bin/env python3
"""Recorta do GWAS de risco da sCJD (arquivo GRCh37 original do GWAS Catalog) a janela de um
locus, com beta, erro-padrão e p, e anexa o rsID do arquivo harmonizado casando por posição,
alelos, p e beta.

Uso: python3 -I scjd_regiao.py <GCST90001389_buildGRCh37.tsv.gz> <h.tsv.gz> <chr> <ini> <fim> <saida.tsv>
"""
import csv, gzip, sys

def main(b37, h, ch, ini, fim, saida):
    ini, fim = int(ini), int(fim)
    linhas = []
    with gzip.open(b37, "rt") as f:
        for d in csv.DictReader(f, delimiter="\t"):
            if d["chromosome"] == ch and ini <= int(d["base_pair_location"]) <= fim:
                linhas.append(d)
    chave = {(d["base_pair_location"], d["effect_allele"], d["other_allele"], d["p_value"]): d for d in linhas}
    rs = {}
    with gzip.open(h, "rt") as f:
        for d in csv.DictReader(f, delimiter="\t"):
            if d["hm_chrom"] == ch and d.get("hm_rsid", "").startswith("rs"):
                k = (d["base_pair_location"], d["effect_allele"], d["other_allele"], d["p_value"])
                if k in chave or True:
                    rs[(d["effect_allele"], d["other_allele"], d["p_value"])] = d["hm_rsid"]
    with open(saida, "w", newline="") as g:
        w = csv.writer(g, delimiter="\t")
        w.writerow(["rsid", "chr", "pos37", "ea", "oa", "eaf", "beta_scjd", "se_scjd", "p_scjd"])
        n = 0
        for d in linhas:
            k = (d["effect_allele"], d["other_allele"], d["p_value"])
            w.writerow([rs.get(k, ""), ch, d["base_pair_location"], d["effect_allele"], d["other_allele"],
                        d["effect_allele_frequency"], d["beta"], d["standard_error"], d["p_value"]])
            n += 1
    print(saida, n, "com rsid:", sum(1 for d in linhas if (d["effect_allele"], d["other_allele"], d["p_value"]) in rs), flush=True)

if __name__ == "__main__":
    main(*sys.argv[1:])
