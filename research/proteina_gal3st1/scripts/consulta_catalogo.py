#!/usr/bin/env python3
"""Associações curadas no GWAS Catalog para os oito estudos deste braço, e em quantos registros do
catálogo aparece cada variante achada (uma variante em centenas deles é pouco específica).

Uso:  python3 -I consulta_catalogo.py saida.tsv        (só biblioteca padrão, rede)
Aborta em qualquer resposta que não seja 200: um 404 lido como "zero" já causou erro (CORRECOES.md)."""
import csv
import json
import sys
import urllib.request
from pathlib import Path

API = "https://www.ebi.ac.uk/gwas/rest/api/v2/associations?"
FONTES = Path(__file__).resolve().parents[1] / "dados" / "FONTES.tsv"


def pagina(consulta):
    with urllib.request.urlopen(API + consulta, timeout=120) as r:
        if r.status != 200:
            raise SystemExit(f"{consulta}: HTTP {r.status}")
        d = json.load(r)
    return d["page"]["totalElements"], (d.get("_embedded") or {}).get("associations", [])


def main(saida):
    linhas, variantes = [], {}
    with open(FONTES, encoding="utf-8", newline="") as f:
        fontes = list(csv.DictReader(f, delimiter="\t"))
    for fonte in fontes:
        total, achadas = pagina(f"accession_id={fonte['acesso']}&size=200")
        if total != len(achadas):
            raise SystemExit(f"{fonte['acesso']}: {total} anunciadas, {len(achadas)} recebidas")
        if not achadas:
            linhas.append([fonte["chave"], fonte["acesso"], "0", "", "", "", ""])
        for a in achadas:
            alelo = a["snp_effect_allele"][0]
            rs = alelo.split("-")[0]
            if rs not in variantes:
                variantes[rs] = pagina(f"rs_id={rs}&size=1")[0]
            linhas.append([fonte["chave"], fonte["acesso"], str(total), alelo, ",".join(a["mapped_genes"]),
                           f"{a['pvalue_mantissa']}e{a['pvalue_exponent']}", str(variantes[rs])])
    with open(saida, "w", encoding="utf-8") as f:
        f.write("chave\tacesso\tn_associacoes\tvariante\tgenes\tp\tn_associacoes_da_variante_no_catalogo\n")
        f.writelines("\t".join(x) + "\n" for x in linhas)
    print(open(saida, encoding="utf-8").read())


if __name__ == "__main__":
    main(*sys.argv[1:])
