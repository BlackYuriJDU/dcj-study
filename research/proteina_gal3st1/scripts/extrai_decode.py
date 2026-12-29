#!/usr/bin/env python3
"""Extrai da Tabela Suplementar 2 de Ferkingstad 2021 (deCODE, 35.559 islandeses, SomaScan) os pQTL dos
aptâmeros de GAL3ST1, STX6 e PRNP. A tabela só lista o que passou o limiar do estudo; o sumário completo
exige formulário no site deles e não foi pedido.

Uso:  python3 -I extrai_decode.py 41588_2021_978_MOESM4_ESM.xlsx saida.tsv      (só biblioteca padrão)
Fonte: https://static-content.springer.com/esm/art%3A10.1038%2Fs41588-021-00978-w/MediaObjects/41588_2021_978_MOESM4_ESM.xlsx
"""
import sys
import xml.etree.ElementTree as ET
import zipfile

NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
GENES = ("GAL3ST1", "STX6", "PRNP")


def main(xlsx, saida):
    z = zipfile.ZipFile(xlsx)
    textos = []
    for _ev, el in ET.iterparse(z.open("xl/sharedStrings.xml")):
        if el.tag == NS + "si":
            textos.append("".join(t.text or "" for t in el.iter(NS + "t")))
            el.clear()
    abas = [s.get("name") for s in ET.parse(z.open("xl/workbook.xml")).iter(NS + "sheet")]
    folha = z.open(f"xl/worksheets/sheet{abas.index('ST02') + 1}.xml")
    cab, linhas, total, menor = None, [], 0, 1e9
    for _ev, linha in ET.iterparse(folha):
        if linha.tag != NS + "row":
            continue
        d = {}
        for c in linha:
            v = c.find(NS + "v")
            t = v.text if v is not None else "".join(q.text or "" for q in c.iter(NS + "t"))
            col = "".join(x for x in c.get("r") if x.isalpha())
            d[col] = " ".join((textos[int(t)] if c.get("t") == "s" and t else t or "").split())
        linha.clear()
        if cab is None:
            if "SeqId" in d.values():
                cab = {nome: col for col, nome in d.items()}
            continue
        r = {nome: d.get(col, "") for nome, col in cab.items()}
        total += 1
        menor = min(menor, float(r["-Log10(P) (adj.)"]))
        if r["gene (prot.)"] in GENES:
            linhas.append([r["gene (prot.)"], r["SeqId"], r["variant"], r["chr (var.)"], r["pos (var.)"], r["MAF (%)"],
                           r["cis/ trans"], r["closest genes"], r["beta (adj.)"], r["-Log10(P) (adj.)"]])
    linhas.sort()
    with open(saida, "w", encoding="utf-8") as f:
        f.write("gene\taptamero\tvariante\tchr\tpos38\tmaf_pct\tcis_trans\tgenes_proximos\tbeta\tmenos_log10_p\n")
        f.writelines("\t".join(x) + "\n" for x in linhas)
    print(f"{total} linhas na tabela, menor -log10(p) {menor}; {len(linhas)} dos três genes -> {saida}")


if __name__ == "__main__":
    main(*sys.argv[1:])
