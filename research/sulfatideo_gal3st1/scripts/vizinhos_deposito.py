#!/usr/bin/env python3
"""Refutação 2 do pré-registro: algum gene vizinho explica melhor o sinal de risco do que o GAL3ST1?

Extrai do depósito de Küçükali 2025 (doi:10.5281/zenodo.12507355, CC BY 4.0) o maior PP.H4 da sCJD com a expressão ou
a proteína de cada gene codificante a até 250 kb de rs2267158 (Ensembl GRCh37), mais INPP5J, que o artigo cita.

Uso: python3 -I vizinhos_deposito.py PASTA   (os zips do Zenodo; o MD5 é conferido como em comparacao_kucukali_2025)
Grava ../dados/vizinhos_kucukali.tsv.
"""
import csv
import gzip
import hashlib
import io
import sys
import zipfile
from pathlib import Path

AQUI = Path(__file__).resolve().parent
sys.path.insert(0, str(AQUI.parents[1] / "comparacao_kucukali_2025" / "scripts"))
from deposito import MD5, conjunto  # noqa: E402

GENES = ("TBC1D10A", "SF3A1", "CCDC157", "RNF215", "SEC14L2", "MTFP1", "SEC14L3", "SEC14L4", "SEC14L6", "GAL3ST1", "PES1",
         "TCN2", "SLC35E4", "DUSP18", "OSBP2", "INPP5J")


def main(pasta):
    v = {g: [] for g in GENES}
    for arq, md5 in MD5.items():
        dados = (Path(pasta) / arq).read_bytes()
        if hashlib.md5(dados).hexdigest() != md5:
            raise SystemExit(f"{arq}: MD5 não confere com o Zenodo")
        with zipfile.ZipFile(io.BytesIO(dados)) as z:
            for nome in sorted(n for n in z.namelist() if n.endswith(".tsv.gz")):
                with gzip.open(io.BytesIO(z.read(nome)), "rt", encoding="utf-8") as f:
                    for r in csv.DictReader(f, delimiter="\t"):
                        g = (r.get("gene_name") or r["Protein_GeneSymbol"]).split(".")[-1]
                        if g in v:
                            v[g].append((float(r["PP.H4.abf"]), float(r["PP.H3.abf"]), float(r["PP.H1.abf"]), arq.split("_")[0], conjunto(nome)))
    with open(AQUI.parent / "dados" / "vizinhos_kucukali.tsv", "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["gene", "conjuntos_testados", "maior_PP.H4", "PP.H3", "PP.H1", "tipo", "conjunto"])
        for g in GENES:
            m = max(v[g]) if v[g] else None
            w.writerow([g, len(v[g]), *((f"{m[0]:.4f}", f"{m[1]:.4f}", f"{m[2]:.4f}", m[3], m[4]) if m else ("", "", "", "", ""))])


if __name__ == "__main__":
    main(sys.argv[1])
