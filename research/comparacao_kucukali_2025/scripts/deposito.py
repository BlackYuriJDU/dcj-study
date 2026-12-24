"""Extrai do depósito de Küçükali 2025 (doi:10.5281/zenodo.12507355, CC BY 4.0) os PP.H4 dos genes dos três loci.

Uso: python3 -I deposito.py PASTA   (PASTA = os zips baixados do Zenodo; o MD5 de cada um é conferido; segundos)
Grava ../dados/deposito_loci.tsv. O resto do depósito não é versionado."""
import csv
import gzip
import hashlib
import io
import sys
import zipfile
from pathlib import Path

AQUI = Path(__file__).resolve().parent
MD5 = {"eQTL_coloc.zip": "e2c3830a704092f687e1ae6473c20617", "cteQTL_coloc.zip": "ddf211f1355c84a12dda802838836dc0",
       "pQTL_coloc.zip": "b2866565b3ee32c323b4482555f9f0d7"}
GENES = ("STX6", "KIAA1614", "GAL3ST1", "TCN2", "PRNP")
PP = [f"PP.H{i}.abf" for i in range(5)]


def conjunto(nome):
    """'eQTL_coloc/sCJDgwas2020.MSBB_BA22.eQTLcolocResults...tsv.gz' -> 'MSBB_BA22'."""
    return nome.split("/")[-1].split(".")[1]


def main(pasta):
    saida = []
    for arq, md5 in MD5.items():
        dados = (Path(pasta) / arq).read_bytes()
        if hashlib.md5(dados).hexdigest() != md5:
            raise SystemExit(f"{arq}: MD5 não confere com o Zenodo")
        with zipfile.ZipFile(io.BytesIO(dados)) as z:
            for nome in sorted(n for n in z.namelist() if n.endswith(".tsv.gz")):
                with gzip.open(io.BytesIO(z.read(nome)), "rt", encoding="utf-8") as f:
                    for r in csv.DictReader(f, delimiter="\t"):
                        gene = (r.get("gene_name") or r["Protein_GeneSymbol"]).split(".")[-1]
                        if gene in GENES:
                            saida.append([GENES.index(gene), gene, arq.split("_")[0], conjunto(nome), r["nsnps"], *(f"{float(r[p]):.4f}" for p in PP)])
    saida.sort(key=lambda x: (x[0], ("eQTL", "cteQTL", "pQTL").index(x[2]), x[3]))
    with open(AQUI.parent / "dados" / "deposito_loci.tsv", "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["gene", "tipo", "conjunto", "n_snps", "PP.H0", "PP.H1", "PP.H2", "PP.H3", "PP.H4"])
        w.writerows(x[1:] for x in saida)
    print(len(saida), "linhas")


if __name__ == "__main__":
    main(sys.argv[1])
