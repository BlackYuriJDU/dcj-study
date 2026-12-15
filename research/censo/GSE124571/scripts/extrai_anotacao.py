"""Extrai ID -> Symbol -> Entrez_Gene_ID da tabela de plataforma GPL14951.

Entrada: GSE124571_family.soft.gz (16 MB, não versionado; sha256 conferido).
Saída: dados/anotacao_GPL14951.tsv (versionada).

Uso: python3 -I extrai_anotacao.py <GSE124571_family.soft.gz> <saida.tsv>
"""
import gzip
import hashlib
import sys

SHA_SOFT = "bbe0904c9643b4b2d71e38125670616ced202596381e7f2148a75b266f59daa7"


def main(soft, saida):
    h = hashlib.sha256(open(soft, "rb").read()).hexdigest()
    if h != SHA_SOFT:
        raise SystemExit(f"sha256 da família SOFT diverge: {h}")
    linhas = []
    dentro = False
    with gzip.open(soft, "rt", encoding="utf-8", errors="replace") as f:
        for ln in f:
            if ln.startswith("!platform_table_begin"):
                dentro = True
                cab = next(f).rstrip("\n").split("\t")
                i_id, i_sym, i_ez = cab.index("ID"), cab.index("Symbol"), cab.index("Entrez_Gene_ID")
                continue
            if ln.startswith("!platform_table_end"):
                break
            if dentro:
                c = ln.rstrip("\n").split("\t")
                linhas.append((c[i_id], c[i_sym].strip(), c[i_ez].strip()))
    with open(saida, "w", encoding="utf-8") as o:
        o.write("ID\tSymbol\tEntrez_Gene_ID\n")
        for r in linhas:
            o.write("\t".join(r) + "\n")
    print(f"{len(linhas)} sondas -> {saida}")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
