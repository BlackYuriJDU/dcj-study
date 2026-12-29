#!/usr/bin/env python3
"""Baixa só uma região de um arquivo harmonizado do GWAS Catalog, pelo índice tabix publicado ao lado.

Serve para olhar além da janela de coloc sem ler os ~300 MB do arquivo. Como lê um pedaço, não confere
o md5 do arquivo inteiro: a garantia é que as linhas em comum com o recorte conferido por md5
(`obter_pqtl.py`) têm de ser idênticas, o que `tests/test_proteina_gal3st1.py` cobra.

Uso:  python3 -I recorte_por_indice.py <url .h.tsv.gz> <chr> <ini_b38> <fim_b38> <saida.tsv.gz>
"""
import gzip
import io
import struct
import sys
import urllib.request
import zlib


def le(url, faixa=None):
    pedido = urllib.request.Request(url, headers={"Range": "bytes=%d-%d" % faixa} if faixa else {})
    with urllib.request.urlopen(pedido, timeout=300) as r:
        if faixa and r.status != 206:
            raise SystemExit(f"o servidor não devolveu a faixa pedida (HTTP {r.status})")
        return r.read()


def indice_linear(tbi, cromossomo):
    """Deslocamentos virtuais do índice linear (um por 16 kb) do cromossomo pedido (formato TBI)."""
    n, _f, _s, _b, _e, _m, _k, tam = struct.unpack("<8i", tbi[4:36])
    nomes, p = tbi[36:36 + tam].split(b"\0")[:n], 36 + tam
    for nome in nomes:
        blocos, = struct.unpack_from("<i", tbi, p)
        p += 4
        for _ in range(blocos):
            p += 8 + 16 * struct.unpack_from("<Ii", tbi, p)[1]
        quantos, = struct.unpack_from("<i", tbi, p)
        p += 4
        if nome.decode() == cromossomo:
            return struct.unpack_from(f"<{quantos}Q", tbi, p)
        p += 8 * quantos
    raise SystemExit(f"cromossomo {cromossomo} fora do índice")


def main(url, cromossomo, ini, fim, saida):
    ini, fim = int(ini), int(fim)
    linear = indice_linear(gzip.decompress(le(url + ".tbi")), cromossomo)
    # início do bloco BGZF de `ini`; o fim leva folga de duas janelas do índice mais um bloco inteiro
    faixa = (linear[ini >> 14] >> 16, (linear[min((fim >> 14) + 2, len(linear) - 1)] >> 16) + (1 << 16))
    bruto, texto = le(url, faixa), b""
    while bruto:
        bloco = zlib.decompressobj(31)
        pedaco = bloco.decompress(bruto)
        if not bloco.eof:
            break                                   # último bloco veio cortado: já passou de `fim`
        texto, bruto = texto + pedaco, bloco.unused_data
    cab = gzip.GzipFile(fileobj=io.BytesIO(le(url, (0, 1 << 16)))).readline().decode().split()
    c = {nome: i for i, nome in enumerate(cab)}
    linhas = [ln.rstrip("\r").split("\t") for ln in texto.decode().split("\n")[1:-1]]
    if int(linhas[-1][c["base_pair_location"]]) <= fim and linhas[-1][0] == cromossomo:
        raise SystemExit("o pedaço baixado acaba antes do fim da região")
    colunas = ("rsid", "base_pair_location", "effect_allele", "other_allele", "beta", "standard_error", "p_value")
    dentro = [d for d in linhas if d[0] == cromossomo and ini <= int(d[c["base_pair_location"]]) <= fim]
    corpo = "\n".join(["rsid\tpos38\tea\toa\tbeta\tse\tp"] + ["\t".join(d[c[k]] for k in colunas) for d in dentro])
    with open(saida, "wb") as f, gzip.GzipFile(filename="", mode="wb", fileobj=f, mtime=0) as gz:
        gz.write((corpo + "\n").encode())
    print(f"{len(dentro)} variantes -> {saida}")


if __name__ == "__main__":
    main(*sys.argv[1:])
