#!/usr/bin/env python3
"""Recorta da cadeia oficial GRCh38 -> GRCh37 só os blocos que cobrem as três janelas deste braço.

O deslocamento entre as builds muda dentro da janela (EMENDAS.md, itens 5 e 7). Com os blocos, a
posição GRCh37 de cada variante sai exata, sem tolerância. Só biblioteca padrão.

Uso:  python3 -I blocos_liftover.py CADEIA.chain.gz saida.tsv
Fonte: https://ftp.ensembl.org/pub/assembly_mapping/homo_sapiens/GRCh38_to_GRCh37.chain.gz
"""
import gzip
import sys

# cromossomo -> intervalo GRCh38 (1-based, inclusivo) com folga em torno da janela de ±250 kb
JANELAS = {"1": (180_700_000, 181_300_000), "20": (4_400_000, 5_000_000), "22": (30_260_000, 30_850_000)}


def blocos(caminho):
    """Blocos sem lacuna das cadeias do mesmo cromossomo e da mesma fita: (chr, ini38, fim38, desloc, escore)."""
    atual = None
    with gzip.open(caminho, "rt") as f:
        for linha in f:
            c = linha.split()
            if not c:
                atual = None
            elif c[0] == "chain":
                _, escore, tn, _, tfita, t0, _, qn, _, qfita, q0, _, _ = c
                atual = ([tn, int(t0), int(q0), int(escore)]
                         if tn in JANELAS and tn == qn and tfita == qfita == "+" else None)
            elif atual:
                n = int(c[0])
                yield atual[0], atual[1] + 1, atual[1] + n, atual[2] - atual[1], atual[3]
                if len(c) == 3:
                    atual[1] += n + int(c[1])
                    atual[2] += n + int(c[2])


def main(cadeia, saida):
    linhas = sorted(b for b in blocos(cadeia) if b[1] <= JANELAS[b[0]][1] and b[2] >= JANELAS[b[0]][0])
    for a, b in zip(linhas, linhas[1:]):
        if a[0] == b[0] and b[1] <= a[2]:
            raise SystemExit(f"blocos sobrepostos no chr{a[0]}: {a} e {b}")
    with open(saida, "w", encoding="utf-8") as f:
        f.write("chr\tini_b38\tfim_b38\tdesloc_b37_menos_b38\n")
        f.writelines(f"{c}\t{i}\t{j}\t{d}\n" for c, i, j, d, _ in linhas)
    print(f"{len(linhas)} blocos -> {saida}")


if __name__ == "__main__":
    main(*sys.argv[1:])
