#!/usr/bin/env python3
"""Baixa os anexos de Bentivenga 2026 e confere o sha256 de todos os bytes.

Não versiona nada: os arquivos ficam na pasta que você passar, fora do repositório.
A prova de que são os mesmos arquivos é o sha256 em `../dados/FONTES.tsv`.

Uso: python3 -I research/liquor_stx6/scripts/obter_anexos.py /caminho/para/pasta
"""

import csv
import hashlib
import sys
import urllib.request
from pathlib import Path

AQUI = Path(__file__).resolve().parent
FONTES = AQUI.parent / "dados" / "FONTES.tsv"


def main(destino):
    destino = Path(destino)
    destino.mkdir(parents=True, exist_ok=True)
    with open(FONTES, encoding="utf-8") as f:
        fontes = list(csv.DictReader(f, delimiter="\t"))
    falhou = False
    for fonte in fontes:
        alvo = destino / fonte["arquivo_publicado"]
        h = hashlib.sha256()
        tamanho = 0
        with urllib.request.urlopen(fonte["url"], timeout=180) as r, open(alvo, "wb") as saida:
            while bloco := r.read(1 << 16):
                h.update(bloco)
                tamanho += len(bloco)
                saida.write(bloco)
        ok = h.hexdigest() == fonte["sha256"] and tamanho == int(fonte["bytes"])
        falhou |= not ok
        print(f"{'ok ' if ok else 'ERRO'} {fonte['chave']:20s} {tamanho:>8d} bytes  {h.hexdigest()[:16]}…")
    return 1 if falhou else 0


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    raise SystemExit(main(sys.argv[1]))
