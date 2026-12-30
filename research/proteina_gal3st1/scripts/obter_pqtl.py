#!/usr/bin/env python3
"""Recorta a janela de um locus de um GWAS de proteína do GWAS Catalog, sem guardar o arquivo inteiro.

O arquivo harmonizado (`*.h.tsv.gz`, GRCh38, 1-based) é lido em fluxo: o md5 de TODOS os bytes é
calculado enquanto se descomprime, e comparado com o md5 publicado em `md5sum.txt`. Assim a janela é
rastreável sem 300 MB no disco. Se o md5 não bater, nada é gravado.

As posições saem em GRCh37 (coluna `pos37`), pelo deslocamento da janela, que é conferido por rsID
no script da análise. Só biblioteca padrão.

Uso:
  python3 -I obter_pqtl.py <url> <md5 publicado> <chr> <ini_b38> <fim_b38> <desloc_b38_menos_b37> <saida.tsv>
"""
import gzip
import hashlib
import io
import sys
import urllib.request

COLS = ("rsid", "pos37", "pos38", "effect_allele", "other_allele", "beta", "standard_error",
        "p_value", "effect_allele_frequency", "n")
TENTATIVAS = 4


def _valor(linha, idx, *nomes):
    for n in nomes:
        i = idx.get(n)
        if i is not None and i < len(linha) and linha[i] not in ("", "NA", "nan"):
            return linha[i]
    return ""


def baixa(url, md5_esperado, ch, ini, fim, desloc):
    h = hashlib.md5()
    linhas, lidos = [], 0
    req = urllib.request.Request(url, headers={"User-Agent": "dcj-study/pqtl (stdlib urllib)"})
    with urllib.request.urlopen(req, timeout=180) as resp:
        bruto = io.BufferedReader(_Espelho(resp, h), buffer_size=1 << 20)
        with gzip.open(bruto, "rt", newline="") as f:
            cab = f.readline().rstrip("\n").split("\t")
            idx = {n: i for i, n in enumerate(cab)}
            ic = idx.get("chromosome", idx.get("hm_chrom"))
            ip = idx.get("base_pair_location", idx.get("hm_pos"))
            for ln in f:
                lidos += 1
                d = ln.rstrip("\n").split("\t")
                if d[ic] != ch:
                    continue
                try:
                    pos = int(d[ip])
                except (ValueError, IndexError):
                    continue
                if not (ini <= pos <= fim):
                    continue
                linhas.append([
                    _valor(d, idx, "hm_rsid", "rsid", "rs_id", "variant_id"),
                    str(pos - desloc), str(pos),
                    _valor(d, idx, "effect_allele", "hm_effect_allele").upper(),
                    _valor(d, idx, "other_allele", "hm_other_allele").upper(),
                    _valor(d, idx, "beta", "hm_beta"), _valor(d, idx, "standard_error"),
                    _valor(d, idx, "p_value"),
                    _valor(d, idx, "effect_allele_frequency", "hm_effect_allele_frequency"),
                    _valor(d, idx, "n"),
                ])
    return h.hexdigest(), lidos, linhas


class _Espelho(io.RawIOBase):
    """Lê do fluxo e alimenta o hash com cada byte que passa."""

    def __init__(self, fonte, h):
        self.fonte, self.h = fonte, h

    def readable(self):
        return True

    def readinto(self, b):
        dados = self.fonte.read(len(b))
        if not dados:
            return 0
        self.h.update(dados)
        b[:len(dados)] = dados
        return len(dados)


def main(url, md5_esperado, ch, ini, fim, desloc, saida):
    ini, fim, desloc = int(ini), int(fim), int(desloc)
    erro = None
    for tentativa in range(1, TENTATIVAS + 1):
        try:
            md5, lidos, linhas = baixa(url, md5_esperado, ch, ini, fim, desloc)
            break
        except Exception as e:                                   # rede cai no meio: tenta de novo
            erro = e
            print(f"tentativa {tentativa} falhou: {type(e).__name__}: {e}", file=sys.stderr, flush=True)
    else:
        raise SystemExit(f"desisti depois de {TENTATIVAS} tentativas: {erro}")
    if md5 != md5_esperado:
        raise SystemExit(f"md5 do fluxo {md5} != publicado {md5_esperado}; nada gravado")
    with open(saida, "w", newline="") as g:
        g.write("\t".join(COLS) + "\n")
        for x in linhas:
            g.write("\t".join(x) + "\n")
    print(f"{saida}\tvariantes_na_janela={len(linhas)}\tlinhas_lidas={lidos}\tmd5_conferido={md5}", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
