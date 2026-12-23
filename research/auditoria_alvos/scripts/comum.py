# -*- coding: utf-8 -*-
"""
comum.py — Leitura do GWAS harmonizado (GRCh38) e das tabelas de Küçükali 2025
para a auditoria de alvos (F2′). Sem dependência além de numpy.

O GWAS harmonizado é lido uma vez e guardado em brutos/gwas_h_min.npz
(cromossomo, posição GRCh38, p, beta, EP), um cache derivado e descartável.
As regiões para colocalização são lidas em fluxo, com alelos.
"""
import csv
import gzip
import hashlib
import math
from pathlib import Path

import numpy as np

AQUI = Path(__file__).resolve().parents[1]
RAIZ = AQUI.parents[1]
BRUTOS = AQUI / "brutos"
DADOS = AQUI / "dados"
RESULTADOS = AQUI / "resultados"
GWAS_H = BRUTOS / "32949544-GCST90001389-EFO_1000656.h.tsv.gz"
SHA256_GWAS_H = "f2764609b9b552317efabc33d7162ccbadf6815a22f4ce9d4429e63f396f6b57"
CACHE = BRUTOS / "gwas_h_min.npz"
GWS = 5e-8
JANELA = 1_000_000          # Küçükali: genes a 1 Mb (coordenadas estendidas)


def sha256(caminho):
    h = hashlib.sha256()
    with open(caminho, "rb") as fh:
        for bloco in iter(lambda: fh.read(1 << 20), b""):
            h.update(bloco)
    return h.hexdigest()


def exigir_gwas():
    if not GWAS_H.exists():
        raise SystemExit(f"[ERRO] {GWAS_H} ausente: rode scripts/obter_dados.py")
    return GWAS_H


def _f(x):
    try:
        return float(x)
    except ValueError:
        return math.nan


def carregar_gwas():
    """dict cromossomo(int) -> (pos[int64], p[float64], beta, se), ordenado por
    posição; só autossomos com posição GRCh38 definida (hm_pos)."""
    if CACHE.exists():
        z = np.load(CACHE)
        if str(z["sha"]) == SHA256_GWAS_H:
            return {int(c): (z[f"pos{c}"], z[f"p{c}"], z[f"b{c}"], z[f"s{c}"])
                    for c in range(1, 23) if f"pos{c}" in z}
    if sha256(exigir_gwas()) != SHA256_GWAS_H:
        raise SystemExit("[ERRO] SHA-256 do GWAS harmonizado não confere")
    col = {}
    acc = {c: ([], [], [], []) for c in range(1, 23)}
    with gzip.open(GWAS_H, "rt") as fh:
        cab = fh.readline().rstrip("\n").split("\t")
        col = {n: i for i, n in enumerate(cab)}
        ic, ip = col["hm_chrom"], col["hm_pos"]
        ipv, ib, ise = col["p_value"], col["hm_beta"], col["standard_error"]
        for linha in fh:
            f = linha.rstrip("\n").split("\t")
            c, pos = f[ic], f[ip]
            if not c.isdigit() or pos in ("", "NA"):
                continue
            c = int(c)
            if not 1 <= c <= 22:
                continue
            a = acc[c]
            a[0].append(int(pos))
            a[1].append(_f(f[ipv]))
            a[2].append(_f(f[ib]))
            a[3].append(_f(f[ise]))
    out, salvar = {}, {"sha": np.array(SHA256_GWAS_H)}
    for c, (pos, p, b, s) in acc.items():
        if not pos:
            continue
        pos = np.array(pos, dtype=np.int64)
        o = np.argsort(pos, kind="stable")
        arr = (pos[o], np.array(p)[o], np.array(b)[o], np.array(s)[o])
        out[c] = arr
        for nome, v in zip(("pos", "p", "b", "s"), arr):
            salvar[f"{nome}{c}"] = v
    BRUTOS.mkdir(exist_ok=True)
    np.savez(CACHE, **salvar)
    return out


def carregar_regioes(regioes):
    """regioes: {rotulo: (crom, ini, fim)} em GRCh38. Devolve {rotulo: [dict]}
    com pos, ref (=hm_other_allele), alt (=hm_effect_allele), beta, se, p,
    rsid; uma única passada pelo arquivo."""
    exigir_gwas()
    por_crom = {}
    for rot, (c, a, b) in regioes.items():
        por_crom.setdefault(str(c), []).append((rot, a, b))
    out = {rot: [] for rot in regioes}
    with gzip.open(GWAS_H, "rt") as fh:
        cab = fh.readline().rstrip("\n").split("\t")
        col = {n: i for i, n in enumerate(cab)}
        ic = col["hm_chrom"]
        for linha in fh:
            f = linha.rstrip("\n").split("\t")
            lista = por_crom.get(f[ic])
            if lista is None:
                continue
            pos = f[col["hm_pos"]]
            if pos in ("", "NA"):
                continue
            pos = int(pos)
            for rot, a, b in lista:
                if a <= pos <= b:
                    out[rot].append({
                        "pos": pos, "ref": f[col["hm_other_allele"]],
                        "alt": f[col["hm_effect_allele"]],
                        "beta": _f(f[col["hm_beta"]]),
                        "se": _f(f[col["standard_error"]]),
                        "p": _f(f[col["p_value"]]), "rsid": f[col["hm_rsid"]]})
    return out


def ler_tsv(nome):
    with open(DADOS / nome, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def genes():
    """Linhas da S4 de Küçükali 2025, com coordenadas inteiras."""
    out = []
    for r in ler_tsv("kucukali2025_genes.tsv"):
        r["chr"] = int(r["chr"])
        r["inicio_b38"] = int(r["inicio_b38"])
        r["fim_b38"] = int(r["fim_b38"])
        out.append(r)
    return out
