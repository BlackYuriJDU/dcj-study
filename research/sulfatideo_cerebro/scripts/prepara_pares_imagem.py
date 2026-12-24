#!/usr/bin/env python3
"""Junta, por locus, a sCJD, o sulfatídeo total e os seis traços de imagem numa tabela pequena e versionada
(`dados/pares_imagem_*.tsv.gz`), para que H8a, H8b e H8c possam ser refeitas sem rede (EMENDAS.md, emenda 5).

Os alelos seguem o alelo de efeito da sCJD. Entram as SNVs da janela com sCJD e sulfatídeo; onde um traço de imagem não
tem a variante, as colunas dele ficam vazias. A imagem está em GRCh38: casa primeiro pelo rsID e, se não der, pela posição
convertida com o deslocamento do vizinho casado mais próximo, sempre conferindo os alelos. `maf_scjd` é a frequência que o
arquivo da sCJD publica, que é a do alelo menor (CORRECOES.md); serve para achar as palindrômicas ambíguas, não para orientar.

Uso: .venv/bin/python -I prepara_pares_imagem.py <GCST90001389_buildGRCh37.tsv.gz> <GCST90025214_buildGRCh37.tsv.gz> <dir de saída>
Precisa de rede (FTP do EBI, índice tabix remoto).
"""
import bisect
import csv
import gzip
import hashlib
import subprocess
import sys
import tempfile
import time
import zlib
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pysam

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "sulfatideo_gal3st1" / "scripts"))
from prepara_pares import casa, grava  # noqa: E402

# locus: cromossomo, janela GRCh37 (PRE_REGISTRO.md, seção 4) e deslocamento aproximado para o GRCh38
JANELAS = {"gal3st1": ("22", 30_700_000, 31_200_000, -395_987), "ugt8": ("4", 115_200_000, 115_750_000, -921_156),
           "fads": ("11", 61_350_000, 61_850_000, 232_528), "prnp": ("20", 4_400_000, 4_950_000, 19_354)}
TRACOS = ("GCST90004385", "GCST90004329", "GCST90004330", "GCST90004345", "GCST90004063", "GCST90004230")
BASE = "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90004001-GCST90005000"
FOLGA = 5_000


def insiste(f, vezes=8):
    for t in range(vezes):
        try:
            return f()
        except Exception as e:  # o FTP do EBI corta conexões
            erro = e
            time.sleep(1 + t)
    raise SystemExit(f"sem resposta do EBI: {erro!r}")


def pega(url, *extra):
    b = subprocess.run(["curl", "-sf", "-m", "90", *extra, url], capture_output=True, check=True).stdout
    assert b
    return b


def baixa(g, pasta):
    """{locus: linhas} e proveniência; o índice tem de bater com o MD5 publicado."""
    u = f"{BASE}/{g}/harmonised/{g}.h.tsv.gz"
    md5 = {n: h for h, n in (x.split() for x in insiste(lambda: pega(f"{BASE}/{g}/harmonised/md5sum.txt")).decode().splitlines())}
    idx = Path(pasta) / f"{g}.tbi"

    def indice():
        idx.write_bytes(pega(u + ".tbi"))
        assert hashlib.md5(idx.read_bytes()).hexdigest() == md5[f"{g}.h.tsv.gz.tbi"]
    insiste(indice)
    cab = insiste(lambda: zlib.decompressobj(31).decompress(pega(u, "-r", "0-20000")).decode().split("\n")[0]).split("\t")
    janelas = {n: insiste(lambda: [dict(zip(cab, x.split("\t"))) for x in pysam.TabixFile(u, index=str(idx)).fetch(
        c, i + d - FOLGA, f + d + FOLGA)]) for n, (c, i, f, d) in JANELAS.items()}
    return janelas, (g, md5[f"{g}.h.tsv.gz"], md5[f"{g}.h.tsv.gz.tbi"], *(str(len(janelas[n])) for n in JANELAS))


def le_janelas(arq):
    por_chr = {v[0]: n for n, v in JANELAS.items()}
    saida = {n: [] for n in JANELAS}
    with gzip.open(arq, "rt") as f:
        r = csv.reader(f, delimiter="\t")
        cab = next(r)
        ic, ip = cab.index("chromosome"), cab.index("base_pair_location")
        for x in r:
            n = por_chr.get(x[ic])
            if n and JANELAS[n][1] <= int(x[ip]) <= JANELAS[n][2]:
                saida[n].append(dict(zip(cab, x)))
    return saida


def troca(beta, s):
    return beta if s > 0 else beta[1:] if beta.startswith("-") else "-" + beta


def acha(cands, ea, oa):
    for y in cands:
        s = casa(ea, oa, y["effect_allele"].upper(), y["other_allele"].upper())
        if s and y["beta"] not in ("", "NA") and y["standard_error"] not in ("", "NA"):
            return y, s
    return None, 0


def casa_imagem(linhas, imagem):
    """[(linha da imagem, sinal) ou (None, 0)] para cada linha da sCJD, por rsID e depois por posição."""
    por_rs, por_pos = {}, {}
    for y in imagem:
        por_pos.setdefault(int(y["base_pair_location"]), []).append(y)
        for k in {y.get("rsid", ""), y["variant_id"]}:
            if k.startswith("rs"):
                por_rs.setdefault(k, []).append(y)
    saida = [acha(por_rs.get(x["rsid"], []), x["ea"], x["oa"]) if x["rsid"] else (None, 0) for x in linhas]
    ancoras = sorted((x["pos37"], int(y["base_pair_location"]) - x["pos37"]) for x, (y, _) in zip(linhas, saida) if y)
    pos = [a for a, _ in ancoras]
    for k, x in enumerate(linhas):
        if saida[k][0] is None:
            i = bisect.bisect(pos, x["pos37"])
            _, d = min(ancoras[max(0, i - 1):i + 1], key=lambda a: abs(a[0] - x["pos37"]))
            saida[k] = acha(por_pos.get(x["pos37"] + d, []), x["ea"], x["oa"])
    return saida


def main(gwas, sulfatideo, saida):
    saida = Path(saida)
    scjd, sulf = le_janelas(gwas), le_janelas(sulfatideo)
    with tempfile.TemporaryDirectory() as tmp:
        with ThreadPoolExecutor(3) as ex:
            img = dict(zip(TRACOS, ex.map(lambda g: baixa(g, tmp), TRACOS)))
    prov = [["acesso", "md5_arquivo_ebi", "md5_indice_ebi", *(f"linhas_{n}" for n in JANELAS)], *(list(img[g][1]) for g in TRACOS)]
    resumo = [["locus", "variantes", *(f"com_{g}" for g in TRACOS), "sha256"]]
    for n in JANELAS:
        por_pos = {}
        for y in sulf[n]:
            por_pos.setdefault(y["base_pair_location"], []).append(y)
        linhas = []
        for d in scjd[n]:
            ea, oa = d["effect_allele"].upper(), d["other_allele"].upper()
            if len(ea) != 1 or len(oa) != 1 or not d["beta"] or not d["standard_error"]:
                continue
            y, s = acha(por_pos.get(d["base_pair_location"], []), ea, oa)
            if y:
                rs = y["variant_id"].strip('"')
                linhas.append({"rsid": rs if rs.startswith("rs") else "", "pos37": int(d["base_pair_location"]), "ea": ea, "oa": oa,
                               "fixas": [d["effect_allele_frequency"], d["beta"], d["standard_error"], d["p_value"], troca(y["beta"], s), y["standard_error"], y["p_value"]]})
        linhas.sort(key=lambda x: x["pos37"])
        cols = [casa_imagem(linhas, img[g][0][n]) for g in TRACOS]
        cab = ["rsid", "pos37", "ea", "oa", "maf_scjd", "beta_scjd", "se_scjd", "p_scjd", "beta_total", "se_total", "p_total",
               *(f"{q}_{g}" for g in TRACOS for q in ("beta", "se"))]
        corpo = [[x["rsid"], str(x["pos37"]), x["ea"], x["oa"], *x["fixas"],
                  *(v for c in cols for v in ((troca(c[k][0]["beta"], c[k][1]), c[k][0]["standard_error"]) if c[k][0] else ("", "")))]
                 for k, x in enumerate(linhas)]
        arq = saida / f"pares_imagem_{n}.tsv.gz"
        grava(arq, [cab, *corpo])
        resumo.append([n, str(len(linhas)), *(str(sum(1 for y, _ in c if y)) for c in cols), hashlib.sha256(arq.read_bytes()).hexdigest()])
        print("\t".join(resumo[-1]), flush=True)
    texto = ["# GWAS de imagem: Smith e col. 2021, arquivos harmonizados (GRCh38) no FTP do EBI, lidos por índice tabix remoto",
             "# O MD5 do índice foi conferido; o do arquivo é o publicado (não conferido: só as janelas foram lidas)",
             *("\t".join(x) for x in prov), "", *("\t".join(x) for x in resumo)]
    (saida / "proveniencia_imagem.tsv").write_text("\n".join(texto) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main(*sys.argv[1:])
