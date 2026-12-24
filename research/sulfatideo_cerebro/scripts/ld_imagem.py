#!/usr/bin/env python3
"""Dosagens de 503 europeus do 1000 Genomas fase 3 (GRCh37) para as variantes de `dados/pares_imagem_<locus>.tsv.gz`,
no mesmo formato de `../sulfatideo_gal3st1/dados/ld_1000g_eur_gal3st1.tsv.gz` (EMENDAS.md, emenda 5).

Uso: .venv/bin/python -I ld_imagem.py <ugt8|fads>     (rede: FTP do 1000 Genomas, tabix remoto)
"""
import csv
import gzip
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import pysam

AQUI = Path(__file__).resolve().parent
sys.path[:0] = [str(AQUI), str(AQUI.parents[1] / "sulfatideo_gal3st1" / "scripts")]
from prepara_pares import grava  # noqa: E402
from prepara_pares_imagem import JANELAS, insiste  # noqa: E402

BASE = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/"
PASSO = 25_000


def main(locus):
    dados = AQUI.parent / "dados"
    ch, ini, fim, _ = JANELAS[locus]
    with gzip.open(dados / f"pares_imagem_{locus}.tsv.gz", "rt") as f:
        quero = {(int(r["pos37"]), frozenset((r["ea"], r["oa"]))) for r in csv.DictReader(f, delimiter="\t")}
    painel = insiste(lambda: subprocess.run(["curl", "-sf", "-m", "60", BASE + "integrated_call_samples_v3.20130502.ALL.panel"],
                                            capture_output=True, check=True).stdout.decode())
    eur = {x.split("\t")[0] for x in painel.splitlines()[1:] if x.split("\t")[2] == "EUR"}
    assert len(eur) == 503
    u = f"{BASE}ALL.chr{ch}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"
    saida = {}
    with tempfile.TemporaryDirectory() as tmp:
        idx = Path(tmp) / "i.tbi"
        insiste(lambda: subprocess.run(["curl", "-sf", "-m", "60", "-o", str(idx), u + ".tbi"], check=True))
        cab = insiste(lambda: list(pysam.TabixFile(u, index=str(idx)).header))[-1].split("\t")
        cols = [i for i, s in enumerate(cab) if s in eur]
        assert len(cols) == 503

        def pedaco(a):
            achadas = {}
            for linha in pysam.TabixFile(u, index=str(idx)).fetch(ch, a, min(a + PASSO, fim)):
                c = linha.split("\t", 5)
                if len(c[3]) == len(c[4]) == 1 and (int(c[1]), frozenset((c[3], c[4]))) in quero:
                    x = linha.split("\t")
                    d = "".join(str(x[i][:3].count("1")) for i in cols)
                    achadas[int(c[1])] = (c[1], c[3], c[4], f"{sum(map(int, d)) / 1006:.5f}", d)
            return achadas
        for a in range(ini - 1, fim, PASSO):
            t = time.time()
            saida.update(insiste(lambda: pedaco(a)))
            print(locus, a, len(saida), f"{time.time() - t:.0f}s", flush=True)
    linhas = [[f"# fonte={u}"], [f"# superpop=EUR n=503; só variantes de pares_imagem_{locus}.tsv.gz"],
              ["pos_b37", "ref", "alt", "freq_alt_eur", "dosagens"], *(list(saida[p]) for p in sorted(saida))]
    grava(dados / f"ld_1000g_eur_{locus}.tsv.gz", linhas)
    print(locus, len(saida), "de", len(quero))


if __name__ == "__main__":
    main(sys.argv[1])
