#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
obter_ld_1000g.py — Genótipos de referência (1000 Genomes phase 3, 503
indivíduos EUR) para as variantes harmonizadas de STX6 (issue #10).

O GWAS GCST90001389 não deposita LD da própria amostra. Para o SuSiE-RSS e o
coloc.susie usamos um painel de REFERÊNCIA; este script recorta, por tabix
remoto, a região de STX6 do VCF oficial do 1000 Genomes (GRCh37, a mesma
build da entrada harmonizada) e grava a dosagem do alelo ALT da nossa entrada
(0/1/2) por indivíduo EUR para cada variante casada pelos DOIS alelos.

Regras de casamento (mesmas da harmonização GWAS × eQTL):
- mesma posição GRCh37 e o par {REF, ALT} da entrada presente no registro do
  VCF (registros multialélicos: só o alelo pedido conta; os outros alelos
  contam como "não ALT");
- REF/ALT trocados em relação ao VCF: a dosagem é 2 − dosagem do ALT do VCF;
- palindrômicas (A/T, C/G) são casadas pela orientação literal — a mesma
  suposição de fita direta da análise principal (ver relatório);
- sem registro compatível, ou monomórfica nos 503 europeus: a variante fica
  fora do LD e é reportada.

Saída: pipeline/data/ld_1000g_eur_stx6.tsv.gz (versionada, ~100 KB).
Colunas: pos_b37, ref, alt, id_1000g, freq_alt_eur, dosagens (string de
dígitos 0/1/2 na ordem das amostras EUR do painel, listadas no cabeçalho).
O LD (correlação de Pearson das dosagens) é calculado por quem lê o arquivo
(pipeline/lib/susie_rss.py: `ld_de_dosagens`), nunca guardado pronto.

Uso: .venv/bin/python pipeline/scripts/obter_ld_1000g.py
Requer rede e pysam (tabix remoto). Os dados do 1000 Genomes são abertos
(IGSR, sem restrição de uso; citar The 1000 Genomes Project Consortium 2015).
"""
import csv
import gzip
import hashlib
import io
import os
import sys
import tempfile
import urllib.request
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
DATA = BASE / "data"
ENTRADA = DATA / "stx6_crosscheck_input.tsv"
SAIDA = DATA / "ld_1000g_eur_stx6.tsv.gz"

URL_FTP = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/"
VCF = URL_FTP + ("ALL.chr1.phase3_shapeit2_mvncall_integrated_v5b."
                 "20130502.genotypes.vcf.gz")
PAINEL = URL_FTP + "integrated_call_samples_v3.20130502.ALL.panel"
SUPERPOP = "EUR"


def amostras_eur():
    with urllib.request.urlopen(PAINEL, timeout=120) as r:
        linhas = r.read().decode().splitlines()
    out = [l.split("\t")[0] for l in linhas[1:]
           if len(l.split("\t")) > 2 and l.split("\t")[2] == SUPERPOP]
    return out


def ler_entrada():
    with ENTRADA.open(encoding="utf-8") as fh:
        return [(int(r["pos_b37"]), r["ref"], r["alt"])
                for r in csv.DictReader(fh, delimiter="\t")]


def dosagem(gt, idx_alelo):
    if gt is None or None in gt or len(gt) != 2:
        return None
    return sum(1 for a in gt if a == idx_alelo)


def main():
    import pysam  # só aqui: o resto do pipeline não depende de pysam
    eur = amostras_eur()
    variantes = ler_entrada()
    pos_min = min(p for p, _, _ in variantes)
    pos_max = max(p for p, _, _ in variantes)
    # htslib grava o .tbi no diretório corrente: trabalhar num diretório
    # temporário privado, fora do repo, e voltar antes de apagá-lo
    cwd = os.getcwd()
    with tempfile.TemporaryDirectory(prefix="dcj_1000g_") as tmp:
        os.chdir(tmp)
        try:
            vcf = pysam.VariantFile(VCF)
            vcf.subset_samples(eur)
            ordem = list(vcf.header.samples)
            por_pos = {}
            for rec in vcf.fetch("1", pos_min - 1, pos_max + 1):
                por_pos.setdefault(rec.pos, []).append(rec)
        finally:
            os.chdir(cwd)

    linhas, faltam, trocadas = [], [], 0
    for pos, ref, alt in variantes:
        achou = None
        for rec in por_pos.get(pos, []):
            alelos = (rec.ref,) + tuple(rec.alts or ())
            if rec.ref == ref and alt in alelos[1:]:
                achou = (rec, alelos.index(alt), False)
            elif rec.ref == alt and ref in alelos[1:] and len(alelos) == 2:
                achou = (rec, 1, True)
            if achou:
                break
        if not achou:
            faltam.append((pos, ref, alt))
            continue
        rec, idx, troca = achou
        ds = []
        for s in ordem:
            d = dosagem(rec.samples[s]["GT"], idx)
            if d is None:
                break
            ds.append(2 - d if troca else d)
        if len(ds) != len(ordem):
            faltam.append((pos, ref, alt))
            continue
        if len(set(ds)) == 1:
            faltam.append((pos, ref, alt))      # monomórfica: LD indefinido
            continue
        trocadas += troca
        linhas.append((pos, ref, alt, rec.id or ".",
                       sum(ds) / (2 * len(ds)), "".join(map(str, ds))))

    # mtime=0 e nome vazio: o .gz é byte a byte reprodutível. Monta o .gz em
    # memória, grava num temporário ÚNICO ao lado (duas execuções não se
    # atropelam) e só então substitui o arquivo versionado; o SHA-256
    # impresso é o dos bytes gravados por esta execução.
    buf = io.BytesIO()
    with gzip.GzipFile(filename="", mode="wb", fileobj=buf, compresslevel=9,
                       mtime=0) as gz, io.TextIOWrapper(gz, encoding="utf-8") as fh:
        fh.write(f"# fonte={VCF}\n# superpop={SUPERPOP} n={len(ordem)}\n")
        fh.write("# amostras=" + ",".join(ordem) + "\n")
        fh.write("pos_b37\tref\talt\tid_1000g\tfreq_alt_eur\tdosagens\n")
        for pos, ref, alt, rid, f, ds in linhas:
            fh.write(f"{pos}\t{ref}\t{alt}\t{rid}\t{f:.6f}\t{ds}\n")
    dados = buf.getvalue()
    fd, parcial = tempfile.mkstemp(prefix=SAIDA.name + ".", suffix=".part",
                                   dir=SAIDA.parent)
    try:
        with os.fdopen(fd, "wb") as bruto:
            bruto.write(dados)
        os.replace(parcial, SAIDA)
    except BaseException:
        Path(parcial).unlink(missing_ok=True)
        raise
    sha = hashlib.sha256(dados).hexdigest()
    print(f"amostras EUR: {len(ordem)} · variantes casadas: {len(linhas)}/"
          f"{len(variantes)} (REF/ALT trocados no VCF: {trocadas})")
    for f in faltam:
        print("sem genótipo de referência utilizável:", *f)
    print(f"gravado {SAIDA.relative_to(BASE.parent)} sha256={sha}")


if __name__ == "__main__":
    sys.exit(main())
