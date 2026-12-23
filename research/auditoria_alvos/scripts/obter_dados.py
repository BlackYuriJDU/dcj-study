# -*- coding: utf-8 -*-
"""
obter_dados.py — Baixa as entradas da auditoria (F2′) e extrai as tabelas de
Küçükali et al. 2025 para TSV versionado.

Brutos (não versionados, em research/auditoria_alvos/brutos/):
  - suplemento de Küçükali 2025 (CC-BY 4.0), bucket de acesso aberto do PMC;
  - GWAS GCST90001389 harmonizado em GRCh38 pelo GWAS Catalog, MD5 conferido
    contra o md5sum.txt publicado no mesmo diretório.

Versionados (research/auditoria_alvos/dados/):
  - kucukali2025_genes.tsv      (S4: genes com nível de prioridade)
  - kucukali2025_coloc.tsv      (S5, S6, S8: colocalizações com PP.H4 ≥ 0,70)
  - kucukali2025_indices.tsv    (S1: variantes-índice)
  - MANIFESTO.tsv               (URL, data, MD5/SHA-256 de cada bruto)

Uso:  .venv/bin/python -I research/auditoria_alvos/scripts/obter_dados.py
"""
import csv
import datetime
import hashlib
import sys
import time
import urllib.request
import zipfile
from pathlib import Path

AQUI = Path(__file__).resolve().parents[1]
BRUTOS = AQUI / "brutos"
DADOS = AQUI / "dados"

URL_SUPL = ("https://pmc-oa-opendata.s3.amazonaws.com/PMC12404779.1/"
            "awaf032_supplementary_data.zip")
_GWAS_DIR = ("https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/"
             "GCST90001001-GCST90002000/GCST90001389/harmonised/")
ARQ_GWAS_H = "32949544-GCST90001389-EFO_1000656.h.tsv.gz"
XLSX = "brain-2024-01740-File007.xlsx"


def hashes(caminho):
    md5, sha = hashlib.md5(), hashlib.sha256()
    with open(caminho, "rb") as fh:
        for bloco in iter(lambda: fh.read(1 << 20), b""):
            md5.update(bloco)
            sha.update(bloco)
    return md5.hexdigest(), sha.hexdigest()


def baixar(url, destino, tentativas=40):
    """Download com retomada (Range): o FTP do EBI derruba conexões longas."""
    parcial = destino.with_suffix(destino.suffix + ".part")
    for i in range(1, tentativas + 1):
        feito = parcial.stat().st_size if parcial.exists() else 0
        req = urllib.request.Request(url, headers={"Range": f"bytes={feito}-"} if feito else {})
        try:
            with urllib.request.urlopen(req, timeout=120) as r:
                if feito and r.status != 206:
                    feito = 0
                    parcial.unlink()
                with open(parcial, "ab") as fh:
                    while True:
                        bloco = r.read(1 << 20)
                        if not bloco:
                            break
                        fh.write(bloco)
            parcial.rename(destino)
            return
        except urllib.error.HTTPError as e:
            if e.code == 416 and parcial.exists():      # parcial já completo
                parcial.rename(destino)
                return
            erro = e
        except OSError as e:
            erro = e
        print(f"  tentativa {i}: {erro}; retomando", file=sys.stderr)
        time.sleep(min(30, 2 * i))
    raise SystemExit(f"[ERRO] download falhou: {url}")


def md5_publicado(nome):
    with urllib.request.urlopen(_GWAS_DIR + "md5sum.txt", timeout=60) as r:
        for linha in r.read().decode().splitlines():
            h, arq = linha.split()
            if arq == nome:
                return h
    raise SystemExit(f"[ERRO] {nome} ausente do md5sum.txt")


def obter():
    BRUTOS.mkdir(exist_ok=True)
    manifesto = []
    hoje = datetime.date.today().isoformat()

    zip_ = BRUTOS / "awaf032_supplementary_data.zip"
    if not zip_.exists():
        baixar(URL_SUPL, zip_)
    md5, sha = hashes(zip_)
    manifesto.append((zip_.name, URL_SUPL, hoje, md5, sha, "suplemento Küçükali 2025, CC-BY 4.0"))

    gw = BRUTOS / ARQ_GWAS_H
    esperado = md5_publicado(ARQ_GWAS_H)
    if not gw.exists():
        baixar(_GWAS_DIR + ARQ_GWAS_H, gw)
    md5, sha = hashes(gw)
    if md5 != esperado:
        raise SystemExit(f"[ERRO] MD5 do GWAS harmonizado {md5} ≠ publicado {esperado}")
    manifesto.append((gw.name, _GWAS_DIR + ARQ_GWAS_H, hoje, md5, sha,
                      "GWAS sCJD harmonizado GRCh38; MD5 = md5sum.txt do GWAS Catalog"))
    return manifesto


def _linhas(ws):
    return [r for r in ws.iter_rows(values_only=True)][2:]


def extrair():
    import openpyxl
    with zipfile.ZipFile(BRUTOS / "awaf032_supplementary_data.zip") as z:
        with z.open(XLSX) as fh:
            wb = openpyxl.load_workbook(fh, read_only=True, data_only=True)
            s4 = _linhas(wb["S4-GenePrioritization_Results"])
            s1 = _linhas(wb["S1-IndexVariant_Annotation"])
            colocs = []
            for aba, tipo in (("S5-eQTL-GWAS_coloc", "eQTL"),
                              ("S6-cteQTL-GWAS_coloc", "ct-eQTL"),
                              ("S8-pQTL-GWAS_coloc", "pQTL")):
                linhas = _linhas(wb[aba])
                for r in linhas[1:]:
                    if r[0] is None:
                        continue
                    colocs.append((tipo, r[1].strip(), r[2], r[3], r[4], *r[5:10], r[10], r[11], r[12]))
    DADOS.mkdir(exist_ok=True)

    cab4 = s4[0]
    idx = {n: i for i, n in enumerate(cab4)}
    with open(DADOS / "kucukali2025_genes.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["gene", "ensg", "chr", "inicio_b38", "fim_b38", "tipo_gene",
                    "grupo_p_gwas", "locus", "locus_no", "tipo_locus", "score", "tier"])
        for r in s4[1:]:
            if r[0] is None:
                continue
            w.writerow([r[idx["Gene"]], r[idx["ENSG ID"]], r[idx["Gene CHR"]],
                        r[idx["Gene Start"]], r[idx["Gene End"]], r[idx["Gene Type Group"]],
                        r[idx["Gene GWAS P Group"]], r[idx["Locus Name"]], r[idx["Locus No"]],
                        r[idx["Locus Type"]], r[idx["Scoregene"]],
                        r[idx["Gene Prioritization Tier"]] or "-"])

    with open(DADOS / "kucukali2025_coloc.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["tipo_qtl", "catalogo", "gene", "ensg", "n_variantes",
                    "pp_h0", "pp_h1", "pp_h2", "pp_h3", "pp_h4", "locus", "locus_no", "tipo_locus"])
        for r in colocs:
            w.writerow(r)

    with open(DADOS / "kucukali2025_indices.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["rsid", "chr", "pos_b38", "ref", "alt", "gene_proximo", "locus", "locus_no",
                    "tipo_locus", "p_gwas", "alelo_efeito", "outro_alelo", "or_ic95", "alelo_risco"])
        for r in s1[1:]:
            if r[0] is None:
                continue
            w.writerow([r[0], r[1], r[2], r[3], r[4], r[5], r[9], r[10], r[11], r[12],
                        r[13], r[14], r[15], r[18]])


def main():
    manifesto = obter()
    extrair()
    with open(DADOS / "MANIFESTO.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["arquivo", "url", "data", "md5", "sha256", "nota"])
        w.writerows(manifesto)
    for f in sorted(DADOS.glob("*.tsv")):
        print(f"{f.name}\t{hashes(f)[1]}")


if __name__ == "__main__":
    main()
