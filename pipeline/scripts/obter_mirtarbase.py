#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
obter_mirtarbase.py - deriva o subconjunto do miRTarBase usado no repo.

O dump completo do miRTarBase 10.0 tem ~24 MB e nao e redistribuido: a licenca
da fonte nao esta registrada no repo e o corpus exige "licenca antes de
conteudo". O que fica versionado e o subconjunto dos 5 miRNAs do estudo,
miRNA humano, suporte "Functional MTI", qualquer especie de gene-alvo
(169 linhas, ~19 KB). Este script regenera o subconjunto a partir do dump
completo que o usuario baixou.

Fonte: miRTarBase 10.0 (Huang et al., Nucleic Acids Res 2022; release 10.0).
Citacao obrigatoria. Verifique os termos de uso no site da fonte antes de
redistribuir o dump completo.

Uso:
    python pipeline/scripts/obter_mirtarbase.py --csv caminho/MTI.csv
    python pipeline/scripts/obter_mirtarbase.py --csv caminho/MTI.csv --check
"""
import argparse
import csv
import hashlib
import sys
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
DESTINO = BASE / "data" / "mirtarbase_MTI_hsa5.csv"

MIRNAS = {
    "hsa-miR-16-5p",
    "hsa-miR-93-5p",
    "hsa-let-7i-5p",
    "hsa-miR-106b-3p",
    "hsa-miR-500a-3p",
}


def filtrar(caminho):
    """Linhas do dump com miRNA humano e suporte Functional MTI.

    A especie do gene-alvo NAO e filtrada aqui: o relatorio usa as linhas
    nao-humanas para registrar o que o filtro de especie excluiu. O filtro
    humano->humano da analise continua em
    analise_integrada_cerebro_sangue.alvos_mirtarbase().
    """
    with open(caminho, encoding="utf-8-sig", errors="replace", newline="") as fh:
        leitor = csv.DictReader(fh)
        campos = leitor.fieldnames
        if not campos:
            raise SystemExit(f"[ERRO] CSV sem cabecalho: {caminho}")
        linhas = []
        for row in leitor:
            if ((row.get("miRNA") or "").strip() in MIRNAS
                    and (row.get("Species (miRNA)") or "").strip() == "hsa"
                    and (row.get("Support Type") or "").strip() == "Functional MTI"):
                linhas.append(row)
    return campos, linhas


def escrever(campos, linhas):
    DESTINO.parent.mkdir(parents=True, exist_ok=True)
    with open(DESTINO, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=campos, lineterminator="\n")
        w.writeheader()
        w.writerows(linhas)


def sha256(caminho):
    h = hashlib.sha256()
    with open(caminho, "rb") as fh:
        for bloco in iter(lambda: fh.read(1 << 20), b""):
            h.update(bloco)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", required=True, help="dump completo do miRTarBase")
    ap.add_argument("--check", action="store_true",
                    help="nao grava; falha se o subconjunto versionado divergir")
    args = ap.parse_args()
    origem = Path(args.csv)
    if not origem.exists():
        raise SystemExit(f"[ERRO] dump nao encontrado: {origem}")
    campos, linhas = filtrar(origem)
    if not linhas:
        raise SystemExit("[ERRO] nenhuma linha passou no filtro; confira o dump")
    if args.check:
        if not DESTINO.exists():
            raise SystemExit(f"[ERRO] subconjunto versionado ausente: {DESTINO}")
        atual = DESTINO.read_text(encoding="utf-8")
        # compara sem escrever: monta o texto esperado em memoria
        import io
        buf = io.StringIO()
        w = csv.DictWriter(buf, fieldnames=campos, lineterminator="\n")
        w.writeheader()
        w.writerows(linhas)
        if buf.getvalue() != atual:
            raise SystemExit("[ERRO] subconjunto versionado difere do dump; "
                             "rode sem --check para regerar")
        print(f"[ok] {DESTINO.name}: {len(linhas)} linhas, sha256 {sha256(DESTINO)[:16]}...")
        return 0
    escrever(campos, linhas)
    print(f"[ok] {DESTINO}: {len(linhas)} linhas, "
          f"{DESTINO.stat().st_size} bytes, sha256 {sha256(DESTINO)[:16]}...")
    return 0


if __name__ == "__main__":
    sys.exit(main())
