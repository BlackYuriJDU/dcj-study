#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
obter_eqtl_gene.py — Baixa do eQTL Catalogue (tabix remoto) os eQTL de um gene
nos MESMOS cinco datasets cerebrais, na MESMA janela e no MESMO formato dos
caches de STX6, e grava os caches e a proveniência do gene.

    python pipeline/scripts/obter_eqtl_gene.py KIAA1614

Issue #13: o sinal do GWAS no 1q25 colocaliza com STX6 e, segundo o Open
Targets, também com KIAA1614. A colocalização de KIAA1614 tem de usar o mesmo
pipeline, então os dados vêm da mesma fonte e passam pelo mesmo filtro, só com
outro molecular_trait_id.

Precisa de rede e de pysam (roda no GitHub Actions: o ftp.ebi.ac.uk recusa a
conexão no ambiente de chat). Os tamanhos amostrais e os identificadores dos
datasets vêm da proveniência de STX6, que já foi conferida contra a metadata
oficial do eQTL Catalogue r8.
"""
import datetime
import os
import shutil
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "lib"))
import fontes_qtl as F  # noqa: E402

TENTATIVAS = 4


def consultar_com_retentativa(reg, espera=15):
    """Leitura remota com novas tentativas: o tabix sobre HTTPS do EBI falha
    às vezes no meio do arquivo ("iteration failed"). Cada tentativa reabre o
    arquivo e lê a janela inteira de novo; nada parcial é gravado."""
    import time
    for i in range(1, TENTATIVAS + 1):
        try:
            return F._consultar_remoto(reg)
        except (OSError, ValueError) as erro:
            if i == TENTATIVAS:
                raise
            print(f"[aviso] {reg['dataset_id']}: tentativa {i} falhou "
                  f"({type(erro).__name__}: {erro}); nova tentativa em "
                  f"{espera * i} s")
            time.sleep(espera * i)


COLUNAS = ["study_id", "dataset_id", "estudo", "rotulo", "tecido",
           "quant_method", "n_amostras", "arquivo", "linhas", "sha256"]


def cabecalho(gene, gene_id, meta_stx6):
    hoje = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d")
    run = os.environ.get("GITHUB_RUN_ID", "local")
    return [
        f"# Proveniência dos caches de eQTL de {gene} "
        f"(pipeline/data/eqtl_*_{gene.lower()}.tsv)",
        "# fonte: eQTL Catalogue (https://www.ebi.ac.uk/eqtl/), sumstats em "
        f"{F.URL_BASE}/",
        f"# release: {meta_stx6.get('release')}",
        f"# metadata_repositorio: {meta_stx6.get('metadata_repositorio')}",
        f"# metadata_arquivo: {meta_stx6.get('metadata_arquivo')}",
        f"# metadata_commit: {meta_stx6.get('metadata_commit')}",
        "# n_amostras: os mesmos da proveniência de STX6 (mesmos datasets)",
        f"# janela_b38: chr1:{F.JANELA_B38[0]}-{F.JANELA_B38[1]} "
        "(a mesma dos caches de STX6)",
        f"# filtro_ge: molecular_trait_id == {gene_id} ({gene}), "
        "arquivo <dataset>.all.tsv.gz",
        f"# data_obtencao_ge: {hoje} (GitHub Actions, run {run})",
        "# colunas_cache_ge: pos_b38, ref, alt, rsid, pvalue, beta, se, maf "
        "(efeito = ALT)",
    ]


def main() -> int:
    if len(sys.argv) != 2 or sys.argv[1] not in F.GENES or sys.argv[1] == "STX6":
        print("uso: obter_eqtl_gene.py <GENE>, GENE em "
              + ", ".join(g for g in F.GENES if g != "STX6"), file=sys.stderr)
        return 2
    gene = sys.argv[1]
    gene_id, destino = F.GENES[gene]
    meta, regs = F.carregar_proveniencia("STX6")
    regs = [r for r in regs if r["quant_method"] == "ge"]
    linhas_tsv = cabecalho(gene, gene_id, meta) + ["\t".join(COLUNAS)]
    aqui = Path.cwd()
    # Tudo é baixado e conferido numa área temporária; os caches e a
    # proveniência ativos só são trocados depois que o conjunto inteiro deu
    # certo. Uma falha no meio deixa o conjunto anterior intacto.
    area = Path(tempfile.mkdtemp(prefix="eqtl_"))
    novos = []
    os.chdir(tempfile.mkdtemp(prefix="tbi_"))   # os .tbi ficam fora do repo
    try:
        for r in regs:
            r = dict(r, gene=gene)
            texto = consultar_com_retentativa(r)
            dados = texto.encode("utf-8")
            cache = area / F.nome_cache(r)
            cache.write_bytes(dados)
            novos.append(cache)
            n = len(texto.splitlines())
            sha = F.sha256_arquivo(cache)
            print(f"{r['dataset_id']} {r['rotulo']:<20} n={r['n_amostras']:<4} "
                  f"linhas={n:<5} sha256={sha[:12]}…")
            if n == 0:
                print(f"[aviso] {r['dataset_id']}: nenhum par de {gene} na janela")
            r.update(arquivo=cache.name, linhas=n, sha256=sha)
            linhas_tsv.append("\t".join(str(r[c]) for c in COLUNAS))
    finally:
        os.chdir(aqui)
    for cache in novos:                         # troca só no fim
        shutil.move(str(cache), str(F.DATA / cache.name))
    destino.write_text("\n".join(linhas_tsv) + "\n", encoding="utf-8")
    print(f"[ok] {destino}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
