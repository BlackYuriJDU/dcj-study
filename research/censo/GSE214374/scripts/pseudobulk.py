#!/usr/bin/env python3
"""Censo PR 3b — GSE214374: pseudobulk por doador a partir do tar processado do depositante.

Uso: .venv/bin/python -I research/censo/GSE214374/scripts/pseudobulk.py <caminho do tar.gz>

O tar (69 MB) não é versionado. Este script confere o sha256 dele contra o
dados/MANIFESTO.tsv, lê o tar sem extrair, liga núcleo a doador pela coluna `sample`
dos metadados por núcleo (regra 2 do plano), soma as contagens de todos os núcleos
de cada doador (unidade = doador; regra 3: nenhum filtro) e grava:

- dados/GSE214374_pseudobulk_contagens.tsv.gz: genes × 26 doadores, contagens inteiras;
  é a entrada do primário e do teste;
- resultados/nucleos_por_doador.tsv: núcleos por doador e por sub-biblioteca, poços da
  1ª rodada observados nos núcleos e o `Well location` do manifesto (descritivo).

A soma é feita por duas rotas independentes (leitura própria do Matrix Market com
numpy; scipy.io.mmread), que precisam dar o mesmo resultado.
"""
import collections
import csv
import gzip
import hashlib
import io
import json
import sys
import tarfile
from pathlib import Path

import numpy as np
from scipy.io import mmread

BASE = Path(__file__).resolve().parents[1]
DADOS = BASE / "dados"
RES = BASE / "resultados"
NOME_TAR = "GSE214374_processed_data_files.tar.gz"
SAIDA = DADOS / "GSE214374_pseudobulk_contagens.tsv.gz"
NUCLEOS = RES / "nucleos_por_doador.tsv"
ESTRUTURA = RES / "estrutura_tar.json"
SUBLIBS = ["s1", "s2", "s3", "s4", "s5", "s6"]


def sha_arquivo(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for bloco in iter(lambda: fh.read(1 << 20), b""):
            h.update(bloco)
    return h.hexdigest()


def manifesto_tsv():
    with open(DADOS / "MANIFESTO.tsv", newline="", encoding="utf-8") as fh:
        return {r["arquivo"]: r for r in csv.DictReader(fh, delimiter="\t")}


def manifesto_amostras():
    txt = gzip.decompress((DADOS / "GSE214374_sample_manifest.csv.gz").read_bytes()).decode("utf-8-sig")
    return list(csv.DictReader(io.StringIO(txt)))


def grupo_curto(g):
    return {"Post-mortem sCJD": "pm_sCJD", "Post-mortem control": "pm_controle",
            "Biopsy sCJD": "biopsia_sCJD", "Biopsy control": "biopsia_controle"}[g]


def ordem_doadores(amostras):
    """Ordem fixa das colunas: post-mortem sCJD, post-mortem controle, biópsias; Sample ID crescente."""
    chave = {"pm_sCJD": 0, "pm_controle": 1, "biopsia_sCJD": 2, "biopsia_controle": 3}
    return sorted(amostras, key=lambda a: (chave[grupo_curto(a["Experimental group"])], a["Sample ID"]))


def le_mtx_rota1(b):
    """Matrix Market coordinate integer: (linhas, colunas, nnz, linha, coluna, valor), 1-indexado."""
    corpo = b.split(b"\n")
    i = 0
    while corpo[i].startswith(b"%"):
        i += 1
    nr, nc, nnz = map(int, corpo[i].split())
    dados = np.array(b"\n".join(corpo[i + 1:]).split(), dtype=np.int64)
    assert dados.size == 3 * nnz, "nnz não confere"
    dados = dados.reshape(nnz, 3)
    return nr, nc, nnz, dados[:, 0], dados[:, 1], dados[:, 2]


def le_tar(caminho):
    arquivos = collections.defaultdict(dict)
    with tarfile.open(caminho, "r:gz") as tf:
        for m in tf:
            if not m.isfile():
                raise SystemExit(f"entrada inesperada no tar: {m.name}")
            doador, tipo = m.name.split("_", 1)
            if tipo not in ("cell_metadata.csv", "DGE.mtx", "genes.csv") or "/" in m.name:
                raise SystemExit(f"entrada inesperada no tar: {m.name}")
            arquivos[doador][tipo] = tf.extractfile(m).read()
    return arquivos


def processa(caminho):
    esperado = manifesto_tsv()[NOME_TAR]
    obtido = sha_arquivo(caminho)
    if obtido != esperado["sha256"] or Path(caminho).stat().st_size != int(esperado["bytes"]):
        raise SystemExit(f"sha256 ou tamanho do tar não confere ({obtido})")
    amostras = ordem_doadores(manifesto_amostras())
    arquivos = le_tar(caminho)
    ids_manifesto = [a["Sample ID"] for a in amostras]
    if sorted(arquivos) != sorted(ids_manifesto):
        raise SystemExit("doadores do tar diferem dos do manifesto")

    genes_csv = {d: arquivos[d]["genes.csv"] for d in arquivos}
    if len(set(genes_csv.values())) != 1:
        raise SystemExit("genes.csv difere entre doadores")
    linhas_genes = list(csv.reader(io.StringIO(next(iter(genes_csv.values())).decode("utf-8"))))
    assert linhas_genes[0] == ["gene_id", "gene_name", "genome"]
    genes = linhas_genes[1:]
    ng = len(genes)
    assert len({g[0] for g in genes}) == ng

    cont = np.zeros((ng, len(amostras)), dtype=np.int64)
    nucleos = []
    colunas_meta = set()
    for k, a in enumerate(amostras):
        d = a["Sample ID"]
        meta = list(csv.DictReader(io.StringIO(arquivos[d]["cell_metadata.csv"].decode("utf-8"))))
        colunas_meta.add(tuple(meta[0].keys()))
        amostra_col = {r["sample"] for r in meta}
        if amostra_col != {d}:          # regra 2: a coluna `sample` liga o núcleo ao doador
            raise SystemExit(f"{d}: coluna sample = {sorted(amostra_col)}")
        b = arquivos[d]["DGE.mtx"]
        assert b.startswith(b"%%MatrixMarket matrix coordinate integer general")
        nr, nc, nnz, li, co, va = le_mtx_rota1(b)
        assert nr == len(meta) and nc == ng
        rota1 = np.bincount(co - 1, weights=va, minlength=ng)
        m2 = mmread(io.BytesIO(b), spmatrix=False).tocsr()
        rota2 = np.asarray(m2.sum(axis=0)).ravel()
        if not (np.array_equal(rota1, rota2) and np.all(rota1 == np.round(rota1))):
            raise SystemExit(f"{d}: as duas rotas do pseudobulk divergem")
        cont[:, k] = rota1.astype(np.int64)
        # coerência por núcleo: soma da linha = tscp_count; genes > 0 = gene_count
        soma_linha = np.asarray(m2.sum(axis=1)).ravel()
        zeros_explicitos = int((m2.data == 0).sum())   # entradas "0" gravadas no arquivo; não mudam a soma
        m2.eliminate_zeros()
        genes_linha = np.diff(m2.indptr)
        tscp = np.array([float(r["tscp_count"]) for r in meta])
        gcount = np.array([int(r["gene_count"]) for r in meta])
        sub = collections.Counter(r["bc_wells"].split("__")[1] for r in meta)
        assert set(sub) <= set(SUBLIBS)
        bc1 = sorted({r["bc1_well"] for r in meta}, key=lambda w: (w[0], int(w[1:])))
        nucleos.append({
            "doador": d, "grupo": grupo_curto(a["Experimental group"]), "n_nucleos": len(meta),
            **{f"nucleos_{s}": sub.get(s, 0) for s in SUBLIBS},
            "pocos_bc1_nucleos": ";".join(bc1), "n_pocos_bc1_nucleos": len(bc1),
            "well_location_manifesto": a["Well location"].strip(),
            "contagens_totais": int(rota1.sum()), "genes_detectados": int((rota1 > 0).sum()),
            "nucleos_soma_igual_tscp": int(np.sum(soma_linha == tscp)),
            "nucleos_genes_igual_gene_count": int(np.sum(genes_linha == gcount)),
            "nnz": nnz, "zeros_explicitos": zeros_explicitos,
        })
    assert len(colunas_meta) == 1
    estrutura = {
        "tar_sha256": obtido, "n_arquivos": sum(len(v) for v in arquivos.values()),
        "arquivos_por_doador": ["cell_metadata.csv", "DGE.mtx", "genes.csv"],
        "colunas_metadados_por_nucleo": list(next(iter(colunas_meta))),
        "rotulo_tipo_celular_por_nucleo": False,
        "genes_csv_sha256": hashlib.sha256(next(iter(genes_csv.values()))).hexdigest(),
        "genes_csv_identico_nos_26": True, "n_genes": ng,
        "mtx_formato": "MatrixMarket coordinate integer general; linhas = núcleos, colunas = genes",
        "ligacao_nucleo_doador": "coluna sample dos metadados por núcleo (regra 2 do plano, 1ª opção)",
        "n_nucleos": sum(n["n_nucleos"] for n in nucleos),
    }
    return amostras, genes, cont, nucleos, obtido, estrutura


def grava(amostras, genes, cont, nucleos, estrutura):
    buf = io.StringIO()
    w = csv.writer(buf, delimiter="\t", lineterminator="\n")
    w.writerow(["gene_id", "gene_name"] + [a["Sample ID"] for a in amostras])
    for (gid, nome, _), linha in zip(genes, cont):
        w.writerow([gid, nome] + [str(int(v)) for v in linha])
    with open(SAIDA, "wb") as fh:   # gzip determinístico (sem data nem nome no cabeçalho)
        with gzip.GzipFile(filename="", mode="wb", fileobj=fh, mtime=0, compresslevel=9) as gz:
            gz.write(buf.getvalue().encode("utf-8"))
    RES.mkdir(exist_ok=True)
    with open(NUCLEOS, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(nucleos[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(nucleos)
    ESTRUTURA.write_text(json.dumps(estrutura, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    am, ge, co, nu, h, es = processa(sys.argv[1])
    grava(am, ge, co, nu, es)
    print(f"tar sha256 {h}; {len(ge)} genes x {co.shape[1]} doadores; "
          f"{sum(n['n_nucleos'] for n in nu)} núcleos; {SAIDA.stat().st_size} bytes")
