#!/usr/bin/env python3
"""Gera ATLAS.tsv (schema de research/censo/ATLAS_METADADOS.tsv, nível amostra) e
dados/MANIFESTO.tsv (sha256 de cada arquivo baixado).

Uso: .venv/bin/python -I research/censo/GSE214373/scripts/atlas.py
"""
import csv
import hashlib
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import analise  # noqa: E402

BASE = analise.BASE
DADOS = analise.DADOS
OBTIDO = "2026-12-15"
FTP = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE214nnn/GSE214373"
ESTUDO = "Dimitriadis et al. (GSE214376, subsérie human_bulkRNAseq)"
COLUNAS = ["study", "accession", "subseries", "sample_id", "donor_id", "library_id", "replicate_of",
           "independence_group", "species", "condition", "tissue", "region", "sex", "age", "platform",
           "covariates", "n_cells", "url", "retrieved", "sha256"]
ARQUIVOS = [
    ("GSE214373_raw_counts.csv.gz", f"{FTP}/suppl/GSE214373_raw_counts.csv.gz",
     "contagens brutas, 61.906 linhas ENSG (com versão) x 14 amostras; entrada do primário"),
    ("GSE214373_normalized_counts.csv.gz", f"{FTP}/suppl/GSE214373_normalized_counts.csv.gz",
     "contagens normalizadas DESeq2 do depositante; só QC"),
    ("GSE214373_series_matrix.txt.gz", f"{FTP}/matrix/GSE214373_series_matrix.txt.gz",
     "metadados por amostra (condition, Sex, tissue); tabela de valores vazia (RNA-seq)"),
    ("GSE214373_family.xml.tgz", f"{FTP}/miniml/GSE214373_family.xml.tgz",
     "MINiML; 14 Sample, características condition/Sex/tissue (segunda rota dos metadados)"),
    ("Homo_sapiens.gene_info.gz", "https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz",
     "NCBI Gene (atualização diária; versão desta data); símbolo -> Ensembl (MAPEAMENTO.md)"),
    ("GSE214374_sample_manifest.csv.gz",
     "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE214nnn/GSE214374/suppl/GSE214374_sample_manifest.csv.gz",
     "só metadados por doador (grupo, PMI, cepa, códon 129, sexo, idade, poço) da subsérie irmã GSE214374; "
     "usado só na sensibilidade 3 e na descrição (Emenda 1 do RELATORIO.md); nenhum dado de expressão de GSE214374"),
]


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def condicao(a):
    return "sCJD" if a["condition"] == "sCJD" else "control_nao_sCJD"


def main():
    amostras = sorted(analise.le_metadados(), key=lambda a: a["gsm"])
    man = analise.le_manifesto_214374()
    sha_csv = sha(analise.CONTAGENS)
    with open(BASE / "ATLAS.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(COLUNAS)
        for a in amostras:
            cov = ";".join([
                "nivel=amostra", f"titulo_geo={a['titulo']}", f"coluna_csv={a['coluna']}",
                "tipo=doador", "primario=sim", f"biosample={a['biosample'].rsplit('/', 1)[-1]}",
                f"sra={a['sra'].rsplit('=', 1)[-1]}", f"instrumento={a['instrumento']}",
                "biblioteca=Universal_Plus_Total_RNA-Seq_AnyDeplete;PE75",
                "idade=GSE214374_sample_manifest", f"pmi={man[a['coluna']]['PMI'].replace(' ', '')}",
                f"codon129={man[a['coluna']]['Codon 129'] or 'NA'}",
                f"cepa_prp={man[a['coluna']]['PrP strain type'].replace(' ', '_')}",
                "lote=dois_pools_de_7_sem_atribuicao_no_GEO",
                "valores=contagens_brutas;analise_em_log2(CPM+1)",
            ])
            w.writerow([ESTUDO, "GSE214373", "GSE214373", a["gsm"], a["coluna"], a["gsm"], "NA",
                        a["coluna"], "Homo sapiens", condicao(a), "brain", "frontal cortex",
                        a["sex"], man[a["coluna"]]["Age"], a["plataforma"], cov, "NA",
                        f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={a['gsm']}", OBTIDO, sha_csv])
    with open(DADOS / "MANIFESTO.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["arquivo", "url", "bytes", "sha256", "versionado", "obtido", "nota"])
        for nome, url, nota in ARQUIVOS:
            p = DADOS / nome
            w.writerow([nome, url, p.stat().st_size, sha(p),
                        "sim" if p.stat().st_size <= 10 * 1024 * 1024 else "nao", OBTIDO, nota])


if __name__ == "__main__":
    main()
