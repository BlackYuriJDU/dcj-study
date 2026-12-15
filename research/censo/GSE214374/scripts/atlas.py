#!/usr/bin/env python3
"""Gera ATLAS.tsv (schema de research/censo/ATLAS_METADADOS.tsv, nível doador) para GSE214374.

Uso: .venv/bin/python -I research/censo/GSE214374/scripts/atlas.py
Lê o manifesto de amostras e resultados/nucleos_por_doador.tsv (gerado por pseudobulk.py).
"""
import csv
import gzip
import io
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
DADOS = BASE / "dados"
RES = BASE / "resultados"
OBTIDO = "2026-12-15"
ESTUDO = "Dimitriadis et al. (GSE214376, subsérie human_scRNAseq)"
SHA_TAR = "2bba34dd82676b2ddcbb6936aa287447942af77e64160563f2c0b5d48dd025d2"
BIBLIOTECAS = "GSM6604814-GSM6604819"
COLUNAS = ["study", "accession", "subseries", "sample_id", "donor_id", "library_id", "replicate_of",
           "independence_group", "species", "condition", "tissue", "region", "sex", "age", "platform",
           "covariates", "n_cells", "url", "retrieved", "sha256"]
SUBLIBS = ["s1", "s2", "s3", "s4", "s5", "s6"]


def main():
    txt = gzip.decompress((DADOS / "GSE214374_sample_manifest.csv.gz").read_bytes()).decode("utf-8-sig")
    man = {r["Sample ID"]: r for r in csv.DictReader(io.StringIO(txt))}
    with open(RES / "nucleos_por_doador.tsv", newline="", encoding="utf-8") as fh:
        nuc = list(csv.DictReader(fh, delimiter="\t"))
    with open(BASE / "ATLAS.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(COLUNAS)
        for n in nuc:
            d = n["doador"]
            m = man[d]
            g = m["Experimental group"]
            pm = g.startswith("Post-mortem")
            cond = "sCJD" if g.endswith("sCJD") else "control_nao_sCJD"
            cov = ";".join([
                "nivel=doador", f"grupo_manifesto={g.replace(' ', '_')}",
                f"tipo={'post_mortem' if pm else 'biopsia'}", f"primario={'sim' if pm else 'nao_descritivo'}",
                f"PMI={m['PMI'].strip().replace(' ', '')}", f"codon129={m['Codon 129'] or 'NA'}",
                f"cepa_PrP={(m['PrP strain type'] or 'NA').replace(' ', '_')}",
                "nucleos_por_sublib=" + ",".join(f"{s}:{n['nucleos_' + s]}" for s in SUBLIBS),
                f"pocos_bc1_nucleos={n['pocos_bc1_nucleos'].replace(';', ',')}",
                f"well_location_manifesto={n['well_location_manifesto']}",
                "ligacao=coluna_sample_dos_metadados_por_nucleo",
                "valores=pseudobulk_soma_de_contagens;analise_em_log2(CPM+1)",
            ])
            w.writerow([ESTUDO, "GSE214374", "GSE214374", d, d, BIBLIOTECAS, "NA", d, "Homo sapiens", cond,
                        "brain", "frontal cortex" if pm else "frontal lobe (biopsia)", m["Sex"].strip(),
                        m["Age"].strip(), "GPL18573", cov, n["n_nucleos"],
                        "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE214374", OBTIDO, SHA_TAR])


if __name__ == "__main__":
    main()
