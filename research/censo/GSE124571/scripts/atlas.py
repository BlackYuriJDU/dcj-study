"""Gera ATLAS.tsv (nível amostra, schema de research/censo/ATLAS_METADADOS.tsv).

Uso (da raiz): python3 -I research/censo/GSE124571/scripts/atlas.py
Requer resultados/resultados.json (para o sexo inferido, só descritivo).
"""
import json
import os
import sys

AQUI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, AQUI)
import analise  # noqa: E402

COLUNAS = ["study", "accession", "subseries", "sample_id", "donor_id", "library_id", "replicate_of",
           "independence_group", "species", "condition", "tissue", "region", "sex", "age", "platform",
           "covariates", "n_cells", "url", "retrieved", "sha256"]
ESTUDO = "Bartoletti-Stella 2019 (PMID 30446946)"


def main():
    meta, gsm, _, _ = analise.le_matriz()
    info = analise.amostras(meta, gsm)
    desc = meta["!Sample_description"]
    res = json.load(open(os.path.join(analise.RES, "resultados.json"), encoding="utf-8"))
    sexo = res["sexo_inferido"]["por_amostra"]
    org = meta["!Sample_organism_ch1"][0]
    src = meta["!Sample_source_name_ch1"][0]
    plat = meta["!Sample_platform_id"][0]
    sha = analise.SHA["GSE124571_series_matrix.txt.gz"]
    linhas = []
    for j, g in enumerate(gsm):
        replica = g == analise.REPLICA
        doador = info[analise.ORIGINAL_REPLICA]["titulo"] if replica else info[g]["titulo"]
        d = desc[1][j] if replica and len(desc) > 1 else desc[0][j]
        cov = ";".join([
            "nivel=amostra",
            f"titulo_geo={info[g]['titulo']}",
            f"descricao_geo={d}",
            "tipo=replica_tecnica" if replica else "tipo=doador",
            f"primario={'nao' if replica else 'sim'}",
            f"sexo_inferido_expressao_Y={sexo[g]}(descritivo;nao_e_metadado)",
            "idade=ausente_no_GEO", "lote=ausente_no_GEO",
            "valores=quantile_BeadStudio3.2_escala_linear;analise_em_log2",
        ])
        linhas.append({
            "study": ESTUDO, "accession": "GSE124571", "subseries": "NA", "sample_id": g,
            "donor_id": doador, "library_id": g,
            "replicate_of": analise.ORIGINAL_REPLICA if replica else "NA",
            "independence_group": doador, "species": org[j],
            "condition": "sCJD" if info[g]["condicao"] == "sCJD" else "control_nao_neurologico",
            "tissue": "brain", "region": src[j].lower(), "sex": "NA", "age": "NA", "platform": plat[j],
            "covariates": cov, "n_cells": "NA",
            "url": f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={g}",
            "retrieved": "2026-12-15", "sha256": sha,
        })
    with open(os.path.join(analise.BASE, "ATLAS.tsv"), "w", encoding="utf-8") as f:
        f.write("\t".join(COLUNAS) + "\n")
        for ln in linhas:
            f.write("\t".join(ln[c] for c in COLUNAS) + "\n")
    print(f"{len(linhas)} amostras -> ATLAS.tsv")


if __name__ == "__main__":
    main()
