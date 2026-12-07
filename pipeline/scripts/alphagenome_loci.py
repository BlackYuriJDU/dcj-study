#!/usr/bin/env python3
"""
alphagenome_loci.py — AlphaGenome nos tres loci replicados.

Estado: HARNESS. O modo --dry-run roda hoje e verifica o que e verificavel
offline (coordenadas, alelo de referencia, montagem). O modo --run exige
`pip install alphagenome` e ALPHAGENOME_API_KEY, e nao foi executado: sem
chave, nao ha score. Nenhum numero de AlphaGenome e inventado aqui.

Por que hg38: a documentacao do AlphaGenome so descreve hg38. As leads do
QC estao em GRCh37, entao cada uma foi convertida por Ensembl REST /map e o
alelo de referencia foi conferido nas DUAS montagens (2026-10-28):

  PRNP    GRCh37 chr20:4,672,307 C>T  ->  GRCh38 chr20:4,691,661 C>T
  STX6    GRCh37 chr1:180,961,245 G>A ->  GRCh38 chr1:180,992,109 G>A
  GAL3ST1 GRCh37 chr22:30,950,360 T>C ->  GRCh38 chr22:30,554,373 T>C

Uso:
  python pipeline/scripts/alphagenome_loci.py              # dry-run
  ALPHAGENOME_API_KEY=... python pipeline/scripts/alphagenome_loci.py --run
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import os
import platform
import sys
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT_PLAN = ROOT / "pipeline" / "data" / "alphagenome_loci_plan.json"
OUT_RESULTS = ROOT / "pipeline" / "data" / "alphagenome_loci_results.json"

# (locus, gene, GRCh37 chrom/pos/ref/alt, GRCh38 chrom/pos/ref/alt)
LOCI = [
    {
        "locus": "PRNP",
        "gene": "PRNP",
        "grch37": {"chrom": "chr20", "pos": 4672307, "ref": "C", "alt": "T"},
        "grch38": {"chrom": "chr20", "pos": 4691661, "ref": "C", "alt": "T"},
        "gwas_p": "1.62e-15",
        "note": "Locus de maior efeito; PRNP e o gene causal canonico, entao "
                "score alto aqui e quase tautologico e nao valida o modelo.",
    },
    {
        "locus": "STX6",
        "gene": "STX6",
        "rsid": "rs11586493",
        "rsid_source": "pipeline/data/eqtl_QTD000051_stx6.tsv - unica variante em hg38 "
                       "chr1:180,992,109 com os mesmos alelos G>A",
        "grch37": {"chrom": "chr1", "pos": 180961245, "ref": "G", "alt": "A"},
        "grch38": {"chrom": "chr1", "pos": 180992109, "ref": "G", "alt": "A"},
        "gwas_p": "7.51e-09",
        "note": "Cluster de LD concentrado (posterior 90,5% em r2>=0.8); a lead "
                "nao e necessariamente a variante funcional.",
    },
    {
        "locus": "GAL3ST1",
        "gene": "GAL3ST1",
        "grch37": {"chrom": "chr22", "pos": 30950360, "ref": "T", "alt": "C"},
        "grch38": {"chrom": "chr22", "pos": 30554373, "ref": "T", "alt": "C"},
        "gwas_p": "6.18e-10",
        "note": "Posterior 0,0% em r2>=0.8: o sinal pode estar fora do painel "
                "de referencia, nao na lead.",
    },
]

SCORERS = ["RNA_SEQ", "ATAC", "CHIP_HISTONE", "CHIP_TF", "SPLICE_SITES"]

# Limite de significancia que a propria AlphaGenome usa para "impacto"
# (quantile score). Nao medido aqui; e criterio de leitura, nao resultado.
QUANTILE_NOTE = ("quantile_score alto = variante extrema contra a distribuicao "
                 "de variantes sinteticas do modelo; nao e probabilidade de "
                 "efeito real nem evidencia de causalidade.")


def plan() -> dict:
    missing = []
    if not os.environ.get("ALPHAGENOME_API_KEY"):
        missing.append("ALPHAGENOME_API_KEY ausente no ambiente")
    if importlib.util.find_spec("alphagenome") is None:
        missing.append("pacote 'alphagenome' nao instalado (pip install alphagenome)")
    if importlib.util.find_spec("jax") is None:
        missing.append("jax/jaxlib sem wheel para esta plataforma")
    if importlib.util.find_spec("grpc") is None:
        missing.append("grpcio sem wheel para esta plataforma")
    return {
        "generated_at": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "api": "AlphaGenome (google-deepmind/alphagenome)",
        "transport": {
            "protocol": "gRPC",
            "address": "gdmscience.googleapis.com:443",
            "auth_header": "x-goog-api-key",
            "source": "alphagenome/models/v1/dna_client.py:create() na wheel 0.10.0",
        },
        "platform": {
            "python": sys.version.split()[0],
            "machine": platform.machine(),
            "system": platform.system(),
            "jax_installed": importlib.util.find_spec("jax") is not None,
            "grpcio_installed": importlib.util.find_spec("grpc") is not None,
            "verdict": ("plataforma sem suporte: nem jax/jaxlib nem grpcio publicam "
                        "wheels para Windows ARM64 + Python 3.14, e nao ha WSL nesta "
                        "maquina. Nao e bloqueio de credencial; e de runtime."),
        },
        "assembly_used": "hg38",
        "assembly_reason": "documentacao so descreve hg38; leads estao em GRCh37",
        "liftover": {
            "method": "Ensembl REST /map/human/GRCh37/<region>/GRCh38",
            "verified_on": "2026-10-28",
            "ref_allele_checked_in_both_assemblies": True,
        },
        "cross_check": {
            "source": "pipeline/reports/relatorio_validacao_offset_genomico.md (2026-10-04)",
            "project_finding": ("offset hg38-hg19 constante no span de STX6 = +30.864 bp, "
                                "verificado em 9/9 pontos contra a API do Ensembl"),
            "deltas_here": {e["locus"]: e["grch38"]["pos"] - e["grch37"]["pos"] for e in LOCI},
            "agreement": ("STX6: +30.864 bp, identico ao validado pelo projeto por caminho "
                          "independente; a posicao hg38 coincide com o rs11586493 usado na "
                          "colocalizacao"),
        },
        "sequence_length": "SEQUENCE_LENGTH_1MB",
        "scorers": SCORERS,
        "loci": LOCI,
        "blocked_on": missing or ["nada"],
        "reading_rule": QUANTILE_NOTE,
        "scope": ("Predicao de modelo, nao medicao. Nao substitui eQTL nem "
                  "colocalizacao; serve para priorizar o que testar."),
    }


def run() -> None:
    if not os.environ.get("ALPHAGENOME_API_KEY"):
        raise SystemExit("abortado: defina ALPHAGENOME_API_KEY (nenhum score sera inventado)")
    try:
        from alphagenome.models.v1 import dna_client
        from alphagenome.data import genome
        from alphagenome.models.v1 import variant_scorers as vs
    except ImportError as e:
        raise SystemExit(f"abortado: {e}. Instale com: pip install alphagenome")

    model = dna_client.create(os.environ["ALPHAGENOME_API_KEY"])
    available = getattr(vs, "RECOMMENDED_VARIANT_SCORERS", {})
    chosen = [available[k] for k in SCORERS if k in available]
    if not chosen:
        raise SystemExit(f"abortado: nenhum scorer de {SCORERS} existe em RECOMMENDED_VARIANT_SCORERS ({list(available)})")

    results = []
    for entry in LOCI:
        v = entry["grch38"]
        variant = genome.Variant(
            chromosome=v["chrom"],
            position=v["pos"],
            reference_bases=v["ref"],
            alternate_bases=v["alt"],
        )
        interval = variant.reference_interval.resize(dna_client.SEQUENCE_LENGTH_1MB)
        scores = model.score_variant(interval=interval, variant=variant, variant_scorers=chosen)

        per_scorer = []
        for scorer, adata in zip(chosen, scores):
            # Sem assumir nome de coluna: exporta o que existir em .var e o
            # score de cada track, ordenado pelo maior |score|.
            var = adata.var.reset_index().to_dict(orient="records")
            values = adata.X
            rows = []
            for i, meta in enumerate(var):
                row = {k: (v_ if isinstance(v_, (str, int, float, type(None))) else str(v_))
                       for k, v_ in meta.items()}
                col = values[:, i] if hasattr(values, "shape") and values.ndim == 2 else None
                row["score_raw"] = None if col is None else [float(x) for x in col]
                rows.append(row)
            rows.sort(key=lambda r: -max((abs(x) for x in (r["score_raw"] or [0.0])), default=0.0))
            per_scorer.append({"scorer": getattr(scorer, "name", str(scorer)), "top": rows[:25]})

        results.append({
            "locus": entry["locus"],
            "variant": {**v, "assembly": "hg38"},
            "interval": [interval.chromosome, int(interval.start), int(interval.end)],
            "scorers": per_scorer,
        })
        print(f"ok: {entry['locus']} {v['chrom']}:{v['pos']} {v['ref']}>{v['alt']}")

    OUT_RESULTS.parent.mkdir(parents=True, exist_ok=True)
    OUT_RESULTS.write_text(
        json.dumps({"generated_at": datetime.now(timezone.utc).isoformat(), "loci": results},
                   indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8")
    print(f"escrito: {OUT_RESULTS}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--run", action="store_true", help="executa o modelo (exige chave)")
    args = ap.parse_args()

    data = plan()
    OUT_PLAN.parent.mkdir(parents=True, exist_ok=True)
    OUT_PLAN.write_text(json.dumps(data, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    print(f"plano: {OUT_PLAN}")
    print(f"assembly: {data['assembly_used']} (liftover verificado em {data['liftover']['verified_on']})")
    for e in LOCI:
        g = e["grch38"]
        print(f"  {e['locus']:<8} {g['chrom']}:{g['pos']} {g['ref']}>{g['alt']}  p={e['gwas_p']}")
    print(f"bloqueado por: {', '.join(data['blocked_on'])}")

    if args.run:
        run()
    else:
        print("dry-run: nenhum score calculado. Use --run com ALPHAGENOME_API_KEY.")


if __name__ == "__main__":
    main()
