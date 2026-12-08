#!/usr/bin/env python3
"""
register_nfl_mde.py — registra os números do estudo nfl-mde no corpus.

Não recalcula nada: lê `relatorio_mde_nfl_slope.md`, confere que o valor
literal aparece na linha declarada e só então acrescenta o registro ao
`evidence.jsonl`. Se a linha não contiver o valor, aborta sem escrever.

Idempotente: recusa recomputar se algum evidence_id já existir.
"""

from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
REPORT = ROOT / "pipeline" / "reports" / "relatorio_mde_nfl_slope.md"
EVIDENCE = ROOT / "corpus" / "evidence" / "evidence.jsonl"
SCRIPT = "pipeline/scripts/mde_nfl_slope.py"

THOMPSON = "Thompson 2018, JNNP (PMID 29487167 / PMC6109239)"
COMPUTED = "pipeline/scripts/mde_nfl_slope.py (computado sobre Thompson 2018)"
SEARCH = "PubMed - busca de verificacao (autor Millesi), registrada no relatorio"

# (evidence_id, source_line, value, unit, source, context)
ROWS = [
    ("nfl-mde:millesi:pubmed_hits", 7, "0", "pubmed_results", SEARCH,
     "Autor Millesi x {Creutzfeldt-Jakob, prion, neurofilament} = 0 resultados. "
     "Ausencia de evidencia numa base, numa data."),
    ("nfl-mde:thompson:patients", 9, "6", "patients", THOMPSON,
     "Sub-estudo longitudinal: 6 pacientes, 16 amostras, 49-685 dias, publicado "
     "apenas como Figura 4; sem valores por paciente e sem slope."),
    ("nfl-mde:sigma:log", 18, "0.6041", "ln_sd", COMPUTED,
     "sigma_log = ln(436/193)/1.349 do IQR publicado; assume log-normalidade."),
    ("nfl-mde:check:rho050_fold", 31, "1.614", "fold_change", COMPUTED,
     "O modelo explicito com rho=0.50 reproduz o calculo antigo "
     "2.80*sigma*sqrt(2/n) exatamente: o numero antigo era condicional a rho=0.5."),
    ("nfl-mde:mde:n30_rho000", 39, "91", "n_per_arm", COMPUTED,
     "n por braco para -30% de NfL com rho=0.00; poder 80%, alfa 0,05 bilateral, 1:1."),
    ("nfl-mde:mde:n30_rho050", 41, "46", "n_per_arm", COMPUTED,
     "n por braco para -30% de NfL com rho=0.50, a suposicao implicita do relatorio anterior."),
    ("nfl-mde:mde:n30_rho090", 43, "10", "n_per_arm", COMPUTED,
     "n por braco para -30% de NfL com rho=0.90, o cenario de alta correlacao."),
    ("nfl-mde:sensitivity:n30_range", 45, "10 a 91", "n_per_arm_range", COMPUTED,
     "Faixa completa sobre rho em [0.00, 0.90]: fator de 9 que dado publico nao resolve."),
]

LICENSE = "public"
LICENSE_NOTE = ("Valores publicados e aritmetica propria; PDF de terceiro nao "
                "redistribuido; nao existem dados por paciente no texto.")
RETRIEVED = "2026-10-28"


def verify() -> None:
    """Confere os registros existentes contra o relatório atual. Não escreve."""
    raw = REPORT.read_bytes()
    digest = "sha256:" + hashlib.sha256(raw).hexdigest()
    lines = raw.decode("utf-8").splitlines()
    records = {
        json.loads(l)["evidence_id"]: json.loads(l)
        for l in EVIDENCE.read_text(encoding="utf-8").splitlines() if l.strip()
    }
    problems = []
    for eid, line_no, value, unit, _source, _context in ROWS:
        rec = records.get(eid)
        if rec is None:
            problems.append(f"{eid}: ausente em evidence.jsonl")
            continue
        if rec["hash"] != digest:
            problems.append(f"{eid}: hash registrado != hash atual ({digest})")
        if rec["source_line"] != line_no:
            problems.append(f"{eid}: source_line {rec['source_line']} != {line_no}")
        if rec["value"] != value or rec["unit"] != unit:
            problems.append(f"{eid}: valor/unit divergem ({rec['value']} {rec['unit']})")
        if line_no > len(lines) or value not in lines[line_no - 1]:
            problems.append(f"{eid}: '{value}' não está na linha {line_no}")
    if problems:
        for p in problems:
            print(f"FALHA {p}")
        raise SystemExit(1)
    print(f"ok: {len(ROWS)} registros conferem com {digest}")


def main() -> None:
    if "--verify" in sys.argv:
        verify()
        return

    raw = REPORT.read_bytes()
    digest = "sha256:" + hashlib.sha256(raw).hexdigest()
    lines = raw.decode("utf-8").splitlines()

    existing = {json.loads(l)["evidence_id"] for l in EVIDENCE.read_text(encoding="utf-8").splitlines() if l.strip()}

    records = []
    for eid, line_no, value, unit, source, context in ROWS:
        if eid in existing:
            raise SystemExit(f"abortado: {eid} ja existe em evidence.jsonl")
        if line_no > len(lines):
            raise SystemExit(f"abortado: {eid} aponta linha {line_no} > {len(lines)}")
        text = lines[line_no - 1]
        if value not in text:
            raise SystemExit(
                f"abortado: {eid} esperava '{value}' na linha {line_no}, achou: {text[:120]!r}")
        records.append({
            "evidence_id": eid,
            "study_id": "nfl-mde",
            "track": "public",
            "source": source,
            "source_path": "pipeline/reports/relatorio_mde_nfl_slope.md",
            "source_line": line_no,
            "script": SCRIPT,
            "value": value,
            "unit": unit,
            "hash": digest,
            "license": LICENSE,
            "license_note": LICENSE_NOTE,
            "payload": False,
            "retrieved": RETRIEVED,
            "context": context,
        })

    with EVIDENCE.open("a", encoding="utf-8", newline="\n") as fh:
        for rec in records:
            fh.write(json.dumps(rec, ensure_ascii=False, separators=(",", ":")) + "\n")

    print(f"hash: {digest}")
    print(f"linhas: {len(lines)}")
    for rec in records:
        print(f"  + {rec['evidence_id']} (linha {rec['source_line']} = {rec['value']})")


if __name__ == "__main__":
    main()
