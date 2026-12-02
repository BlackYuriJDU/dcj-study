# -*- coding: utf-8 -*-
"""test_sumstats_parsing_crlf_eaf.py — defeito de parsing em sumstats (CRLF + EAF=NA).

Os scripts de QC/fine-mapping/coloc leem o sumstats GCST90001389 como TSV e
fazem ``linha.rstrip("\\n").split("\\t")``. Com arquivo em CRLF o ``\\r``
fica colado no ÚLTIMO campo de cada linha (e no último nome do cabeçalho),
o que quebra o mapeamento de colunas e o ``float()``. Além disso, valores
``EAF=NA`` (frequência do alelo de efeito ausente) não são tratados: o
``float("NA")`` levanta ``ValueError`` e a linha é silenciosamente
descartada como malformada.

Este teste FALHA enquanto o defeito existir (TDD: escrever o teste que falha
antes do fix).
"""
from pathlib import Path

import pytest

BASE = Path(__file__).resolve().parents[1]
SCRIPTS = BASE / "pipeline" / "scripts"

PARSERS = [
    "qc_gwas_gcst90001389.py",
    "finemap_stx6.py",
    "finemap_ld.py",
    "coloc_stx6_eqtl.py",
]


def _src(nome: str) -> str:
    p = SCRIPTS / nome
    assert p.exists(), f"script ausente: {nome}"
    return p.read_text(encoding="utf-8")


@pytest.mark.parametrize("nome", PARSERS)
def test_parser_sumstats_nao_deixa_cr_do_crlf(nome):
    """Parsing de TSV deve remover ``\\r`` além de ``\\n`` (CRLF)."""
    src = _src(nome)
    assert '.rstrip("\\n")' not in src, (
        f"{nome}: parsing usa rstrip('\\n') e deixa o '\\r' do CRLF; "
        "defeito de parsing em sumstats com CRLF"
    )


@pytest.mark.parametrize("nome", PARSERS)
def test_parser_sumstats_trata_eaf_na(nome):
    """EAF=NA/ausente deve ser tratado explicitamente, não virar ValueError."""
    src = _src(nome)
    assert "NA" in src, (
        f"{nome}: parsing não trata EAF=NA; float('NA') quebra o parse ou "
        "descarta a linha como malformada"
    )
