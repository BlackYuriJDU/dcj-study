"""Simulação de métodos (research/simulacao_metodos): plano congelado antes de simular."""
import hashlib
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
SIM = BASE / "research" / "simulacao_metodos"
SHA_PLANO = "b2e6fafa1f5d8690884f0e7ed595071f5fd970762b4bd2bbb9911e8eb247f937"


def test_plano_congelado():
    """O PLANO.md não muda depois do congelamento; mudança entra como adendo datado em ADENDOS.md."""
    assert hashlib.sha256((SIM / "PLANO.md").read_bytes()).hexdigest() == SHA_PLANO
