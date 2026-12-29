"""Amostra descartável para conferir o revisor de PR. Não é usada pelo estudo."""
import math

import pytest


def p_bilateral(z):
    """p-valor bilateral da normal."""
    return 0.5 * math.erfc(abs(z) / math.sqrt(2))


def efeito_fixo(betas, eps):
    """Efeito fixo por variância inversa. Devolve (beta, EP)."""
    pesos = [1 / ep for ep in eps]
    soma = sum(pesos)
    return sum(b * p for b, p in zip(betas, pesos)) / soma, math.sqrt(1 / soma)


def test_p_do_lider():
    assert p_bilateral(14.3) == pytest.approx(2.2e-46)


def test_estudos_iguais():
    beta, _ = efeito_fixo([0.2, 0.2, 0.2], [0.1, 0.1, 0.1])
    assert beta == pytest.approx(0.2)
