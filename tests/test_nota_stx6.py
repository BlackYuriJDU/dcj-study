"""Testes das funções da nota STX6 × mieloides (research/onda2_stx6/nota)."""
import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "research" / "onda2_stx6" / "nota"))
import a_grade_sensibilidade as A  # noqa: E402
import b_condicional as B  # noqa: E402
import c_simulacao_poder as C  # noqa: E402
import comum as K  # noqa: E402


def _genotipos(n=4000, seed=1):
    rng = np.random.default_rng(seed)
    h = rng.standard_normal((n, 3))
    g1 = h[:, 0]
    g2 = 0.6 * h[:, 0] + 0.8 * h[:, 1]          # r ≈ 0,6 com g1
    g3 = h[:, 2]
    X = np.column_stack([g1, g2, g3])
    X = (X - X.mean(0)) / X.std(0)
    return X, rng


def _z_marginal(X, y):
    n = len(y)
    out = []
    for j in range(X.shape[1]):
        b = X[:, j] @ y / (X[:, j] @ X[:, j])
        res = y - b * X[:, j]
        se = math.sqrt(res @ res / (n - 2) / (X[:, j] @ X[:, j]))
        out.append(b / se)
    return out


def test_condicional_reproduz_regressao_conjunta():
    X, rng = _genotipos()
    y = 0.08 * X[:, 0] + rng.standard_normal(len(X))       # só g1 é causal
    z = _z_marginal(X, y)
    R = np.corrcoef(X.T).tolist()
    zc, r = K.condicional(z, R, 1, 0)                       # g2 | g1
    # OLS conjunta y ~ g1 + g2: t de g2
    Xd = np.column_stack([np.ones(len(X)), X[:, 0], X[:, 1]])
    beta, *_ = np.linalg.lstsq(Xd, y, rcond=None)
    res = y - Xd @ beta
    s2 = res @ res / (len(y) - 3)
    se = math.sqrt(s2 * np.linalg.inv(Xd.T @ Xd)[2, 2])
    assert abs(r - R[1][0]) < 1e-12
    assert zc == pytest.approx(beta[2] / se, abs=0.1)
    assert abs(zc) < 3                                      # g2 é sombra de g1


def test_condicional_conjunto_igual_ao_de_uma_variante():
    X, rng = _genotipos(seed=2)
    y = 0.1 * X[:, 1] + rng.standard_normal(len(X))
    z = _z_marginal(X, y)
    R = np.corrcoef(X.T).tolist()
    um, _ = K.condicional(z, R, 0, 1)
    assert B.condicional_conjunto(z, R, 0, [1]) == pytest.approx(um, abs=1e-4)
    assert B.condicional_conjunto(z, R, 0, [0]) == z[0]    # condicionar a si mesmo não muda


def test_condicional_ld_quase_perfeito():
    R = [[1.0, 0.99], [0.99, 1.0]]
    assert K.condicional([5.0, 4.9], R, 1, 0) == (None, 0.99)
    assert B.condicional_conjunto([5.0, 4.9], R, 1, [0]) is None
    assert B.veredito(None) == "LD quase perfeito"
    assert B.veredito(3.0) == "efeito próprio"
    assert B.veredito(-1.99) == "explicado por outra variante"
    assert B.veredito(2.5) == "indeterminado"


def test_z_interacao():
    assert K.z_interacao(-0.4, 0.06, -0.2, 0.05, 0.0) == pytest.approx(-0.2 / math.sqrt(0.0061))
    assert abs(K.z_interacao(-0.4, 0.06, -0.2, 0.05, 0.5)) > abs(K.z_interacao(-0.4, 0.06, -0.2, 0.05, 0.0))
    with pytest.raises(ValueError):
        K.z_interacao(1, 0.1, 0, 0.1, 1.0)


def test_raiz_ld_reconstroi_R():
    rng = np.random.default_rng(3)
    G = rng.standard_normal((500, 30))
    R = np.corrcoef(G.T)
    Lr = C.raiz_ld(R.tolist())
    assert np.allclose(Lr @ Lr.T, R, atol=1e-10)


def test_simulacao_tem_a_covariancia_de_R():
    R = np.array([[1, 0.7, 0.2], [0.7, 1, 0.1], [0.2, 0.1, 1.0]])
    Lr = C.raiz_ld(R.tolist())
    rng = np.random.default_rng(4)
    Z = 2.0 * R[:, 0][None, :] + (Lr @ rng.standard_normal((3, 20000))).T
    assert np.allclose(Z.mean(0), 2.0 * R[:, 0], atol=0.03)
    assert np.allclose(np.cov(Z.T), R, atol=0.03)


def test_wilson():
    lo, hi = C.wilson(0, 200)
    assert lo == 0.0 and hi == pytest.approx(0.0188, abs=1e-3)
    lo, hi = C.wilson(100, 200)
    assert (lo, hi) == (pytest.approx(0.4314, abs=1e-3), pytest.approx(0.5686, abs=1e-3))


def test_classificar_grade():
    f = lambda *v: [{"h4": x} for x in v]  # noqa: E731
    assert A.classificar(f(0.9, 0.81)) == "robusta"
    assert A.classificar(f(0.9, 0.5)) == "frágil"
    assert A.classificar(f(0.9, None)) == "frágil"
    assert A.classificar(f(0.1, 0.2)) == "nula"
    assert A.classificar(f(None, None)) == "sem resposta"
    assert A.classificar(f(0.1, None)) == "nula ou sem resposta"
