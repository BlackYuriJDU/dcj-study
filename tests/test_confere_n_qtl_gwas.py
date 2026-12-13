# -*- coding: utf-8 -*-
"""Testes das funções puras de confere_n_qtl_e_gwas.py (sem GWAS nem rede)."""
import random
import sys
from pathlib import Path

RAIZ = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(RAIZ / "pipeline" / "lib"))
sys.path.insert(0, str(RAIZ / "pipeline" / "scripts"))
import confere_n_qtl_e_gwas as K  # noqa: E402


def _mafs(n, k=400, semente=1):
    rnd = random.Random(semente)
    out = []
    for _ in range(k):
        c = rnd.randint(1, n)                      # contagem do alelo menor
        out.append(round(c / (2 * n), 6))          # 6 casas, como o eQTL Catalogue
    return out


def test_granularidade_recupera_n():
    for n in (175, 209, 479, 586):
        n_inf, aj = K.inferir_n(_mafs(n))
        assert n_inf == n and aj == 1.0


def test_menor_n_e_nao_o_multiplo():
    mafs = _mafs(175)
    assert K.ajuste_granularidade(mafs, 350) == 1.0     # 2n também serve
    assert K.inferir_n(mafs)[0] == 175


def test_n_errado_tem_ajuste_baixo():
    assert K.ajuste_granularidade(_mafs(175), 268) < 0.05


def test_classificar_eaf():
    assert K.classificar_eaf(0.30, 0.31) == "ok"
    assert K.classificar_eaf(0.30, 0.68) == "trocada"
    assert K.classificar_eaf(0.30, 0.52) == "ambigua"
    assert K.classificar_eaf(0.05, 0.30) == "diverge"


def test_leitura_ld_denuncia_incoerencia():
    ea = {"ld": {"ok": [5, 1], "trocada": [3, 0], "ambigua": [0, 0],
                 "diverge": [0, 0]},
          "cont": {"ok": 9, "trocada": 6, "ambigua": 0, "diverge": 0}}
    assert "incoerente" in K._leitura_ld(ea)
    ea["ld"]["ok"][1] = 0
    assert "Nenhuma variante testada" in K._leitura_ld(ea)
