"""`research/pqtl_replicacao/PRE_REGISTRO.md` é plano, não resultado: aqui travamos o que ele afirma.

Os números de precisão são recalculados por outro caminho (scipy, não `statistics`) e comparados
tanto com o JSON do script quanto com o texto do plano. Nenhum dado do Fenland ou do deCODE é lido:
o cálculo só usa o n publicado e a frequência do alelo.
"""

import hashlib
import json
import re
from math import sqrt
from pathlib import Path

import pytest
from scipy import stats

RAIZ = Path(__file__).resolve().parent.parent
A = RAIZ / "research" / "pqtl_replicacao"
TEXTO = (A / "PRE_REGISTRO.md").read_text(encoding="utf-8")
CORRIDO = " ".join(TEXTO.split())

N_AGES, N_FENLAND, N_DECODE = 5353, 10708, 35559
FREQ = 0.303
MARGEM = 0.05


@pytest.fixture(scope="module")
def saida():
    return json.loads((A / "resultados" / "poder.json").read_text(encoding="utf-8"))


def _br(x, casas):
    return f"{x:.{casas}f}".replace(".", ",")


def _se(n, f=FREQ):
    return 1.0 / sqrt(2 * f * (1 - f) * n)


def test_pre_registro_nao_mudou():
    h = hashlib.sha256((A / "PRE_REGISTRO.md").read_bytes()).hexdigest()
    assert h in (A / "CONGELAMENTO.md").read_text(encoding="utf-8")


def test_ns_e_frequencia_sao_os_publicados(saida):
    c = saida["coortes"]
    assert (c["ages"]["n"], c["fenland"]["n"], c["decode"]["n"]) == (N_AGES, N_FENLAND, N_DECODE)
    assert c["meta_primaria"]["n"] == N_FENLAND + N_DECODE == 46267
    assert saida["freq_alelo"] == FREQ
    for n in (N_AGES, N_FENLAND, N_DECODE, 46267):
        assert f"{n:,}".replace(",", ".") in CORRIDO, n


def test_precisao_bate_por_outro_caminho(saida):
    """Erro-padrão, MDE e meia-largura recalculados com scipy e conferidos contra o JSON e o texto."""
    k58 = stats.norm.isf(5e-8 / 2) + stats.norm.isf(0.20)
    k05 = stats.norm.isf(0.05 / 2) + stats.norm.isf(0.20)
    assert saida["k_5e8"] == pytest.approx(k58, abs=5e-4)
    assert saida["k_005"] == pytest.approx(k05, abs=5e-4)
    for chave, n in [("ages", N_AGES), ("fenland", N_FENLAND), ("decode", N_DECODE),
                     ("meta_primaria", 46267)]:
        s = _se(n)
        linha = saida["coortes"][chave]
        assert linha["erro_padrao_dp"] == pytest.approx(s, abs=5e-6)
        assert linha["mde_5e8_dp"] == pytest.approx(s * k58, abs=5e-5)
        assert linha["mde_005_dp"] == pytest.approx(s * k05, abs=5e-5)
        assert linha["meia_largura_ic95_dp"] == pytest.approx(1.96 * s, abs=5e-5)
        # a tabela do plano traz erro-padrão, MDE a 5e-8 e meia-largura, nesta ordem
        for valor, casas in [(linha["erro_padrao_dp"], 5), (linha["mde_5e8_dp"], 4),
                             (linha["meia_largura_ic95_dp"], 4)]:
            assert _br(valor, casas) in CORRIDO, (chave, valor)


def test_formula_e_conservadora_contra_o_erro_padrao_observado(saida):
    """O plano afirma 6%: o observado no arquivo do AGES é menor que o da fórmula."""
    obs = saida["se_ages_no_arquivo"]
    assert obs == 0.0198
    razao = _se(N_AGES) / obs
    assert 1.05 < razao < 1.07
    assert "6% conservadora" in CORRIDO


def test_a_margem_e_decidivel_onde_o_plano_diz(saida):
    """Regra (b) só vale se a meia-largura couber na margem; o plano afirma isso do Fenland e da meta."""
    assert saida["margem_equivalencia_dp"] == MARGEM
    for chave in ("fenland", "decode", "meta_primaria"):
        linha = saida["coortes"][chave]
        assert linha["cabe_na_margem"] is True
        assert linha["meia_largura_ic95_dp"] < MARGEM
    assert "±0,05 desvio-padrão" in CORRIDO
    assert "0,21 DP" in CORRIDO  # a margem é um quarto do efeito no sulfatídeo


def test_o_ages_fica_fora_da_meta(saida):
    """AGES e deCODE são islandeses e a sobreposição não está descartada."""
    assert saida["coortes"]["ages"]["entra_na_meta_primaria"] is False
    assert saida["coortes"]["fenland"]["entra_na_meta_primaria"] is True
    assert saida["coortes"]["decode"]["entra_na_meta_primaria"] is True
    assert "as três não\nsão somadas" in TEXTO or "as três não são somadas" in CORRIDO
    assert "não descartada" in CORRIDO


def test_as_duas_saidas_continuam_separadas():
    """O erro do braço anterior foi misturar estado do coloc com limite do efeito."""
    assert "nunca vira \"ausente\"" in CORRIDO
    assert "Nunca diz \"nulo\"" in CORRIDO
    assert "quem exclui é o intervalo" in CORRIDO


def test_o_plano_declara_a_cegueira_e_que_nada_foi_aberto():
    assert CORRIDO.startswith("# Pré-registro: replicar o pQTL de GAL3ST1 em coortes maiores")
    assert "nem z, nem beta, nem p" in CORRIDO
    assert "antes de abrir qualquer arquivo do Fenland ou do deCODE" in CORRIDO


def test_a_ressalva_do_aptamero_esta_no_plano():
    assert "mesmo aptâmero" in CORRIDO
    assert "perda de afinidade" in CORRIDO


def test_a_escala_de_cada_coorte_e_declarada_pelo_que_a_fonte_diz():
    """O plano já afirmou escalas que a fonte não sustenta; isto trava a versão honesta."""
    assert "Box-Cox transformation was applied on the protein data" in CORRIDO
    assert "não diz** que os dados foram padronizados" in CORRIDO
    assert "normalized plasma abundance" in CORRIDO
    assert "material suplementar, que ainda não foi lido" in CORRIDO
    assert "**deCODE:** ainda não conferida" in CORRIDO
    # a regra de não somar beta em escalas diferentes continua de pé
    assert "**não se soma beta**" in CORRIDO
