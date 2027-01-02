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
ROTULO = {"ages": "AGES (fora da meta)", "fenland": "Fenland", "decode": "deCODE",
          "meta_primaria": "Fenland + deCODE (primário)"}
FREQ = 0.303
MARGEM = 0.05


@pytest.fixture(scope="module")
def saida():
    return json.loads((A / "resultados" / "poder.json").read_text(encoding="utf-8"))


def _br(x, casas):
    return f"{x:.{casas}f}".replace(".", ",")


def _celulas(rotulo):
    """As células da linha da tabela de precisão cujo primeiro campo é exatamente `rotulo`.

    Procurar cada número no documento inteiro não serve: trocar as células do Fenland com as do
    deCODE deixaria todos os números presentes, só que descrevendo a coorte errada.
    """
    for linha in TEXTO.splitlines():
        if not linha.startswith("|"):
            continue
        campos = [c.strip().strip("*").strip() for c in linha.strip("|").split("|")]
        if campos and campos[0] == rotulo:
            return campos
    raise AssertionError(f"linha da tabela não encontrada para {rotulo!r}")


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
        # a linha daquela coorte traz n, erro-padrão, MDE a 5e-8 e meia-largura, nesta ordem
        celulas = _celulas(ROTULO[chave])
        esperado = [f"{n:,}".replace(",", "."), _br(linha["erro_padrao_dp"], 5),
                    _br(linha["mde_5e8_dp"], 4), _br(linha["meia_largura_ic95_dp"], 4)]
        assert celulas[1:5] == esperado, (chave, celulas[1:5], esperado)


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


def test_cada_desfecho_tem_a_sua_regra_antes_do_dado():
    """O pré-registro tem de decidir tudo antes: indeterminado, PP.H4, PP.H3, escalas e sem deCODE."""
    assert "| **PP.H4 ≥ 0,8** (compartilhado) |" in CORRIDO
    assert "| **PP.H3 ≥ 0,8** (distinto) |" in CORRIDO
    assert "o intervalo primário **cabe** em ±0,05 DP" in CORRIDO
    assert "o intervalo **não cabe**" in CORRIDO
    assert "**Escalas diferentes.**" in CORRIDO
    assert "**Sem o deCODE.**" in CORRIDO
    assert "**As duas em DP, por transformações diferentes.**" in CORRIDO
    assert "Quem decide o limite é o da coorte de maior n" in CORRIDO
    assert "a camada fica em aberto, com os dois intervalos publicados" in CORRIDO
    # sem o deCODE, quem decide é o intervalo do Fenland, e a meia-largura tem de ser a calculada
    saida = json.loads((A / "resultados" / "poder.json").read_text(encoding="utf-8"))
    meia = saida["coortes"]["fenland"]["meia_largura_ic95_dp"]
    assert f"meia-largura esperada de {_br(meia, 4)} DP" in CORRIDO


def test_o_que_entra_no_coloc_esta_fixado():
    """Sem isto, a conversão de z para (beta, erro-padrão) seria escolhida depois de ver o dado."""
    assert "recebe pares (beta, erro-padrão)" in CORRIDO
    assert "tipo `cc`" in CORRIDO and "tipo `quant`" in CORRIDO
    assert "`estimar_sdY`" in CORRIDO
    assert "beta = z · erro-padrão" in CORRIDO
    # f da reconstrução: uma regra só, sem ramo que sobre para depois do dado
    assert "**sempre**, f igual à média" in CORRIDO
    assert "sem exceção e sem outro caminho" in CORRIDO
    assert "(0,15 · sdY)²" in CORRIDO
    # o que o plano cita da biblioteca tem de existir nela
    lib = (RAIZ / "pipeline" / "lib" / "coloc_abf.py").read_text(encoding="utf-8")
    assert "def estimar_sdY" in lib
    assert "def prior_w" in lib
    assert "SD_PRIOR_QUANT = 0.15" in lib
