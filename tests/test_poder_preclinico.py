"""Testes do poder pré-clínico (research/poder_preclinico)."""
import importlib.util, pathlib
import pytest

R = pathlib.Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location('poder', R / 'research/poder_preclinico/scripts/poder_preclinico.py')
pp = importlib.util.module_from_spec(spec); spec.loader.exec_module(pp)


def integral_por_faixas(a0, t0, t1):
    """Rota independente: soma exata por faixa de 5 anos, sem passo numérico."""
    a, b, tot = a0 + t0, a0 + t1, 0.0
    while a < b - 1e-12:
        borda = (int(a // 5) + 1) * 5
        fim = min(borda, b)
        tot += pp.taxa(a) * (fim - a)
        a = fim
    return tot


@pytest.mark.parametrize('a0', [30.5, 44.5, 57.5, 68.5, 79.5])
def test_integral_bate_com_soma_exata_por_faixa(a0):
    for t0, t1 in [(pp.DURACAO, 2 + pp.DURACAO), (0, 17.3)]:
        assert pp.integral(a0, t0, t1, passo=0.001) == pytest.approx(integral_por_faixas(a0, t0, t1), rel=2e-3)


def test_pesos_de_idade_somam_um():
    for c in pp.COORTES.values():
        assert sum(w for _, w in pp.idades(c['faixas'])) == pytest.approx(1.0, abs=1e-3)


def test_conta_de_padaria_ukb_janela_2_anos():
    # Idade média ~57 + 1 ano: taxa ~2,4/mi/ano; 503 mil x 2 anos x 2,4e-6 ~ 2,4 a 4,5
    v = pp.esperado_janela(pp.COORTES['UK Biobank'], 2)
    assert 2.0 < v < 5.0


def test_janela_maior_tem_mais_casos_e_escala_inversa():
    c = pp.COORTES['UK Biobank']
    assert pp.esperado_janela(c, 5) > 2 * pp.esperado_janela(c, 2)
    assert pp.pessoas_para(20, 65, 2) * pp.integral(65, pp.DURACAO, 2 + pp.DURACAO) == pytest.approx(20)


def test_poisson_cauda():
    assert pp.p_pelo_menos(0, 3.0) == pytest.approx(1.0)
    assert pp.p_pelo_menos(1, 3.0) == pytest.approx(1 - 2.718281828 ** -3, rel=1e-6)
