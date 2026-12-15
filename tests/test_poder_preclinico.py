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


def test_ancora_dos_numeros_publicados(tmp_path):
    import json
    out = tmp_path / 'poder.json'
    pp.main(str(out))
    novo = json.load(open(out))
    gravado = json.load(open(R / 'research/poder_preclinico/resultados/poder.json'))
    j = novo['janelas']
    assert j['2']['total'] == pytest.approx(6.22, abs=0.005)
    assert j['5']['total'] == pytest.approx(17.30, abs=0.005)
    assert j['2']['UK Biobank'] == pytest.approx(3.53, abs=0.005)
    assert j['2']['China Kadoorie Biobank'] == pytest.approx(2.59, abs=0.005)
    assert novo['conferencia_ukb']['esperado_scjd'] == pytest.approx(42.7, abs=0.05)
    assert novo['recalibrado_pior_caso']['2'] == pytest.approx(7.58, abs=0.005)
    assert novo['recalibrado_pior_caso']['5'] == pytest.approx(21.08, abs=0.005)
    assert novo['p_ao_menos_20']['2'] == pytest.approx(0.00013, abs=0.000005)
    assert novo['p_ao_menos_20']['5'] == pytest.approx(0.62, abs=0.005)
    assert novo['escala']['65']['2'] == pytest.approx(1.37e6, rel=0.005)
    assert novo['amostras_65_para_dobrar']['2'] == pytest.approx(426e3, rel=0.003)
    assert novo['sensibilidade_janela_10']['total'] == pytest.approx(40.7, abs=0.05)
    rel = (R / 'research/poder_preclinico/RELATORIO.md').read_text(encoding='utf-8')
    assert f"{novo['sensibilidade_janela_10']['total']:.1f}".replace('.', ',') + ' casos' in rel

    def plano(d, pre=''):
        for k, v in d.items():
            if isinstance(v, dict):
                yield from plano(v, pre + k + '/')
            else:
                yield pre + k, v
    assert dict(plano(novo)) == pytest.approx(dict(plano(gravado)), rel=1e-9)
    txt = (R / 'research/poder_preclinico/resultados/poder.txt').read_text(encoding='utf-8')
    assert (tmp_path / 'poder.txt').read_text(encoding='utf-8') == txt


def test_numeros_do_texto_batem_com_o_calculo():
    import json, re
    g = json.load(open(R / 'research/poder_preclinico/resultados/poder.json'))
    j, pc = g['janelas'], g['recalibrado_pior_caso']
    inteiros = {round(j['2']['total']), round(j['5']['total']), round(pc['5']),
                round(g['conferencia_ukb']['esperado_scjd']), g['conferencia_ukb']['observado_cid_A81_0']}
    assert inteiros == {6, 17, 21, 43, 52}
    for nome in ('README.md', 'README.pt-BR.md', 'README.es.md'):
        par = [l for l in open(R / nome, encoding='utf-8') if 'poder_preclinico/RELATORIO.md' in l]
        assert len(par) == 1, nome
        seq = [int(x) for x in re.findall(r'(?<![\d.,])(\d+)(?![\d.,])', par[0])]
        ordem = [round(j['2']['total']), round(j['5']['total']),
                 round(g['conferencia_ukb']['esperado_scjd']), g['conferencia_ukb']['observado_cid_A81_0'],
                 round(pc['5'])]
        it = iter(seq)
        assert all(n in it for n in ordem), (nome, ordem, seq)  # na ordem: 2 anos, 5 anos, esperado, observado, pior caso 5 anos
        w10 = f"{g['sensibilidade_janela_10']['total']:.1f}"
        assert (w10 if nome == 'README.md' else w10.replace('.', ',')) + ' ' in par[0], nome
    achados = (R / 'FINDINGS.md').read_text(encoding='utf-8')
    assert f"about {g['sensibilidade_janela_10']['total']:.1f} cases" in achados
    rel = open(R / 'research/poder_preclinico/RELATORIO.md', encoding='utf-8').read()
    br = lambda x, d=1: f'{x:.{d}f}'.replace('.', ',')
    linhas = {l.split('|')[1].strip(): [c.strip().strip('*') for c in l.split('|')[2:-1]]
              for l in rel.splitlines() if l.startswith('| ') and '---' not in l}
    cel = lambda chave: next(v for k, v in linhas.items() if k.startswith(chave))
    assert cel('UK Biobank')[1:] == [br(j['2']['UK Biobank']), br(j['5']['UK Biobank'])]
    assert cel('China Kadoorie')[1:] == [br(j['2']['China Kadoorie Biobank']), br(j['5']['China Kadoorie Biobank'])]
    assert cel('CKB, ressurvey')[1:] == [br(j['2']['CKB ressurvey 2008']), br(j['5']['CKB ressurvey 2008'])]
    assert cel('**Total**')[1:] == [br(j['2']['total']), br(j['5']['total'])]
    assert cel('Total no pior caso')[1:] == [br(pc['2']), br(pc['5'])]
    for v, d in ((g['conferencia_ukb']['esperado_scjd'], 1), (g['conferencia_ukb']['razao_obs_esp'], 2)):
        assert br(v, d) in rel, br(v, d)
    assert f"~{round(g['amostras_65_para_dobrar']['2'] / 1e3)} mil" in rel
    p2, p5 = (f"{pp.teto2(g['p_ao_menos_20'][j]):.2g}".replace('.', ',') for j in ('2', '5'))
    assert re.search(rf'(?<![\d,]){re.escape(p2)}(?![\d,]) na janela de 2 anos; (?<![\d,]){re.escape(p5)}(?![\d,]) na de 5', rel), (p2, p5)


def test_limite_superior_arredonda_para_cima():
    assert pp.teto2(0.00012734) == pytest.approx(0.00013)
    assert pp.teto2(0.62204168) == pytest.approx(0.63)
    assert pp.teto2(0.5) == pytest.approx(0.5)
