"""Protege research/inflacao_gwas/APENDICE_JONES2020.md: contas refeitas da tabela transcrita e números do texto."""
import importlib, json, sys
from pathlib import Path

import pytest

R = Path(__file__).resolve().parents[1]
D = R / 'research/inflacao_gwas'


def _mod():
    """apendice importa testa e ajuste pelo nome; o caminho e os nomes saem de sys depois."""
    antes = {n: sys.modules.pop(n, None) for n in ('ajuste', 'testa', 'apendice')}
    sys.path.insert(0, str(D / 'scripts'))
    try:
        return importlib.import_module('apendice')
    finally:
        sys.path.remove(str(D / 'scripts'))
        for n, m in antes.items():
            sys.modules.pop(n, None)
            if m is not None:
                sys.modules[n] = m


AP = _mod()
RES = json.loads((D / 'resultados/apendice.json').read_text(encoding='utf-8'))
FONTE = json.loads((D / 'dados/jones2020_apendice.json').read_text(encoding='utf-8'))
TXT = (D / 'APENDICE_JONES2020.md').read_text(encoding='utf-8')


def _br(x, casas):
    return f'{x:.{casas}f}'.replace('.', ',')


def test_resultado_refeito_dos_dados(tmp_path):
    AP.main(str(D / 'dados'), str(D / 'resultados/loci.json'), str(R / 'research/teto_herdabilidade/resultados/h2.json'), str(tmp_path / 'r.json'))
    novo = json.loads((tmp_path / 'r.json').read_text(encoding='utf-8'))

    def compara(a, b):
        if isinstance(b, dict):
            assert a.keys() == b.keys(); [compara(a[k], b[k]) for k in b]
        elif isinstance(b, (int, float, list)):
            assert a == pytest.approx(b, rel=1e-6)
        else:
            assert a == b
    compara(novo, RES)


def test_tabela_dos_controles():
    t = FONTE['tabela_s1_descoberta']; n0, nc = sum(c['n'] for c in t['controles']), sum(t['casos'].values())
    assert (nc, n0) == (RES['casos'], RES['controles']) == (4107, 13582) and '4.107 na tabela' in TXT and '13.582 na tabela' in TXT
    assert RES['controles_no_array_dos_casos'] == 1163 and f"1.163, ou **{_br(100 * 1163 / n0, 1)}%**" in TXT
    uk = RES['reino_unido']; assert f"{100 * uk['casos']:.0f}% dos casos e {100 * uk['controles']:.0f}% dos controles" in TXT
    assert RES['casos_sem_controle_do_pais'] == 154 and '154 casos (Suíça e Áustria)' in TXT


def test_escala_do_h2_publicado():
    """O fator confere com o de ../teto_herdabilidade (validado lá por simulação), e o texto traz os valores exigidos."""
    e = RES['escala']; u = FONTE['sumher']; assert e['fator'] == pytest.approx(AP.fator_liab(u['prevalencia'], u['proporcao_de_casos']))
    rev = json.loads((R / 'research/teto_herdabilidade/resultados/revisao.json').read_text(encoding='utf-8'))['suscetibilidade']['publicado']
    assert .26 * AP.fator_liab(1 / 7000, 4110 / 17679) == pytest.approx(rev['0.26']['1/7000'], rel=1e-6)
    a, b = e['LDAK'], e['GCTA']; q = 'observado_se_publicado_fosse_suscetibilidade'
    assert f"seria {_br(a[q], 2)} e {_br(b[q], 2)}, e o χ² médio, {_br(a['chi2_medio_exigido'], 2)} e {_br(b['chi2_medio_exigido'], 2)}" in TXT
    assert _br(a['chi2_medio_do_arquivo'], 2) == '1,08' and f"({_br(a['nosso_observado'], 3)} e {_br(b['nosso_observado'], 3)})" in TXT


def test_composicao_por_pais():
    c = RES['composicao']; a, b = c['França e Suíça como sul'], c['país = grupo']; P = json.loads((D / 'resultados/teste.json').read_text(encoding='utf-8'))['principal']
    assert f"| Frequências do arquivo, 72% (principal) | {_br(P['h2min'], 2)} | {_br(100 * P['c_so_c'], 1)}% | técnico |" in TXT
    for r, p in ((a, 79), (b, 86)):
        assert round(100 * r['mistura'][0]) == p and sum(r['mistura']) == pytest.approx(1)
        assert f"| Tabela de países, {p}% | {_br(r['h2min'], 2)} | {_br(100 * r['c_so_c'], 1)}% | {r['veredito']} |" in TXT
    assert f"χ² de {_br(b['chi2_livre'], 1)}, acima do limite de 16" in TXT and b['chi2_livre'] > 16 > a['chi2_livre']


def test_qq_publicado_contra_o_arquivo():
    q, f = RES['qq'], FONTE['figura_s1_qq']
    assert abs(q['arquivo']['observado 5'] - f['azul_todos_os_snps']['esperado']) < .02 and abs(q['arquivo']['observado 3'] - f['magenta_sem_os_tres_loci']['esperado']) < .02
    assert q['se_lambda_1_026']['observado 3'] - f['magenta_sem_os_tres_loci']['esperado'] > .1
    assert all(f'10^−{v}' in TXT for v in ('2,78', _br(q['arquivo']['observado 3'], 2), _br(q['se_lambda_1_026']['observado 3'], 2))) and '(4,47 nos dois)' in TXT


def test_relatorios_apontam_para_a_leitura():
    for p in ('research/inflacao_gwas/RELATORIO.md', 'research/inflacao_gwas_rota2/RELATORIO.md', 'research/teto_herdabilidade/RELATORIO.md', 'FINDINGS.md', 'OPEN_QUESTIONS.md'):
        t = (R / p).read_text(encoding='utf-8'); assert 'APENDICE_JONES2020.md' in t and 'não foi lido' not in t, p
