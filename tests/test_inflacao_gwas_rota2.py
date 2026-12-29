"""Protege research/inflacao_gwas_rota2/: P1 refeito das somas por bloco, regra do veredito, P3 refeito, segunda rota, validações e números do texto."""
import hashlib, importlib.util, json, re, sys
from pathlib import Path

import numpy as np
import pytest

R = Path(__file__).resolve().parents[1]
D = R / 'research/inflacao_gwas_rota2'


def _mod(nome):
    s = importlib.util.spec_from_file_location('ig2_' + nome, D / 'scripts' / f'{nome}.py'); m = importlib.util.module_from_spec(s)
    velho = sys.modules.pop('modelo', None); sys.path.insert(0, str(D / 'scripts'))
    try:
        s.loader.exec_module(m)
    finally:
        sys.path.remove(str(D / 'scripts')); sys.modules.pop('modelo', None)
        if velho is not None:
            sys.modules['modelo'] = velho
    return m


def _json(p):
    return json.loads((D / p).read_text(encoding='utf-8'))


def _npz(p):
    with np.load(D / p) as d:
        return {k: d[k] for k in d.files}


def _br(x, casas):
    return f'{x:.{casas}f}'.replace('-', '−').replace('.', ',')


A, B, PA = _mod('analisa'), _mod('baixas'), _mod('pares_ajuste')
M = A.M
TOT, TXT = _json('dados/totais.json'), (D / 'RELATORIO.md').read_text(encoding='utf-8')
VERSOES = {'p1': 'p1_blocos', 'p1_seis': 'p1_blocos_seis', 'p1_maf40': 'p1_blocos_maf40'}
CAL = ('idade', 'duracao')


def test_plano_nao_foi_editado():
    assert hashlib.sha256((D / 'PLANO.md').read_bytes()).hexdigest() == 'c3c171e8d7193713684e95ae67a1f2141ea21e0870748906f8740d9caff536a3'


@pytest.mark.parametrize('res', VERSOES)
def test_p1_refeito_das_somas_por_bloco(res):
    r, e = A.ajuste(_npz(f'dados/{VERSOES[res]}.npz'), TOT, 'scjd', CAL), _json(f'resultados/{res}.json')['calibrado']
    assert r['a'] == pytest.approx(e['a'], abs=2e-4) and r['ic'] == pytest.approx(e['ic'], abs=5e-4) and r['F'] == pytest.approx(e['F'], rel=1e-6)
    assert r['z2_a1'] == pytest.approx(e['z2_a1'], abs=.02)


def test_calibracao_por_conta_direta():
    """F refeito sem usar as funções do projeto."""
    d = _npz('dados/p1_blocos.npz'); nm = list(d['nomes']); k = np.isfinite(d['num'][:, :, 0]).all(1); f = d['num'][k].sum(0) / d['den'][k].sum(0)
    assert f[nm.index('scjd')] / ((f[nm.index('idade')] + f[nm.index('duracao')]) / 2) == pytest.approx(_json('resultados/p1.json')['calibrado']['F'], rel=1e-9)


def test_regra_do_veredito():
    """A regra do plano, caso a caso, e o rótulo que ela dá em cada versão dos dados."""
    v = lambda lo, hi, p, q=9., c=True, w=True: A.veredito({'ic': [lo, hi], 'p_alem_da_uniforme': p, 'z2_a1': q}, c, w)
    assert v(1.04, 1.08, .5) == 'técnico' and v(.98, 1.02, .5, .5) == 'genético' and v(1.01, 1.06, .01) == 'ambos' and v(1.02, 1.07, .5) == 'indeterminado'
    assert v(1.04, 1.08, .5, c=False) == v(1.04, 1.08, .5, w=False) == 'indeterminado'
    rot = {n: _json(f'resultados/{n}.json')['veredito_da_regra'] for n in VERSOES}
    assert rot == {'p1': 'indeterminado', 'p1_seis': 'ambos', 'p1_maf40': 'indeterminado'}


def test_ajuste_recupera_inflacao_conhecida():
    """SIMULAÇÃO: F sorteado do modelo com a = 1,06 e com a = 1 e genética 1/l."""
    d = _npz('dados/p1_blocos.npz'); V = np.array(_json('dados/cov_nula.json')); L, U1, _ = A.desenho(d, TOT, np.ones(len(d['bloco']), bool), M.N_SCJD); C = np.linalg.cholesky(V); rng = np.random.default_rng(4)
    alto = [M.perfil(1.062 + C @ rng.standard_normal(8), V, L, np.ones(12))['ic'][0] > 1 for _ in range(30)]; gen = [M.perfil(1 + 1.5 * U1[:, 0] + C @ rng.standard_normal(8), V, L, np.ones(12))['ic'][0] > 1 for _ in range(30)]
    assert np.mean(alto) >= .8 and np.mean(gen) <= .1


def test_validacao_do_p1_e_criterios_do_plano():
    v = _json('resultados/validacao_p1.json'); t = {k.split(' | ')[0]: x for k, x in v.items() if k.endswith('teto 2.68')}; g = [k for k in t if k.startswith(('uniforme', '1/l', 'MAF'))]
    assert len(g) == 5 and max(t[k]['exclui_1'] for k in g) <= .10 and max(t[k]['exclui_1_acima'] for k in list(g) + ['nada']) <= .03 and t['confundimento 1,062']['exclui_1'] >= .8
    assert f"{_br(100 * t['confundimento 1,062']['exclui_1'], 1)}%" in TXT and f"{_br(100 * max(t[k]['exclui_1'] for k in g), 0)}%" in TXT and f"{_br(100 * t['nada']['exclui_1'], 0)}%" in TXT and f"{_br(100 * t['confundimento 1,062']['inferior_acima_031'], 0)}%" in TXT


def test_direcoes_baixas_refeitas():
    e = _json('resultados/baixas.json')
    for n, arq in (('comum', 'p1_blocos_seis'), ('maf40', 'p1_blocos_maf40')):
        d = _npz(f'dados/{arq}.npz')
        r, x = B.conta(d, 2), e[n]['0,3–0,8']; assert r['diferenca_media'] == pytest.approx(x['diferenca_media'], rel=1e-6) and all(r['F'][g] == pytest.approx(x['F'][g], rel=1e-6) for g in x['F'])
        assert max(v[0] for g, v in r['F'].items() if g != 'scjd') < r['F']['scjd'][0]
        h = B.h2_por_classe(d, TOT, 2, r['diferenca_media'][0]); assert min(v[0] for v in h.values() if v[0]) == pytest.approx(min(v[0] for v in x['h2_necessaria'].values() if v[0]), rel=1e-6)


def test_p3_refeito_das_somas_por_bloco():
    s = _npz('dados/p3_blocos.npz'); P = 4110 / 17679; v0 = 1 / 8220 + 1 / 27138; W = s['w'].sum(); c = s['wyr'].sum() / W; V = s['wyy'].sum() / W - v0 / (s['info'].sum() / s['n'].sum())
    j = (s['wyr'].sum() - s['wyr']) / (W - s['w']); ep = np.sqrt(199 / 200 * ((j - j.mean()) ** 2).sum()); e = _json('resultados/ataques_p3.json')['principal']; o = _json('resultados/secundarios.json')['P3']
    assert (P * V - c) / V == pytest.approx(e['parte_dos_controles'], rel=1e-6) == pytest.approx(o['parte_dos_controles'], rel=1e-6) and ep / V == pytest.approx(e['parte_ep'], rel=1e-6)


def test_p3_por_contagens_simuladas():
    """SIMULAÇÃO: a conta devolve 0 para efeito nos casos e 1 para efeito nos controles."""
    rng = np.random.default_rng(8); m, n1, n0 = 300_000, 4110, 13569; P = n1 / (n1 + n0); p = rng.uniform(.1, .4, m); s = np.sqrt(p * (1 - p)); d = np.sqrt(4e-5) * rng.standard_normal(m) * s; v0 = 1 / (2 * n1) + 1 / (2 * n0)
    for casos, esperado in ((1, 0), (0, 1)):
        f1 = rng.binomial(2 * n1, p + casos * d) / (2 * n1); f0 = rng.binomial(2 * n0, p + (1 - casos) * d) / (2 * n0); y = (f1 - f0) / s; r = (P * f1 + (1 - P) * f0 - p) / s; V = (y ** 2).mean() - v0
        assert (P * V - (y * r).mean()) / V == pytest.approx(esperado, abs=.05)


def test_ataques_do_p3():
    a = _json('resultados/ataques_p3.json'); n = a['controle_negativo']; q = [v for v in a.values() if isinstance(v, dict) and 'parte_dos_controles' in v]
    assert len(q) == 15 and max(v['z'] for v in q) < -2.4 and all(v['parte_dos_controles'] - 1.96 * v['parte_ep'] > 0 for v in q)
    assert all(abs(n[g]['z']) < 1.96 for g in ('crohn', 'lbd', 'idade', 'duracao')) and n['als']['z'] < -9 and abs(n['als']['corr_prevista'] - n['als']['corr_z']) < 1.96 * n['als']['corr_ep']
    x = [v['parte_dos_controles'] for v in q]; assert f"{_br(100 * min(x), 0)}% e {_br(100 * max(x), 0)}%" in TXT and _br(n['als']['z'], 1) in TXT and _br(n['als']['corr_prevista'], 3) in TXT and _br(n['als']['corr_z'], 3) in TXT


def test_segunda_rota_refeita():
    d, e = _npz('dados/pares_maf40.npz'), _json('resultados/pares.json')['ajustes']; F, _ = PA.razao(d, 'scjd', CAL); x = e['scjd / idade+duracao']; assert F == pytest.approx(x['F'], rel=1e-9)
    S = _json('resultados/pares_previsto.json'); L = np.array(S['classes'])[:3]; F, V = PA.razao(d, 'scjd', CAL); r = PA.M.perfil(F[:3], V[:3, :3], L, np.ones(12), larg=.6)
    assert r['a'] == pytest.approx(x['3 classes']['a'], abs=1e-3) and r['ic'] == pytest.approx(x['3 classes']['ic'], abs=2e-3) and x['3 classes']['ic'][0] < 1 < x['3 classes']['ic'][1]
    assert _br(x['3 classes']['a'], 3) in TXT and f"{_br(x['3 classes']['ic'][0], 3)} a {_br(x['3 classes']['ic'][1], 3)}" in TXT


def test_h2_necessaria_e_loci_no_texto():
    h, l = _json('resultados/h2_necessaria.json')['arquiteturas'], _json('resultados/loci.json')
    assert _br(h['1/l']['h2_obs'], 1) in TXT and _br(h['1/l']['h2_susc'], 2) in TXT
    for n, o in l['loci'].items():
        assert max(o['p_corrigido'].values()) < 5e-8 and _br(o['divisor_que_derruba'], 2) in TXT
        for p in (o['p'], o['p_corrigido']['a_central'], o['p_corrigido']['a_superior']):
            m, x = f'{p:.1e}'.split('e'); assert f"{m.replace('.', ',')}×10{str(int(x)).replace('-', '⁻').translate(str.maketrans('0123456789', '⁰¹²³⁴⁵⁶⁷⁸⁹'))}" in TXT, (n, p)
    assert all(f'{l["sugestivos"][k]}' in TXT for k in ('arquivo', 'a_central', 'a_superior')) and l['divisores']['a_central'] == pytest.approx(_json('resultados/p1.json')['calibrado']['a'])


def test_numeros_do_texto():
    for n in VERSOES:
        c = _json(f'resultados/{n}.json')['calibrado']; assert f"{_br(c['a'], 3)} ({_br(c['ic'][0], 3)} a {_br(c['ic'][1], 3)})" in TXT, n
    s = _json('resultados/secundarios.json'); g = _json('resultados/sldsc.json'); e = _json('resultados/baixas.json')
    assert f"{_br(100 * s['P3']['parte_dos_controles'], 0)}%" in TXT and _br(s['P2']['inclinacao']['b'], 2) in TXT and _br(s['P2']['inclinacao']['z'], 1) in TXT
    assert f"{_br(g['scjd']['baselineLD']['intercepto'], 3)} (ep {_br(g['scjd']['baselineLD']['ep'], 3)})" in TXT
    for x in (e[n]['0,3–0,8'] for n in ('comum', 'maf40')):
        m, ep = x['diferenca_media']; assert f"{_br(m, 3)} (ep {_br(ep, 3)})" in TXT and _br(min(v[0] for v in x['h2_necessaria'].values() if v[0]), 1) in TXT
    c = _json('resultados/p1.json')['sensibilidade']
    for k in ('calibrado só por idade', 'calibrado só por duracao', 'só autovalor acima de 0,8', 'h2 de suscetibilidade até 0,5', 'sem teto de h2'):
        assert f"{_br(c[k]['a'], 3)} ({_br(c[k]['ic'][0], 3)} a {_br(c[k]['ic'][1], 3)})" in TXT, k


def test_derivados_do_texto():
    fator, x = _json('resultados/h2_necessaria.json')['fator'], _json('resultados/baixas.json')['comum']['0,3–0,8']; m, ep = x['diferenca_media']; h = min(v[0] for v in x['h2_necessaria'].values() if v[0])
    assert f'{_br(h * fator, 2)} na escala de suscetibilidade ({_br(h * fator * (m - 1.96 * ep) / m, 2)} se' in TXT
    H2 = _mod('h2_com_a'); b = json.loads((R / 'research/teto_herdabilidade/dados/blocos.json').read_text())['E1_genoma']; c = _json('resultados/p1.json')['calibrado']
    v = [H2.h2_dado(b, a) for a in (c['a'], c['ic'][1], c['ic'][0])]; assert f'{_br(v[0], 2)} ({_br(v[1], 2)} a {_br(v[2], 2)})' in TXT
    assert H2.h2_dado(b, H2.L.h2_dos_blocos(b)['a']) == pytest.approx(H2.L.h2_dos_blocos(b)['h2'])
    a = _json('resultados/ataques_p3.json')['controle_negativo']['als']; assert f"{_br(a['controles_compartilhados_implicados'] / 1000, 1)} mil controles" in TXT
    g = _json('resultados/p1_seis.json')['bruto']['crohn']['F']; assert f'{100 * (g[-1] - 1):.0f}%' in TXT and abs(g[0] - 1) < .02
    r = _json('resultados/p1.json'); q = r['bruto']['scjd']; assert f"{_br(q['a'], 3)} ({_br(q['ic'][0], 3)} a {_br(q['ic'][1], 3)})" in TXT and q['ic'][0] < 1
    l = list(r['sem_um_cromossomo'].values()); assert f'{_br(min(l), 3)} e {_br(max(l), 3)}' in TXT
    k = _json('resultados/p1_maf40.json'); assert _br(k['calibrado']['ic'][0] - 1, 3) in TXT and k['calibrado']['ic'][0] < 1.031 and not k['controle_ok']
    s = _json('resultados/loci.json')['loci']['GAL3ST1']['snp_da_tabela']; assert _br(s['desvio_controles'], 3) in TXT and _br(s['dp_tipico'], 3) in TXT

    d = -_json('resultados/ataques_p3.json')['principal']['cov'] * 2 * 17679; assert f'diferença de {100 * d:.0f} pontos' in TXT


def test_sha256_das_entradas():
    linhas = (D / 'dados/sha256_entradas.txt').read_text(encoding='utf-8').splitlines(); assert len(linhas) == 12 and all(re.match(r'[0-9a-f]{64}  \S', x) for x in linhas)


# ------------------------------------------------------------------ emenda 4
def test_sinal_trocado_nos_arquivos_so_de_casos():
    d = _json('resultados/confere_sinal.json')['arquivos']
    for g, n, nd, e in (('GCST90435377', '37.373', '1.111', '97,0%'), ('GCST90435378', '18.941', '1.434', '92,4%')):
        x = d[g]; c = x['concordancia']; assert (f"{x['pares']:,}".replace(',', '.'), f"{x['pares_em_que_as_leituras_divergem']:,}".replace(',', '.'), _br(100 * c['effect_allele'], 1) + '%') == (n, nd, e)
        assert c['alelo_menor'] == 1 and round((1 - c['effect_allele']) * x['pares']) == x['pares_em_que_as_leituras_divergem'] and x['frequencia_depositada_max'] < .43 < .5
        assert f'| {g} | {n} | {e} | 100% | {nd}, todos' in TXT


def test_referencia_da_inflacao_difusa_no_p3():
    """SIMULAÇÃO: inflar só o ruído, igual nos dois grupos, devolve P = 23%, e não 0%."""
    rng = np.random.default_rng(3); m, n1, n0 = 400_000, 4110, 13569; P = n1 / (n1 + n0); k = 1.5; e1, e0 = (rng.standard_normal(m) * np.sqrt(k / (2 * n)) for n in (n1, n0))
    y, r = e1 - e0, P * e1 + (1 - P) * e0; V = (y ** 2).mean() - (1 / (2 * n1) + 1 / (2 * n0)); assert (P * V - (y * r).mean()) / V == pytest.approx(P, abs=.01) and round(100 * P) == 23 and '23%' in TXT


def test_metades_dos_blocos():
    s = _json('resultados/p1.json')['sensibilidade']; p, i = s['blocos pares'], s['blocos ímpares']
    assert ' / '.join(f"{_br(x['a'], 3)} ({_br(x['ic'][0], 3)} a {_br(x['ic'][1], 3)})" for x in (p, i)) in TXT and i['ic'][0] < 1
