"""Protege research/teto_herdabilidade/: LDSC refeito das somas por bloco, teto refeito por Monte Carlo, simulação recontada e números do texto."""
import csv, gzip, hashlib, importlib.util, json
from pathlib import Path

import numpy as np
import pytest

R = Path(__file__).resolve().parents[1]
D = R / 'research/teto_herdabilidade'


def _mod(nome):
    s = importlib.util.spec_from_file_location('th_' + nome, D / 'scripts' / f'{nome}.py')
    m = importlib.util.module_from_spec(s); s.loader.exec_module(m)
    return m


def _json(p):
    return json.loads((D / p).read_text(encoding='utf-8'))


L, T = _mod('ldsc_min'), _mod('teto')
H, TETO, TXT = _json('resultados/h2.json'), _json('resultados/teto.json'), (D / 'RELATORIO.md').read_text(encoding='utf-8')
F129, R129 = T.comp129(json.loads((R / 'research/onda2_prnp/dados/sombra_resumo.json').read_text()))


def _br(x, casas):
    return f'{x:.{casas}f}'.replace('-', '−').replace('.', ',')


def test_plano_nao_foi_editado():
    assert hashlib.sha256((D / 'PLANO.md').read_bytes()).hexdigest() == 'b6e9562f8ea4b13d231cd0518767e2a3d68d850898af230285030e468858b375'


def test_ldsc_recupera_parametros_conhecidos():
    """Dados sorteados do próprio modelo: h2 e intercepto voltam dentro de 4 erros-padrão."""
    rng = np.random.default_rng(3); n, M, N = 200_000, 1_000_000, 50_000
    l = 1 + rng.gamma(2, 10, n)
    x = (1.05 + .3 * N / M * l) * rng.chisquare(1, n)
    livre, fixo = L.ldsc(x, l, l, N, M), L.ldsc(x, l, l, N, M, intercepto=1.05)
    assert abs(livre['h2'] - .3) < 4 * livre['ep'] and abs(livre['a'] - 1.05) < 4 * livre['ep_a']
    assert abs(fixo['h2'] - .3) < 4 * fixo['ep'] and fixo['ep'] < livre['ep']


@pytest.mark.parametrize('nome', ['E1_genoma', 'E1_sem_PRNP', 'E2_genoma', 'E2_sem_PRNP', 'E3_genoma', 'E3_sem_PRNP', 'E4_genoma', 'E4_sem_PRNP'])
def test_h2_refeito_das_somas_por_bloco(nome):
    r, e = L.h2_dos_blocos(_json('dados/blocos.json')[nome]), H['estimadores'][nome]
    assert r['h2'] == pytest.approx(e['h2'], rel=1e-5) and r['ep'] == pytest.approx(e['ep'], rel=1e-5) and r['a'] == pytest.approx(e['a'], rel=1e-6)
    of = _json('resultados/oficial.json').get(nome)
    assert (of is None) == nome.startswith('E4')
    if of:
        assert r['h2'] == pytest.approx(of['oficial_h2'], rel=1e-5) and r['ep'] == pytest.approx(of['oficial_ep'], rel=1e-5)


def test_teto_por_monte_carlo():
    """Outro método: sorteia 4 milhões de pessoas e mede o RR do 1% do topo e a AUC."""
    c = TETO['cenarios']['E4 central']; rng = np.random.default_rng(5); n = 4_000_000
    lr = np.log(R129)[rng.choice(3, n, p=F129)] + rng.normal(-c['s2'] / 2, np.sqrt(c['s2']), n)
    rr = np.exp(lr); assert rr.mean() == pytest.approx(1, abs=.01)
    assert np.sort(rr)[-n // 100:].mean() == pytest.approx(c['topos']['0.01']['rr'], rel=.02)
    casos = rng.choice(lr[:1_000_000], 400_000, p=rr[:1_000_000] / rr[:1_000_000].sum()); co = lr[-400_000:]
    assert (casos > co).mean() == pytest.approx(c['auc'], abs=.004)


def test_teto_sem_escore_e_o_do_codon_129():
    velho = json.loads((R / 'research/teto_prevencao/resultados/teto.json').read_text())['cenarios']['só códon 129']
    assert T.topo(0, F129, R129, .01) == pytest.approx(velho['topos']['1%']['rr_medio'])
    assert T.topo(1e-9, F129, R129, .01) == pytest.approx(T.topo(0, F129, R129, .01), rel=1e-3)
    assert T.auc(0, F129, R129) == pytest.approx(velho['auc'], abs=1e-3)


def test_regras_do_plano():
    e = H['estimadores']; k = H['N'] / H['diag']['nef_mediana']
    # D1: escala observada
    assert min(abs(e[q]['h2'] - .26) / np.hypot(e[q]['ep'], .014) for q in ('E2_genoma', 'E4_genoma')) <= 2
    assert all(e[f'{q}_genoma']['h2'] + 1.96 * e[f'{q}_genoma']['ep'] < .69 for q in ('E1', 'E2', 'E3', 'E4'))
    # D2: refeito do zero, no mais favorável dos quatro
    n = {q: T.tp.ensaio(T.topo((e[f'{q}_sem_PRNP']['h2'] + 1.96 * e[f'{q}_sem_PRNP']['ep']) * k, F129, R129, .01), T.INC65)['n_participantes'] for q in ('E1', 'E2', 'E3', 'E4')}
    assert min(n, key=n.get) == 'E4' and n['E4'] == pytest.approx(TETO['D2']['participantes_mais_favoravel']) and n['E4'] > 100_000
    assert TETO['D2']['veredito'] == 'inviável mesmo com genética perfeita'
    assert T.tp.ensaio(T.topo(TETO['h2obs_que_vira_D2'] * k, F129, R129, .01), T.INC65)['n_participantes'] == pytest.approx(100_000, rel=1e-4)
    # T1 negativo e T4
    assert all(v['p'] > .05 / 3 and abs(v['z']) <= .16 for v in _json('resultados/t1.json')['eixos'].values())
    c = _json('resultados/controles.json'); assert sum(v['E1']['z'] >= 3 for v in c.values()) == 2


def test_simulacao_recontada_das_replicas():
    reps = json.loads(gzip.open(D / 'dados/replicas.json.gz').read())
    tab = list(csv.DictReader(open(D / 'resultados/simulacao.tsv', encoding='utf-8'), delimiter='\t')); assert len(tab) == len(reps) == 19
    ext, tot = {}, {}
    for r, t in zip(reps, tab):
        v = np.array(r['valores']); x = int(((v[:, 0] <= .0415) & (v[:, 2] >= 1.0617)).sum())
        assert (r['arquitetura'], r['ld'], len(v), x) == (t['arquitetura'], t['ld'], int(t['replicas']), int(t['extremos']))
        k = (r['arquitetura'], r['ld'], r['inflacao'], r['h2']); ext[k], tot[k] = x, len(v)
    esp = [k for k in ext if k[0] in ('todos', 'esparsa0.01', 'esparsa0.001') and k[2] == 1]
    assert sum(ext[k] for k in esp) == 0 and sum(tot[k] for k in esp) == 1200 and '0 em 1.200' in TXT
    assert ext['ld_baixo', 'FIN', 1.0, .26] == 44 and '**44 em 100**' in TXT
    assert ext['gama1', 'EUR', 1.0, .3737] == 94 and '**94 em 200**' in TXT
    assert ext['gama0.75', 'EUR', 1.0, .333] == 3 and '| 3 em 200 |' in TXT


def test_numeros_do_texto():
    e, c = H['estimadores'], TETO['cenarios']
    for q, a in (('E1', None), ('E3', None), ('E2', 'fixo'), ('E4', 'fixo')):
        x = e[f'{q}_genoma']; lin = next(l for l in TXT.splitlines() if l.startswith(f'| {q}, ') and 'LD' in l and ('livre' in l or 'fixo' in l))
        assert f"{_br(x['h2'], 3)} ({_br(x['ep'], 3)})" in lin
        if a is None:
            assert f"{_br(x['a'], 3)} ({_br(x['ep_a'], 3)})" in lin
    x = e['E1_genoma']; assert round(100 * (x['a'] - 1) / (x['chi2_medio'] - 1)) == 80 and 'Em E1, 80%' in TXT
    s = [v['h2'] for k, v in H['sensibilidade'].items() if k.startswith('E1')]
    assert f'entre {_br(min(s), 3)} e {_br(max(s), 3)}' in TXT
    for nome, k in (('E1, central', 'E1 central'), ('E1, limite superior', 'E1 sup95'), ('E4, central', 'E4 central'), ('E4, limite superior', 'E4 sup95')):
        lin = next(l for l in TXT.splitlines() if l.startswith('| ' + nome)); t = c[k]['topos']['0.01']
        assert [_br(c[k]['h2obs'], 3), _br(c[k]['auc'], 2), _br(t['rr'], 1), f"{t['participantes'] / 1e3:.0f} mil"] == [v.strip(' *') for v in lin.split('|')[2:6]]
    b = TETO['estresse']['LD baixo g=1, sup95']; assert f"| {_br(b['h2obs'], 3)} | | {_br(b['topos']['0.01']['rr'], 1)} | {b['topos']['0.01']['participantes'] / 1e3:.0f} mil |" in TXT
    assert _br(TETO['D1']['publicado_em_suscetibilidade']['1/7000'], 3) == '0,097' and _br(TETO['D1']['chi2_medio_previsto'], 2) == '1,25'
    assert _br(TETO['h2obs_que_vira_D2'], 2) == '0,61' and 'teria de ser 0,61' in TXT
    ct = _json('resultados/controles.json')
    assert [round(100 * ct[k]['fracao_inflacao_no_intercepto']) for k in ('crohn', 'als', 'lbd')] == [26, 28, -2]
    assert [_br(ct[k]['E1']['z'], 1) for k in ('crohn', 'als', 'lbd')] == ['11,8', '4,2', '2,3']
    assert [_br(ct[k]['E1']['h2'] / ct[k]['E2']['h2'], 2) for k in ('crohn', 'als', 'lbd')] == ['0,69', '0,71', '1,02']
    t5 = _json('resultados/t5.json')
    assert all(t5['loci'][k]['p_corrigido_sup95'] < 5e-8 for k in ('PRNP', 'STX6', 'GAL3ST1')) and f"{t5['loci']['STX6']['p_corrigido']:.1e}" == '2.0e-08'
    assert list(t5['sugestivos_1e-5'].values()) == [213, 141] and 'de 213 para 141' in TXT
    g = TETO['gwas']; assert [round(g[k]['60000']['casos_para_metade'] / 1e3) for k in ('E4 central', 'E1 sup95')] == [40, 87]


# ------------------------------------------------------------------ emenda 3
REV = _json('resultados/revisao.json')
V = _mod('revisao')


def _cond(c, anos, topo, hr=.5):
    return next(x['participantes'] for x in REV['condicoes'] if (x['cenario'], x['anos'], x['topo'], x['hr']) == (c, anos, topo, hr))


def test_revisao_condicoes_do_veredito():
    """A tabela de condições é a do JSON, o JSON sai da fórmula, e o veredito vira com 10 anos."""
    novo = V.condicoes(TETO['cenarios'], F129, R129)
    assert [x['participantes'] for x in novo] == pytest.approx([x['participantes'] for x in REV['condicoes']])
    corpo = TXT[TXT.index('O veredito não resiste'):]
    for rot, c in (('E1, central', 'E1 central'), ('E1, limite superior', 'E1 sup95'), ('E4, central', 'E4 central'), ('E4, limite superior', 'E4 sup95')):
        lin = next(l for l in corpo.splitlines() if l.startswith(f'| {rot} |'))
        assert [v.strip() for v in lin.split('|')[2:6]] == [f'{_cond(c, a, q) / 1e3:.0f} mil' for q in (.01, .001) for a in (5, 10)]
    assert _cond('E4 sup95', 5, .01) > 100_000 > _cond('E4 sup95', 10, .01)
    assert min(x['participantes'] for x in REV['condicoes'] if x['hr'] == .7) > 100_000
    assert min(x['participantes'] for x in REV['condicoes'] if x['cenario'].startswith('E1')) > 100_000
    g = [x['genotipar'] / 1e6 for x in REV['condicoes'] if x['topo'] == .001 and x['hr'] == .5]
    assert (round(min(g)), round(max(g))) == (38, 573) and 'de 38 a 573 milhões' in TXT


def test_revisao_ldsc_dos_autores():
    """0,18 publicado: intercepto implícito, conferido contra o ajuste com intercepto fixo em 1 (outra rota)."""
    b = _json('dados/blocos.json')['E1_genoma']
    assert V.intercepto_para(H['estimadores']['E2_genoma']['h2'], b)['intercepto'] == pytest.approx(1, abs=.003)
    t, n = REV['ldsc_018']['N total'], REV['ldsc_018']['N efetivo 4NP(1-P)']
    assert t == pytest.approx(V.intercepto_para(.18, b))
    assert (_br(t['intercepto'], 3), _br(n['intercepto'], 3)) == ('1,016', '1,033') and '1,016 (1,033 com N efetivo)' in TXT
    assert (_br(t['h2_acima_do_livre_em_ep'], 1), _br(n['h2_acima_do_livre_em_ep'], 1)) == ('3,4', '2,2') and '3,4 erros-padrão' in TXT
    fi = REV['fracao_intercepto']; assert [round(100 * v) for v in (fi['valor'], *fi['ic95'])] == [80, 58, 102] and 'IC95% de 58% a 102%' in TXT


def test_revisao_escala_de_suscetibilidade():
    """0,263 (suscetibilidade) e 0,26 (observada) não são a mesma coisa; a curva é refeita por Monte Carlo."""
    s = REV['suscetibilidade']; pub = json.loads((R / 'research/teto_prevencao/resultados/teto.json').read_text())
    assert V.r2_loci(pub, ('STX6', 'GAL3ST1'), V.K) == pytest.approx(s['loci3'])
    assert [_br(s[k], 4) for k in ('loci3', 'so129')] == ['0,0173', '0,0159']
    assert [_br(s['R2_para_100_mil'][a], 3) for a in ('5', '10')] == ['0,263', '0,141']
    assert [_br(s['publicado'][h]['1/7000'], 3) for h in ('0.26', '0.18')] == ['0,097', '0,067']
    assert all(x in TXT for x in ('0,0173', '0,0159', '0,263', '0,141', '0,097', '0,067'))
    from scipy.stats import norm
    rng = np.random.default_rng(11); g = np.sort(rng.normal(0, .3 ** .5, 4_000_000))[-40_000:]
    rr = norm.sf((norm.isf(V.K) - g) / .7 ** .5).mean() / V.K
    assert rr == pytest.approx(next(c['rr1'] for c in s['curva'] if c['R2'] == .3), rel=.03)


def test_figura_e_texto_sobre_ld_baixo():
    """A frase sobre LD segue a tabela: já inflado na primeira faixa, média mais alta na última."""
    f = list(csv.DictReader(open(D / 'dados/faixas_ld.tsv'), delimiter='\t')); x = [float(r['chi2']) for r in f]
    assert (_br(x[0], 3), _br(x[-1], 3), _br(float(f[-1]['ep']), 3)) == ('1,090', '1,225', '0,106') and max(x) == x[-1]
    assert all(v in TXT for v in ('1,090', '1,225', '0,106')) and 'inflação é maior' not in TXT
