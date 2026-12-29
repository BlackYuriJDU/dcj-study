"""Protege research/inflacao_gwas/: ajuste refeito das somas por bloco, verdade conhecida, controles reais, loci e números do texto."""
import hashlib, importlib, json, sys
from pathlib import Path

import numpy as np
import pytest
from scipy.stats import multivariate_normal, norm

R = Path(__file__).resolve().parents[1]
D = R / 'research/inflacao_gwas'


def _mods():
    """ajuste, testa, ataques e loci se importam pelo nome; o caminho e os nomes saem de sys depois."""
    antes = {n: sys.modules.pop(n, None) for n in ('ajuste', 'testa', 'ataques', 'loci')}
    sys.path.insert(0, str(D / 'scripts'))
    try:
        return [importlib.import_module(n) for n in antes]
    finally:
        sys.path.remove(str(D / 'scripts'))
        for n, m in antes.items():
            sys.modules.pop(n, None)
            if m is not None:
                sys.modules[n] = m


A, T, AT, LO = _mods()
_j = lambda n: json.loads((D / 'resultados' / n).read_text(encoding='utf-8'))
TESTE, ATQ, LOCI, SIM = (_j(f'{n}.json') for n in ('teste', 'ataques', 'loci', 'simulacao'))
TXT = (D / 'RELATORIO.md').read_text(encoding='utf-8')
P = TESTE['principal']


def _z(n):
    with np.load(D / 'dados' / n) as f:
        return dict(f)


B, S = _z('base.npz'), _z('somas_scjd.npz')


def _br(x, casas):
    return f'{x:.{casas}f}'.replace('-', '−').replace('.', ',')


def _lin(comeco):
    return next(l for l in TXT.splitlines() if l.startswith('| ' + comeco))


def _cel(comeco):
    return [v.strip(' *') for v in _lin(comeco).split('|')[1:-1]]


def _med(k):
    return float(np.median(SIM[k]['h2min']))


def test_plano_nao_foi_editado():
    assert hashlib.sha256((D / 'PLANO.md').read_bytes()).hexdigest() == '1b20ca4b47c7603890b69bed2b19e79b9773d67d98f08f8bf4e066cb0a2df4df'


def test_principal_refeito_das_somas():
    s, mcl, nb = T.dados(B, S)
    r = T.testa(s, 17679, mcl, jack=False)
    assert nb == TESTE['blocos'] == 1670 and int(s[0].sum()) == 373190
    for k in ('h2min', 'c', 'c_so_c', 'chi2_livre', 'chi2_genetica', 'chi2_so_c', 'theta'):
        assert r[k] == pytest.approx(P[k], rel=1e-3), k
    # erro-padrão da inflação sem genética, refeito por jackknife
    assert A.jack_c(s, 17679, mcl, 0.)[1][0] == pytest.approx(P['ep_c_so_c'], rel=.02)
    # segunda rota para c, sem o otimizador: mínimos quadrados generalizados de u² no desajuste
    tot, C, _ = A.pesos(s); Ci = np.linalg.inv(C)
    assert (tot[1] @ Ci @ tot[0]) / (tot[1] @ Ci @ tot[1]) - 1 == pytest.approx(P['c_so_c'], abs=1e-6)


@pytest.mark.parametrize('nome', ['noroeste 85%', 'só autovalor ≥ 0,1', 'só base comum', 'SNPs em 4 arrays'])
def test_sensibilidade_refeita(nome):
    s, mcl, _ = T.dados(B, S, **T.SENS[nome]); r = T.testa(s, 17679, mcl, jack=False); q = TESTE['sensibilidade'][nome]
    assert r['h2min'] == pytest.approx(q['h2min'], rel=1e-2) and r['veredito'] == q['veredito']


def test_veredito_formal_e_indeterminado():
    """Letra do plano: principal 'técnico', mas duas sensibilidades não repetem."""
    v = {k: x['veredito'] for k, x in TESTE['sensibilidade'].items()}
    assert P['veredito'] == 'técnico' and P['chi2_livre'] <= 16
    assert {k: x for k, x in v.items() if x != 'técnico'} == {'só autovalor ≥ 0,1': 'ambos', 'só base comum': 'indeterminado'}
    assert '**Veredito formal: "indeterminado".**' in TXT
    assert all(x['h2min'] > 1 for k, x in TESTE['sensibilidade'].items() if k != 'só base comum')
    med = _med('LD baixo (g=1)'); assert all(TESTE['sensibilidade'][f'metade {m}']['h2min'] > med for m in 'AB')


def test_verdade_conhecida():
    """Cinco réplicas de cada cenário, com o LD real: a genética em LD baixo não é rejeitada; a inflação plana é."""
    Z = _z('simulacao_amostra.npz'); h = {}
    for k in ('g1', 't6', 'deriva'):
        h[k] = []
        for u in Z[k]:
            s, mcl, _ = T.dados(B, {'todos_u': u.astype(float), 'todos_max': np.zeros(len(u))}); h[k].append(A.h2_minimo(s, 17679, mcl))
    for k, n in (('g1', 'LD baixo (g=1)'), ('t6', 'LD baixo, HapMap3 (T6)'), ('deriva', 'deriva 0,062')):
        assert h[k] == pytest.approx(SIM[n]['h2min'][:5], rel=.05), k
    assert max(h['t6']) < 1 < np.median(h['deriva']) and np.median(h['g1']) < 1


def test_ajuste_recupera_parametros():
    """Sem dados reais: perfil construído com c e h² conhecidos volta igual, e a genética sozinha não o ajusta com h² pequeno."""
    s, mcl, _ = T.dados(B, S); tot, C, W = A.pesos(s); F = tot[2]
    g = 17679 * F[:, 8] / mcl[8] * .3
    x = A.ajusta((1.05 * tot[1] + g, tot[1], F), W, 17679, mcl, 1., thetas=np.array([1.]))
    assert x[0] < 1e-3 and x[2] == pytest.approx(.05, abs=2e-3) and x[3].sum() == pytest.approx(.3, rel=.15)


@pytest.mark.parametrize('nome', list(AT.CONTROLES))
def test_controles_reais(nome):
    f, n, m = AT.CONTROLES[nome]; a = dict(fora=('MHC', 'inv8'), mxmax=30.)
    a |= dict(cols=4) if m == 'NW' else dict(mistura=AT.LEWY) if m == 'lewy' else {}
    s, mcl, _ = T.dados(B, _z(f'somas_{f}.npz'), **a); r = T.testa(s, n, mcl, jack=False); q = ATQ['controles'][nome]
    assert r['c'] == pytest.approx(q['c'], abs=2e-3) and (r['h2min'] == q['h2min'] or r['h2min'] == pytest.approx(q['h2min'], rel=.03))
    assert (r['h2min'] > 1) == nome.startswith('nascimento')


def test_loci_refeitos():
    assert LOCI['c'] == pytest.approx(P['c_so_c']) and LOCI['c_sup'] == pytest.approx(P['c_so_c'] + 1.96 * P['ep_c_so_c'])
    sup = lambda e: str(e).translate(str.maketrans('-0123456789', '⁻⁰¹²³⁴⁵⁶⁷⁸⁹'))

    def cient(p):
        m, e = f'{p:.1e}'.split('e'); return m.replace('.', ',') + '×10' + sup(int(e))
    for k in ('PRNP', 'GAL3ST1', 'STX6'):
        x = LOCI['loci'][k]
        assert 2 * norm.sf(abs(x['z']) / np.sqrt(1 + LOCI['c'])) == pytest.approx(x['p_c'], rel=1e-6)
        assert x['p_c'] < x['p_c_sup'] < 5e-8 and x['p_junto_c_sup'] < 5e-8
        assert _cel(k) == [f"{k} {x['snp']}", cient(x['p']), cient(x['p_c']), str(x['p_replicacao']).replace('.', ',')]
    b = LOCI['loci']['BMERB1']; assert f"de {cient(b['p'])} para {cient(b['p_c'])}" in TXT
    assert LOCI['variantes']['p<1e-5'][:2] == [213, 145] and LOCI['variantes']['p<1e-3'][:2] == [10657, 7398]
    assert 'de 213 para 145' in TXT and 'de 10.657 para 7.398' in TXT and '213 variantes com p < 10⁻⁵ viram 145' in TXT
    i = LOCI['inflacao_para_perder']; assert (_br(100 * i['STX6'], 1), round(100 * i['GAL3ST1'])) == ('10,7', 27) and 'inflação de 10,7%' in TXT and 'aguenta 27%' in TXT


def test_escala_e_teto():
    """1,0 observado = 0,37 na suscetibilidade; 2,68 = suscetibilidade 1; irmãos com cerca de 11 vezes o risco."""
    K, p = 1 / 7000, 4110 / 17679; t = norm.isf(K); f = p * (1 - p) * norm.pdf(t) ** 2 / (K * (1 - K)) ** 2
    assert f == pytest.approx(T.H_MAX, abs=.01) and _br(1 / f, 2) == '0,37'
    r = .5 / f; rr = multivariate_normal([0, 0], [[1, r], [r, 1]]).cdf([-t, -t]) / K ** 2
    assert round(rr) == 11 and 'cerca de 11 vezes' in TXT
    assert _br(ATQ['raras']['h2_captacao_total'], 2) == '1,43' and _br(ATQ['raras']['h2_captacao_total'] / f, 2) == '0,53' and 'h² ≥ 1,43 (0,53' in TXT


def test_tabela_da_simulacao():
    for rot, k in (('Nada', 'nulo'), ('Genética, qualquer LD', 'LD qualquer (g=0)'), ('Genética em LD baixo', 'LD baixo (g=1)'), ('Idem, só SNPs', 'LD baixo, HapMap3 (T6)'),
                   ('Inflação plana de 0,062', 'deriva 0,062'), ('Inflação plana + genética', 'deriva 0,062 + h² 0,04'), ('Genética extrema', 'LD baixo (g=2)'), ('Variantes raras | ', 'raras')):
        s = SIM[k]; assert s['replicas'] == len(s['h2min']) == 100 and s['rejeita'] == sum(v > 1 for v in s['h2min'])
        assert _cel(rot)[1:] == ['0' if not s['h2'] else _br(s['h2'], 2), f"{s['rejeita']}%", _br(_med(k), 2)], k
    assert _br(max(SIM['LD baixo, HapMap3 (T6)']['h2min']), 2) == '0,68' and 'no máximo 0,68 em 100' in TXT
    m = max(SIM['deriva 0,062']['h2min']); assert _br(m, 2) == '4,08' and m < P['h2min'] and 'em 100 réplicas foi 4,08' in TXT
    e = SIM['LD baixo (g=1) | composição errada (85% NW)']; assert e['rejeita'] == 35 and _br(max(e['h2min']), 2) == '2,16' and 'em 35% das réplicas (h²min de até 2,16)' in TXT
    assert SIM['deriva 0,062 | só λ ≥ 0,1']['rejeita'] == 40 and 'rejeita em 40%' in TXT
    g = [sum(v >= 6 for v in SIM[f'deriva 0,062 + h² {h}']['ganho']) for h in ('0,04', '0,10')]
    n = sum(v >= 6 for v in SIM['deriva 0,062']['ganho']); assert f'em {g[0]}% das réplicas; com 0,10, em {g[1]}%. Sem genética nenhuma, ele a acusa em {n}%' in TXT


def test_tabelas_do_resultado_e_dos_ataques():
    s = TESTE['sensibilidade']; h = lambda *k: ' / '.join(_br(s[x]['h2min'], 2) for x in k)
    assert _cel('h²min |')[1] == _br(P['h2min'], 2) == '4,37' and '**4,4**' in TXT and _br(P['h2min'], 1) == '4,4'
    assert _cel('Inflação plana, sem')[1].replace('*', '') == f"{_br(P['c_so_c'], 3)} (ep {_br(P['ep_c_so_c'], 3)})"
    assert _cel('Inflação plana, com')[1] == f"{_br(P['c'], 3)} (ep {_br(P['ep_c'], 3)})"
    assert _cel('χ² do ajuste')[1] == ' / '.join(_br(P[k], 1) for k in ('chi2_livre', 'chi2_so_c', 'chi2_genetica'))
    for rot, k in (('Composição da amostra:', ('noroeste 85%', 'noroeste 55%')), ('Sem corrigir', ('theta = 1',)), ('50 / 200', ('50 grupos', '200 grupos')), ('Só SNPs presentes', ('SNPs em 4 arrays',)),
                   ('Metades', ('metade A', 'metade B')), ('Todos + comuns', ('todos + comum',)), ('Só autovalor', ('só autovalor ≥ 0,1',)), ('Só SNPs com MAF', ('só base comum',))):
        assert _cel(rot)[1:] == [h(*k), ' / '.join(s[x]['veredito'] for x in k)], rot
    for rot, k in (('Canhotismo', 'canhotismo (UKB)'), ('ELA', 'ELA'), ('Lewy', 'Lewy'), ('Crohn', 'Crohn'), ('Local de nascimento, norte', 'nascimento, norte (UKB)'), ('Local de nascimento, leste', 'nascimento, leste (UKB)')):
        q = ATQ['controles'][k]; assert _cel(rot)[2:] == [_br(q['c'], 3), 'nenhum h² serve' if q['h2min'] == np.inf else _br(q['h2min'], 2)], k
    assert [_br(ATQ['controles'][k]['chi2_livre'], 1) for k in ('Crohn', 'ELA')] == ['30,9', '22,5'] and 'χ² de 30,9 e 22,5' in TXT
    e = ATQ['erro_no_desajuste']; assert ' / '.join(_br(e[k]['h2min'], 2) for k in ('0.01', '0.015', '0.02')) in _lin('Erro sistemático')
    l = ATQ['lewy_como_nulo']; assert f"h²min {_br(l['h2min'], 2)}; inflação {_br(l['c_so_c'], 3)}" in _lin('Trocar o LD')
    f = ATQ['sem_uma_faixa'].values(); assert len(f) == 11 and f'entre {_br(min(f), 2)} e {_br(max(f), 2)}' in _lin('Tirar uma faixa')
    n = ATQ['ruido_por_SNP']; assert f"s = {_br(n['s'], 4)} (ep {_br(n['ep_s'], 4)})" in _lin('Ruído próprio')


def test_figura_o_excesso_e_plano():
    """O que a legenda diz: sCJD perto de 6% em todas as faixas; Lewy perto de 1."""
    x, l = (np.array(ATQ['razao_sem_ajuste'][k]['razao']) for k in ('scjd', 'lewy'))
    assert x.min() > 1.03 and x.max() < 1.085 and round(100 * (x.mean() - 1)) == 6 and np.abs(l - 1).max() < .025


def test_base_comum_quase_sem_poder():
    c = _j('simulacao_comum.json'); o = TESTE['sensibilidade']['só base comum']['h2min']; g, d = (np.array(c[k]['h2min']) for k in ('LD baixo (g=1)', 'deriva 0,062'))
    assert len(g) == len(d) == 100 and (d > 1).sum() == c['deriva 0,062']['rejeita'] == 1 and 'rejeita a genética em 1 de 100 réplicas' in TXT
    assert f'{(g >= o - 6e-4).sum()}% das réplicas genéticas dão isso ou mais, e {(d <= o + 6e-4).sum()}% das de inflação plana dão isso ou menos' in TXT
    e = (D / 'EMENDAS.md').read_text(encoding='utf-8'); assert f'mediana de {_br(np.median(d), 2)}). A conclusão' in e


# ------------------------------------------------------------------ emenda 3
def test_cortes_das_faixas_baixas():
    """A tabela de cortes sai do JSON; sCJD e uma réplica refeitas das somas; sem as faixas baixas a rejeição some."""
    c = _j('cortes.json')
    for l in ('0.02', '0.2'):
        s, mcl, _ = T.dados(B, S, lmin=float(l)); assert A.h2_minimo(s, 17679, mcl) == pytest.approx(c[l]['h2min'], rel=1e-2)
    for l, v in c.items():
        x = _cel(f'{l.replace(".", ",")} ' if l == '0.02' else f'{l.replace(".", ",")} |')
        assert x[1:] == [_br(v['h2min'], 2), _br(v['ganho'], 1), *(f"{_br(min(v[k]), 2)} a {_br(max(v[k]), 2)}" for k in ('deriva', 'g1'))], l
    assert c['0.02']['h2min'] > T.H_MAX and c['0.2']['h2min'] < T.H_TETO and max(c['0.2']['deriva']) < 1
    assert f"até {100 * c['0.02']['desajuste_max']:.0f}%" in TXT


def test_sensibilidade_que_indica_mistura():
    q = TESTE['sensibilidade']['só autovalor ≥ 0,1']; g = np.array(SIM['deriva 0,062 | só λ ≥ 0,1']['ganho'])
    assert q['h2min'] > T.H_TETO and q['veredito'] == 'ambos' and int((g >= q['ganho_genetica']).sum()) == 5 and 'em 5 de 100 réplicas' in TXT


def test_h2_dos_autores_contra_a_inflacao():
    a = json.loads((R / 'research/teto_herdabilidade/resultados/revisao.json').read_text())['ldsc_018']['N total']['intercepto'] - 1
    r2 = json.loads((R / 'research/inflacao_gwas_rota2/resultados/p1.json').read_text())['calibrado']['ic'][0] - 1
    assert (_br(100 * a, 1), _br(100 * r2, 1)) == ('1,6', '1,8') and a < r2 and a < P['c_so_c'] - 1.96 * P['ep_c_so_c'] and a > P['c'] - 1.96 * P['ep_c']
    assert f"4,3% com ep de 3,0%" in TXT and (_br(100 * P['c'], 1), _br(100 * P['ep_c'], 1)) == ('4,3', '3,0')
