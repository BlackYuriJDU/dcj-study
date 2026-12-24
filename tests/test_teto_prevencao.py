"""Testes do teto genético da prevenção (research/teto_prevencao)."""
import importlib.util, json, pathlib, re
import numpy as np
import pytest

R = pathlib.Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location('teto', R / 'research/teto_prevencao/scripts/teto_genetico.py')
teto = importlib.util.module_from_spec(spec); spec.loader.exec_module(teto)
S = json.load(open(R / 'research/onda2_prnp/dados/sombra_resumo.json'))
ADD = [(-0.14936, 0.419624), (-0.168934, 0.324641)]


def test_normalizacao_e_frequencias():
    fr, rr = teto.grupos(ADD, S)
    assert fr.sum() == pytest.approx(1.0)
    assert (fr * rr).sum() == pytest.approx(1.0)
    assert len(fr) == 27


def test_so_129_bate_com_formula_fechada():
    fr, rr = teto.grupos([], S)
    f = np.array(S['freq_129_MM_MV_VV']); r = np.array([S['rMM_vs_MV'], 1, S['rVV_vs_MV']])
    assert rr.max() == pytest.approx(r.max() / (f * r).sum())
    t = teto.topo(fr, rr, 0.10)            # topo 10% cabe dentro do VV (10,5%)
    assert t['rr_medio'] == pytest.approx(r.max() / (f * r).sum())


def test_monte_carlo_independente():
    """Método independente: simula pessoas e compara o RR médio do topo 5%."""
    rng = np.random.default_rng(1)
    n = 2_000_000
    g129 = rng.choice(3, size=n, p=S['freq_129_MM_MV_VV'])
    lr = np.log(np.array([S['rMM_vs_MV'], 1, S['rVV_vs_MV']]))[g129]
    for b, p in ADD:
        lr += abs(b) * rng.binomial(2, p, size=n)
    rr = np.exp(lr); rr /= rr.mean()
    k = n // 20
    mc = np.sort(rr)[::-1][:k].mean()
    fr, r = teto.grupos(ADD, S)
    assert teto.topo(fr, r, 0.05)['rr_medio'] == pytest.approx(mc, rel=0.01)


def test_eventos_schoenfeld():
    e = teto.ensaio(1.0, 1e-5)
    assert e['eventos'] == pytest.approx(65.3, abs=0.2)


def test_auc_sem_informacao_e_meio():
    fr = np.array([0.5, 0.5]); rr = np.array([1.0, 1.0])
    assert teto.auc(fr, rr, 1e-4) == pytest.approx(0.5)


def test_alelo_de_risco_conferido_no_1000g():
    """A coluna de frequência do GWAS é a MAF: o alelo de risco é o minoritário no STX6 e o majoritário no GAL3ST1 (CORRECOES.md)."""
    ens = R / 'research/execucao_onda1_v2.1/dados/ensembl'
    freq = {}
    for rs, efeito in (('rs11586493', 'A'), ('rs2267158', 'C')):
        pops = json.load(open(ens / f'{rs}.json', encoding='utf-8'))['populations']
        f = next(p['frequency'] for p in pops if p['population'] == '1000GENOMES:phase_3:EUR' and p['allele'] == efeito)
        freq[rs] = 1 - f                                   # beta < 0: o risco está no outro alelo
    J = json.load(open(R / 'research/teto_prevencao/resultados/teto.json', encoding='utf-8'))
    g = J['loci_gwas']
    assert g['STX6']['beta'] < 0 and g['GAL3ST1']['beta'] < 0
    assert freq['rs11586493'] == pytest.approx(g['STX6']['eaf'], abs=0.03)
    assert freq['rs2267158'] == pytest.approx(1 - g['GAL3ST1']['eaf'], abs=0.03)
    c = next(v for k, v in J['cenarios'].items() if 'conferido no 1000G' in k)
    fr, rr = teto.grupos([(g['STX6']['beta'], g['STX6']['eaf']), (g['GAL3ST1']['beta'], 1 - g['GAL3ST1']['eaf'])], S)
    assert c['topos']['1%']['rr_medio'] == pytest.approx(teto.topo(fr, rr, 0.01)['rr_medio']) == pytest.approx(2.03, abs=0.005)


NOMES = {                                   # rótulo no JSON: (relatório em português, tradução em inglês)
    'principal': ('Principal', 'Main'),
    'betas encolhidos': ('Betas encolhidos', 'Betas shrunk'),
    'alelo de risco invertido': ('Alelo de risco invertido', 'Risk allele inverted'),
    'alelo de risco conferido': ('Alelo de risco conferido', 'Risk allele checked'),
    'só códon 129': ('Só códon 129', 'Codon 129 only'),
    'teto generoso': ('Teto generoso', 'Generous ceiling'),
}


@pytest.mark.parametrize('arquivo,lingua,decimal,milhar', [('RELATORIO.md', 0, ',', '.'), ('RELATORIO.en.md', 1, '.', ',')])
def test_tabela_dos_relatorios_bate_com_o_json(arquivo, lingua, decimal, milhar):
    """Cada linha da tabela e a frase dos 10% e 25%, nas duas línguas, saem do teto.json arredondado."""
    texto = (R / 'research/teto_prevencao' / arquivo).read_text(encoding='utf-8')
    linhas = [[c.strip().replace('*', '') for c in l.strip('|\n').split('|')] for l in texto.splitlines() if l.startswith('| ')]
    dados = json.load(open(R / 'research/teto_prevencao/resultados/teto.json', encoding='utf-8'))
    J = dados['cenarios']

    def numero(s):
        return float(re.search(r'[\d.,]+', s).group().replace(milhar, '').replace(decimal, '.'))

    for chave, nomes in NOMES.items():
        c = next(v for k, v in J.items() if k.startswith(chave))
        linha = next(l for l in linhas if l[0].startswith(nomes[lingua]))
        t = c['topos']['1%']
        assert numero(linha[1]) == round(c['auc'], 2), chave
        assert numero(linha[2]) == round(t['rr_medio'], 1), chave
        assert numero(linha[3].split()[-1]) == round(1 / t['risco_vida_central'], -2), chave
        assert numero(linha[4]) == round(t['ensaio_5a_hr05_65mais']['n_participantes'] / 1e6, 1), chave

    principal = next(v for k, v in J.items() if k.startswith('principal'))
    geral = next(l for l in linhas if l[0].startswith(('Sem seleção', 'No selection')[lingua]))
    assert [numero(geral[1]), numero(geral[2]), numero(geral[3].split()[-1]), numero(geral[4])] == [
        0.5, 1, round(1 / dados['L_central']), round(principal['ensaio_populacao_geral_65mais']['n_participantes'] / 1e6, 1)]
    assert len(linhas) == len(NOMES) + 2                   # cabeçalho, cenários e a linha sem seleção: nenhuma fica sem conferir

    frase = next(l for l in texto.splitlines() if l.startswith(('Nos 10% de maior risco', 'In the top 10% of risk')[lingua]))
    t10, t25 = principal['topos']['10%'], principal['topos']['25%']
    assert [float(n.replace(decimal, '.')) for n in re.findall(r'\d+(?:[.,]\d+)?', frase)] == [
        10, round(t10['rr_medio'], 1), round(100 * t10['fracao_casos'], 1), 25, round(t25['rr_medio'], 1), round(100 * t25['fracao_casos'], 1)]


def test_traducao_leva_as_mesmas_correcoes():
    """A tradução em inglês não pode ficar para trás: mesmas correções datadas e mesmo número de linhas nas tabelas."""
    pt, en = ((R / 'research/teto_prevencao' / f).read_text(encoding='utf-8') for f in ('RELATORIO.md', 'RELATORIO.en.md'))
    datas_pt = sorted('-'.join(reversed(d.split('/'))) for d in re.findall(r'\d{2}/\d{2}/\d{4}', pt))
    assert datas_pt == sorted(re.findall(r'\d{4}-\d{2}-\d{2}', en)) != []
    assert len(re.findall(r'^\|', pt, re.M)) == len(re.findall(r'^\|', en, re.M))
