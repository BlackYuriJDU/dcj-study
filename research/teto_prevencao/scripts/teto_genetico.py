"""Teto genético da prevenção na sCJD.

Pergunta: com os loci conhecidos (códon 129 do PRNP, STX6, GAL3ST1), quanto a
genética consegue concentrar o risco de sCJD numa fração pequena da população?
Isso decide se um ensaio de PREVENÇÃO (vacina, redutor de PrP etc.) em pessoas
sem mutação do PRNP poderia recrutar um grupo de alto risco só por genótipo.

Modelo (declarado antes de rodar):
- Códon 129: risco genotípico do modelo sombra (research/onda2_prnp, ajustado ao
  GWAS GCST90001389): r_MM e r_VV contra MV = 1, frequências do 1000G EUR.
- STX6 e GAL3ST1: SNP líder de cada locus no GWAS, efeito aditivo no log do risco,
  |beta| do arquivo (o sinal do beta não importa para a dispersão do risco);
  frequência do alelo de risco = EAF do arquivo. O EAF do arquivo é invertido em parte
  dos SNPs (no líder do STX6, 0,42 para A no GWAS contra 0,57 no 1000G EUR, e o risco
  está no G), então a orientação é incerta: um cenário usa 1 - EAF. [2026-12-23: a coluna é a
  MAF em todo o arquivo; o cenário 'alelo de risco conferido no 1000G' usa a orientação certa.]
- Loci independentes (cromossomos 20, 1 e 22), Hardy-Weinberg, modelo multiplicativo.
- Risco relativo normalizado para média populacional 1; risco absoluto =
  RR x risco de vida de sCJD (L, com faixa de sensibilidade).
Sensibilidades: encolhimento dos betas de STX6/GAL3ST1 (maldição do vencedor) e
inclusão do sinal sugestivo do chr16 (p 5,7e-8, não publicado como locus).

Uso: python3 -I teto_genetico.py GWAS.tsv.gz sombra_resumo.json saida_prefixo
"""
import sys, json, gzip, itertools
import numpy as np
from scipy.stats import norm

LOCI = {  # GRCh37
    'STX6': (1, 180961245),
    'GAL3ST1': (22, 30950360),
    'chr16_sugestivo': (16, 15539902),
}

def le_loci(path):
    want = {(str(c), p): k for k, (c, p) in LOCI.items()}
    res = {}
    with gzip.open(path, 'rt') as f:
        h = f.readline().rstrip('\n').split('\t'); ix = {c: i for i, c in enumerate(h)}
        for line in f:
            r = line.rstrip('\n').split('\t')
            key = (r[ix['chromosome']], int(r[ix['base_pair_location']]))
            if key in want:
                res[want[key]] = dict(beta=float(r[ix['beta']]), se=float(r[ix['standard_error']]),
                                      p=float(r[ix['p_value']]), eaf=float(r[ix['effect_allele_frequency']]))
    assert set(res) == set(LOCI), res
    return res

def grupos(loci_add, s, k129=1.0):
    """Enumera genótipos: lista de (frequência, log RR). k129 multiplica o log RR do 129."""
    comps = [[(f, k129*np.log(r)) for f, r in zip(s['freq_129_MM_MV_VV'],
                                                   [s['rMM_vs_MV'], 1.0, s['rVV_vs_MV']])]]
    for beta, p in loci_add:
        q = 1 - p
        comps.append([(q*q, 0.0), (2*p*q, abs(beta)), (p*p, 2*abs(beta))])
    out = []
    for combo in itertools.product(*comps):
        out.append((np.prod([c[0] for c in combo]), sum(c[1] for c in combo)))
    fr = np.array([o[0] for o in out]); lr = np.array([o[1] for o in out])
    rr = np.exp(lr); rr = rr / (fr*rr).sum()
    o = np.argsort(-rr)
    return fr[o], rr[o]

def topo(fr, rr, q):
    """Grupo do topo com fração q da população (divide a célula de fronteira)."""
    cum = np.cumsum(fr); take = np.clip(q - (cum - fr), 0, fr)
    pop = take.sum(); casos = (take*rr).sum()
    return dict(fracao_pop=float(pop), rr_medio=float(casos/pop), fracao_casos=float(casos))

def auc(fr, rr, L):
    # casos ~ fr*rr*L, controles ~ fr*(1-rr*L); AUC = P(escore caso > escore controle)
    ca = fr*rr*L; co = fr*(1-rr*L); ca, co = ca/ca.sum(), co/co.sum()
    o = np.argsort(rr); ca, co, r = ca[o], co[o], rr[o]
    a = 0.0; acum = 0.0
    for v in np.unique(r):
        m = r == v
        a += ca[m].sum()*(acum + 0.5*co[m].sum()); acum += co[m].sum()
    return float(a)

def ensaio(rr_grupo, inc_anual, anos=5, hr=0.5, alfa=0.05, poder=0.8):
    eventos = 4*(norm.isf(alfa/2)+norm.isf(1-poder))**2/np.log(hr)**2   # Schoenfeld 1:1
    taxa = inc_anual*rr_grupo*anos*(1+hr)/2
    return dict(eventos=float(eventos), n_participantes=float(eventos/taxa))

if __name__ == '__main__':
    gwas, sombra, out = sys.argv[1:4]
    s = json.load(open(sombra)); loc = le_loci(gwas)
    L_central, L_faixa = 1/7000, (1/5000, 1/10000)
    # incidência anual >= 65 anos: 5,9/milhão (todas as doenças priônicas, EUA 2003-2015,
    # Maddox 2020, PMID 31757870); fração esporádica 0,85 (premissa, faixa da literatura 80-85%)
    inc65 = 5.9e-6*0.85
    cenarios = {
        'principal (129 + STX6 + GAL3ST1)': ([(loc['STX6']['beta'], loc['STX6']['eaf']),
                                             (loc['GAL3ST1']['beta'], loc['GAL3ST1']['eaf'])]),
        'betas encolhidos 25% (maldição do vencedor)': ([(0.75*loc['STX6']['beta'], loc['STX6']['eaf']),
                                                         (0.75*loc['GAL3ST1']['beta'], loc['GAL3ST1']['eaf'])]),
        'otimista (+ chr16 sugestivo)': ([(loc[k]['beta'], loc[k]['eaf']) for k in ('STX6','GAL3ST1','chr16_sugestivo')]),
        'alelo de risco invertido (frequência 1 - EAF em STX6 e GAL3ST1)': ([(loc['STX6']['beta'], 1-loc['STX6']['eaf']),
                                                                           (loc['GAL3ST1']['beta'], 1-loc['GAL3ST1']['eaf'])]),
        # os dois betas são negativos: o risco está no G do STX6 (minoritário) e no T do GAL3ST1 (majoritário), e a coluna
        # de frequência do arquivo é a MAF (CORRECOES.md, 2026-12-23)
        'alelo de risco conferido no 1000G (STX6 MAF, GAL3ST1 1 - MAF)': ([(loc['STX6']['beta'], loc['STX6']['eaf']),
                                                                         (loc['GAL3ST1']['beta'], 1-loc['GAL3ST1']['eaf'])]),
        'só códon 129': ([]),
        'teto generoso (129 com o dobro do log RR + chr16)': ([(loc[k]['beta'], loc[k]['eaf']) for k in ('STX6','GAL3ST1','chr16_sugestivo')], 2.0),
    }
    res = {'loci_gwas': loc, 'codon129': {k: s[k] for k in ('rMM_vs_MV','rVV_vs_MV','freq_129_MM_MV_VV')},
           'L_central': L_central, 'L_faixa': L_faixa, 'incidencia_65_esporadica': inc65, 'cenarios': {}}
    for nome, add in cenarios.items():
        add, k = add if isinstance(add, tuple) else (add, 1.0)
        fr, rr = grupos(add, s, k)
        c = {'rr_max': float(rr[0]), 'fracao_pop_rr_max': float(fr[0]),
             'rr_min': float(rr[-1]), 'auc': auc(fr, rr, L_central),
             'var_log_rr': float((fr*np.log(rr)**2).sum() - (fr*np.log(rr)).sum()**2), 'topos': {}}
        for q in (0.01, 0.05, 0.10, 0.25):
            t = topo(fr, rr, q)
            t['risco_vida_central'] = t['rr_medio']*L_central
            t['risco_vida_faixa'] = [t['rr_medio']*l for l in L_faixa]
            t['ensaio_5a_hr05_65mais'] = ensaio(t['rr_medio'], inc65)
            t['genotipados_por_participante'] = 1/q
            c['topos'][f'{int(q*100)}%'] = t
        c['ensaio_populacao_geral_65mais'] = ensaio(1.0, inc65)
        res['cenarios'][nome] = c
    json.dump(res, open(out + '.json', 'w'), indent=1, ensure_ascii=False)
    txt = open(out + '.txt', 'w')                    # mesmo texto do stdout, versionado
    def print(*a, **k):                              # noqa: A001
        import builtins
        builtins.print(*a, **k); builtins.print(*a, **{**k, 'file': txt})
    for nome, c in res['cenarios'].items():
        print(f"\n## {nome}: RR max {c['rr_max']:.2f} (em {100*c['fracao_pop_rr_max']:.2f}% da pop.), AUC {c['auc']:.3f}")
        for k, t in c['topos'].items():
            e = t['ensaio_5a_hr05_65mais']
            print(f"  topo {k:>3}: RR médio {t['rr_medio']:.2f}; {100*t['fracao_casos']:.1f}% dos casos; "
                  f"risco de vida 1 em {1/t['risco_vida_central']:,.0f}; ensaio 5a HR0,5: {e['n_participantes']/1e6:.1f} mi pessoas")
        print(f"  pop. geral 65+: {c['ensaio_populacao_geral_65mais']['n_participantes']/1e6:.1f} mi pessoas")
    txt.close()
