"""T4 (emenda 1): o mesmo fluxo em três GWAS europeus de caso-controle.
Uso: python -I controles.py hm3.npz <pasta eur_w_ld_chr> <pasta com crohn.gz als.gz lbd.gz> resultados/controles.json [nomes...]"""
import json, pathlib, sys
import numpy as np, pandas as pd
sys.path.insert(0, str(pathlib.Path(__file__).parent))
import estima as E
from scipy.stats import chi2 as qui

EST = {'crohn': ('doença de Crohn', 'GCST004132', 12194, 28072), 'als': ('ELA', 'GCST005647', 20806, 59804),
       'lbd': ('demência com corpos de Lewy', 'GCST90001390', 2591, 4027)}
COMP = str.maketrans('ACGTacgt', 'TGCATGCA')
hm3, eur, pasta, saida = sys.argv[1:5]
base = E.carrega(hm3); dg = json.loads(str(base['diag']))
ref = pd.DataFrame({'SNP': base['snp'], 'CHR': base['chr'], 'BP': base['bp'], 'l_eur': base['l_eur'], 'l_ukb': base['l_ukb'],
                    'ldak_tag': base['ldak_tag'], 'ldak_base': base['ldak_base'], 'ea': base['ea'], 'oa': base['oa'], 'maf': base['maf']})
res = {}
for k in sys.argv[5:] or EST:
    nome, gcst, ca, co = EST[k]
    g = pd.read_csv(f'{pasta}/{k}.gz', sep='\t', usecols=['variant_id', 'chromosome', 'base_pair_location', 'effect_allele', 'other_allele',
                                                         'beta', 'standard_error', 'p_value'], dtype={'chromosome': str, 'variant_id': str})
    g['effect_allele'] = g.effect_allele.str.upper(); g['other_allele'] = g.other_allele.str.upper()
    if k == 'lbd':                                       # GRCh38: casa por rsID
        m = ref.merge(g, left_on='SNP', right_on='variant_id')
    else:
        g = g[g.chromosome.isin([str(i) for i in range(1, 23)])]; g['chromosome'] = g.chromosome.astype(int)
        m = ref.merge(g, left_on=['CHR', 'BP'], right_on=['chromosome', 'base_pair_location'])
    c = lambda s: s.str.translate(COMP)
    ok = pd.Series(False, m.index)
    for a, b in ((m.effect_allele, m.other_allele), (m.other_allele, m.effect_allele)):
        ok |= ((m.ea == a) & (m.oa == b)) | ((m.ea == c(a)) & (m.oa == c(b)))
    m = m[ok].drop_duplicates('SNP').sort_values(['CHR', 'BP'])
    # chi2 pelo p quando há resolução; pelo beta/ep (arredondados em alguns arquivos) como conferência
    x_p = qui.isf(m.p_value.clip(lower=1e-300), 1); x_b = (m.beta / m.standard_error) ** 2
    d = {'chr': m.CHR.to_numpy(), 'bp': m.BP.to_numpy(), 'chi2': np.asarray(x_p), 'maf': m.maf.to_numpy(), 'M_eur': dg['M_eur'], 'M_ukb': dg['M_ukb'],
         **{c_: m[c_].to_numpy() for c_ in ('l_eur', 'l_ukb', 'ldak_tag', 'ldak_base')}}
    fin = np.isfinite(d['chi2']); d = {a: (v[fin] if isinstance(v, np.ndarray) else v) for a, v in d.items()}
    E.N, P = ca + co, ca / (ca + co)
    r = {'nome': nome, 'gcst': gcst, 'casos': ca, 'controles': co, 'corr_chi2_p_vs_beta': float(np.corrcoef(x_p[fin], x_b[fin])[0, 1])}
    for q in ('E1', 'E2', 'E3', 'E4'):
        e = E.estimador(d, q, E.fora(d, 'MHC'))[0]; r[q] = e | {'z': e['h2'] / e['ep']}
    r['fracao_inflacao_no_intercepto'] = (r['E1']['a'] - 1) / (r['E1']['chi2_medio'] - 1)
    res[k] = r
    print(f"{nome}: n {r['E1']['n_snps']} chi2 {r['E1']['chi2_medio']:.3f} E1 h2 {r['E1']['h2']:.3f} ({r['E1']['ep']:.3f}) z {r['E1']['z']:.1f} "
          f"a {r['E1']['a']:.4f} ({r['E1']['ep_a']:.4f}) razão {r['fracao_inflacao_no_intercepto']:.2f} | E2 {r['E2']['h2']:.3f} E3 {r['E3']['h2']:.3f} E4 {r['E4']['h2']:.3f}")
    json.dump(res, open(saida if not sys.argv[5:] else saida, 'w'), indent=1, ensure_ascii=False)
