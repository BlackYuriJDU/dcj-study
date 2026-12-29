"""Casa o GWAS da sCJD com os LD scores (1000G EUR, Pan-UKBB) e os taggings LDAK-Thin, por SNP do HapMap3.

Uso: python -I prepara.py GWAS.tsv.gz <pasta eur_w_ld_chr> <pasta EUR do Pan-UKBB> <ldak.thin.hapmap.gbr.tagging.gz> saida.npz
"""
import json, sys
import numpy as np, pandas as pd

COMP = str.maketrans('ACGT', 'TGCA')


def main(gwas, eur, ukb, ldak, saida):
    ld = pd.concat([pd.read_csv(f'{eur}/{c}.l2.ldscore.gz', sep='\t') for c in range(1, 23)])
    M_eur = sum(int(open(f'{eur}/{c}.l2.M_5_50').read()) for c in range(1, 23))
    ld = ld.merge(pd.read_csv(f'{eur}/w_hm3.snplist', sep='\t'), on='SNP').drop_duplicates('SNP')
    u = pd.concat([pd.read_csv(f'{ukb}/{c}.l2.ldscore.gz', sep='\t', usecols=['SNP', 'L2']) for c in range(1, 23)])
    M_ukb = sum(int(float(open(f'{ukb}/{c}.l2.M_5_50').read())) for c in range(1, 23))
    ld = ld.merge(u.drop_duplicates('SNP').rename(columns={'L2': 'L2_ukb'}), on='SNP', how='left')
    t = pd.read_csv(ldak, sep=' ', usecols=['Predictor', 'Tagging', 'Base'], dtype=str, on_bad_lines='skip')
    t = t[t.Predictor.str.startswith('rs')].drop_duplicates('Predictor').astype({'Tagging': float, 'Base': float})
    ld = ld.merge(t.rename(columns={'Predictor': 'SNP'}), on='SNP', how='left')
    g = pd.read_csv(gwas, sep='\t', usecols=['chromosome', 'base_pair_location', 'other_allele', 'effect_allele',
                                             'effect_allele_frequency', 'beta', 'standard_error', 'p_value'])
    n_gwas = len(g)
    # n efetivo implícito: ep^-2 = n_ef * 2pq, com n_ef = N P(1-P) se nada se perde (INFO, PCs, coortes desiguais)
    q = g.effect_allele_frequency
    comum = (q.clip(upper=.5) >= .05) & (q <= .95)
    nef = (1 / (2 * q * (1 - q) * g.standard_error ** 2))[comum]
    m = ld.merge(g, left_on=['CHR', 'BP'], right_on=['chromosome', 'base_pair_location'])
    par = lambda a, b: np.where(a < b, a + b, b + a)
    alvo = par(m.A1, m.A2)
    fita = par(m.A1.str.translate(COMP), m.A2.str.translate(COMP))
    obs = par(m.other_allele, m.effect_allele)
    ok = (obs == alvo) | (obs == fita)
    diag = dict(n_gwas=n_gwas, n_hm3_ld=len(ld), casados_posicao=len(m), alelos_nao_batem=int((~ok).sum()),
                duplicados=int(m[ok].duplicated('SNP').sum()))
    m = m[ok].drop_duplicates('SNP').sort_values(['CHR', 'BP'])
    z = m.beta / m.standard_error
    from scipy.stats import chi2 as qui
    diag |= dict(final=len(m), M_eur=M_eur, M_ukb=M_ukb,
                 nef_mediana=float(nef.median()), nef_p05=float(nef.quantile(.05)), nef_p95=float(nef.quantile(.95)),
                 max_dif_log10p=float(np.nanmax(np.abs(np.log10(qui.sf(z ** 2, 1)) - np.log10(m.p_value)))),
                 lambda_gwas=float(((g.beta / g.standard_error) ** 2).median() / qui.ppf(.5, 1)))
    np.savez_compressed(saida, chr=m.CHR, bp=m.BP, chi2=z ** 2, z=z, snp=m.SNP.to_numpy(str), ea=m.effect_allele.to_numpy(str), oa=m.other_allele.to_numpy(str), maf=np.minimum(m.effect_allele_frequency, 1 - m.effect_allele_frequency),
                        l_eur=m.L2, l_ukb=m.L2_ukb, ldak_tag=m.Tagging, ldak_base=m.Base, diag=json.dumps(diag))
    print(json.dumps(diag, indent=1))


if __name__ == '__main__':
    main(*sys.argv[1:6])
