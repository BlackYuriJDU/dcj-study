"""T5 (emenda 1): os loci conhecidos com o chi2 dividido pelo intercepto do LDSC.
Uso: python -I t5_loci.py GWAS.tsv.gz resultados/h2.json resultados/t5.json"""
import json, sys
import pandas as pd
from scipy.stats import chi2
LOCI = {'PRNP': (20, 4672307), 'STX6': (1, 180961245), 'GAL3ST1': (22, 30950360), 'chr16 (sugestivo)': (16, 15539902)}
g = pd.read_csv(sys.argv[1], sep='\t', usecols=['chromosome', 'base_pair_location', 'beta', 'standard_error', 'p_value'])
H = json.load(open(sys.argv[2])); a = H['estimadores']['E1_sem_PRNP']['a']; ep = H['estimadores']['E1_sem_PRNP']['ep_a']; out = dict(intercepto=a, loci={})
for k, (c, p) in LOCI.items():
    r = g[(g.chromosome == c) & (g.base_pair_location == p)].iloc[0]; x = (r.beta / r.standard_error) ** 2
    out['loci'][k] = dict(p_publicado=float(r.p_value), p_corrigido=float(chi2.sf(x / a, 1)), p_corrigido_sup95=float(chi2.sf(x / (a + 1.96 * ep), 1)))
    print(k, out['loci'][k])
x = (g.beta / g.standard_error) ** 2
out['sugestivos_1e-5'] = dict(antes=int((chi2.sf(x, 1) < 1e-5).sum()), depois=int((chi2.sf(x / a, 1) < 1e-5).sum())); print(out['sugestivos_1e-5'])
json.dump(out, open(sys.argv[3], 'w'), indent=1, ensure_ascii=False)
