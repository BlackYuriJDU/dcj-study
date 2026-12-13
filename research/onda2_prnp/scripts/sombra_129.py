"""Modelo sombra do códon 129 (PRNP, rs1799990, GRCh37 chr20:4680251 A>G; G = Val).
Pergunta: o perfil de z aditivos do GWAS de sCJD (GCST90001389) na janela do PRNP
é explicado só pelo efeito genotípico do 129 (heterozigoto protetor), projetado pelo
LD dos haplótipos faseados do 1000G EUR (503 pessoas)?
Uso: python3 -I sombra_129.py gwas_prnp.tsv eur_prnp.hap.tsv saida_prefixo
"""
import sys, json
import numpy as np, pandas as pd
from scipy.optimize import brentq, least_squares
from scipy.stats import norm, chi2

gw, hp, out = sys.argv[1:4]
NCA, NCO = 4110, 13569
P129 = 4680251
g = pd.read_csv(gw, sep='\t')
g = g[g.standard_error > 0]
g['z'] = g.beta / g.standard_error
h = pd.read_csv(hp, sep='\t')
hap = h.iloc[:, 4:].to_numpy(dtype=np.int8)           # snps x haplotipos
dose = hap[:, 0::2] + hap[:, 1::2]                     # snps x pessoas (contagem do alt)
h['af'] = hap.mean(1)
# harmonização por posição + alelos (descarta ambíguos/palindrômicos com MAF>0,4)
m = h[['pos','id','ref','alt','af']].reset_index().merge(
    g.rename(columns={'base_pair_location':'pos'}), on='pos')
same = (m.effect_allele == m.alt) & (m.other_allele == m.ref)
flip = (m.effect_allele == m.ref) & (m.other_allele == m.alt)
m = m[same | flip].copy()
m['z_alt'] = np.where(same[same | flip], m.z, -m.z)
pal = m.apply(lambda r: {r.ref, r.alt} in ({'A','T'}, {'C','G'}), axis=1)
m = m[~(pal & (np.minimum(m.af, 1-m.af) > 0.4))]
m = m[np.minimum(m.af, 1-m.af) >= 0.01].drop_duplicates('pos')
i129 = int(h.index[h.pos == P129][0])
d129 = dose[i129]                                      # 0=AA(Met/Met) 1=MV 2=GG(Val/Val), alt=G
assert h.loc[i129, 'alt'] == 'G'
pg = np.array([(d129 == k).mean() for k in range(3)])

def z_trend(fca, fco):
    f = (NCA*fca + NCO*fco)/(NCA+NCO)
    return (fca - fco)/np.sqrt(f*(1-f)*(1/(2*NCA) + 1/(2*NCO)))

def esperado(rMM, rVV, D=dose, w_idx=d129):
    r = np.array([rMM, 1.0, rVV])
    w = r[w_idx]
    fca = (D * w).sum(1) / (2*w.sum())
    fco = D.mean(1)/2
    return z_trend(fca, fco)

def z_het(rMM, rVV):
    r = np.array([rMM, 1.0, rVV]); pc = pg*r/(pg*r).sum()
    a, b = pc[1], pg[1]; f = (NCA*a+NCO*b)/(NCA+NCO)
    return (a-b)/np.sqrt(f*(1-f)*(1/NCA+1/NCO))

z129_obs = float(m.loc[m.pos == P129, 'z_alt'].iloc[0])
z_het_obs = norm.isf(1.01e-135/2)                       # Jones 2020, modelo heterozigoto
def resid(par):
    rMM, rVV = np.exp(par)
    return [esperado(rMM, rVV)[i129] - z129_obs, -z_het(rMM, rVV) - z_het_obs]
fit = least_squares(resid, x0=[np.log(2), np.log(1.5)])
rMM, rVV = np.exp(fit.x)
zexp = esperado(rMM, rVV)
m['z_sombra'] = zexp[m['index'].to_numpy()]
# modelo alternativo: 129 aditivo, projeção linear por correlação (padrão de LD)
x = dose[m['index'].to_numpy()].astype(float); x129 = d129.astype(float)
xc = x - x.mean(1, keepdims=True); c = (xc @ (x129-x129.mean())) / np.sqrt((xc**2).sum(1) * ((x129-x129.mean())**2).sum())
m['r_129'] = c
m['z_aditivo'] = c * z129_obs
foco = m[(m.r_129**2 >= 0.05) | (m.z_alt.abs() >= 3)]
def resumo(col):
    e = foco.z_alt - foco[col]
    return dict(n=int(len(foco)), sse=float((e**2).sum()), max_abs=float(e.abs().max()),
                cor=float(np.corrcoef(foco.z_alt, foco[col])[0,1]))
# incerteza da sombra: bootstrap das pessoas do painel
rng = np.random.default_rng(129)
boot = []
for _ in range(200):
    s = rng.integers(0, dose.shape[1], dose.shape[1])
    boot.append(esperado(rMM, rVV, D=dose[:, s], w_idx=d129[s])[m['index'].to_numpy()])
boot = np.array(boot); m['z_sombra_sd'] = boot.std(0)
m['resid'] = m.z_alt - m.z_sombra
m['resid_pad'] = m.resid / np.sqrt(1 + m.z_sombra_sd**2)
top_obs = m.loc[m.z_alt.abs().idxmax()]; top_exp = m.loc[m.z_sombra.abs().idxmax()]
_id = lambda v: None if pd.isna(v) or v == '' else str(v)   # JSON válido: sem NaN
res = dict(rMM_vs_MV=rMM, rVV_vs_MV=rVV, freq_129_MM_MV_VV=pg.tolist(),
           z129_obs=z129_obs, z129_sombra=float(zexp[i129]), z_het_alvo=float(z_het_obs),
           z_het_sombra=float(-z_het(rMM, rVV)), n_snps=int(len(m)),
           sombra=resumo('z_sombra'), aditivo_LD=resumo('z_aditivo'),
           lider_obs=dict(pos=int(top_obs.pos), id=_id(top_obs.id), z=float(top_obs.z_alt), z_sombra=float(top_obs.z_sombra)),
           lider_sombra=dict(pos=int(top_exp.pos), id=_id(top_exp.id), z=float(top_exp.z_alt), z_sombra=float(top_exp.z_sombra)),
           max_resid_pad=float(m.resid_pad.abs().max()),
           n_resid_pad_maior_4=int((m.resid_pad.abs() > 4).sum()))
json.dump(res, open(out + '_resumo.json', 'w'), indent=1, default=float, allow_nan=False)
m[['pos','id','ref','alt','af','z_alt','z_sombra','z_sombra_sd','z_aditivo','r_129','resid','resid_pad']].to_csv(out + '_por_snp.tsv', sep='\t', index=False)
print(json.dumps(res, indent=1, default=float, allow_nan=False))
