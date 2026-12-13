"""Imputação de z por sumstats (ImpG; Pasaniuc 2014): z_alvo = S_tg (S_gg + λI)^-1 z_g, com LD do
1000G EUR. Retorna z imputado e r2_pred = S_tg (S_gg+λI)^-1 S_gt.  Também imputa o próprio z de SNPs
observados deixados de fora (teste de calibração).
Uso: python3 -I impg_alvo.py hap.tsv sombra_por_snp.tsv pos_alvo_b37 janela_bp lambda"""
import sys, numpy as np, pandas as pd
hp, sp, alvo, jan, lam = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5])
h = pd.read_csv(hp, sep='\t'); hap = h.iloc[:,4:].to_numpy(np.int8); d = (hap[:,0::2]+hap[:,1::2]).astype(float)
idx = {p:k for k,p in enumerate(h.pos)}
s = pd.read_csv(sp, sep='\t')
def imp(target, col):
    obs = s[(abs(s.pos-target) <= jan) & (s.pos != target)]
    G = d[[idx[p] for p in obs.pos]]; t = d[idx[target]]
    X = np.vstack([G, t]); X = (X - X.mean(1, keepdims=True)) / X.std(1, keepdims=True)
    R = X @ X.T / X.shape[1]
    Sgg = R[:-1,:-1] + lam*np.eye(len(obs)); Stg = R[-1,:-1]
    w = np.linalg.solve(Sgg, Stg)
    var0 = float(w @ R[:-1,:-1] @ w)          # variância de z_imp sob H0 (LD sem regularização)
    return float(w @ obs[col].to_numpy()), float(w @ Stg), len(obs), var0
z, q, n, v0 = imp(alvo, 'z_alt')
# z de teste = z_imp/sqrt(var0). z_imp/q só é o efeito do alvo sem viés se o alvo for o único sinal da
# janela; aqui o 129 (a 85,7 kb) também é. Para o efeito condicional ao 129 use impg_condicional.py.
print(f"alvo {alvo}: z_imp_bruto={z:.3f} r2_pred={q:.3f} var0={v0:.3f} z_padronizado={z/np.sqrt(v0):.3f} "
      f"z_escala_verdadeira={z/q:.3f} (EP {np.sqrt(v0)/q:.3f}) n_snps={n} lambda={lam}")
# calibração: deixar de fora SNPs observados com MAF>0,05 a até 50 kb do alvo e comparar
rows = []
for p in s[(abs(s.pos-alvo) <= 50000) & (s.af.between(0.05,0.95))].pos.sample(40, random_state=1):
    zi, qi, _, _ = imp(p, 'z_alt'); zo = float(s.loc[s.pos==p,'z_alt'].iloc[0])
    if qi > 0.6: rows.append((zo, zi, qi))
a = np.array(rows)
print(f"calibração (n={len(a)}, r2_pred>0,6): cor(obs,imp)={np.corrcoef(a[:,0],a[:,1])[0,1]:.3f}  dp(obs-imp)/sqrt(1-r2)={np.std((a[:,0]-a[:,1])/np.sqrt(1-a[:,2]+1e-9)):.2f}")
