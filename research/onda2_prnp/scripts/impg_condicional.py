"""ImpG condicional ao sinal do códon 129 (resposta à revisão do PR #27).
z_imp/r2_pred só estima o efeito do alvo sem viés se o alvo for o único sinal da janela. Aqui o
modelo de média tem duas colunas: z_g = b·R_g,alvo + a·m_g + e, e ~ N(0, R_gg), em que m_g é
(i) a sombra do 129 (z_sombra) ou (ii) o efeito aditivo do 129 projetado por LD (R_g,129).
b é o z do alvo na escala verdadeira, condicional ao 129. GLS com S = R_gg + λI; EP sanduíche
com a covariância verdadeira R_gg.  Sem 2ª coluna reproduz z_imp/r2_pred de impg_alvo.py.
Uso: python3 -I impg_condicional.py hap.tsv sombra_por_snp.tsv pos_alvo_b37 janela_bp lambda"""
import sys, numpy as np, pandas as pd
hp, sp, alvo, jan, lam = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5])
P129 = 4680251
h = pd.read_csv(hp, sep='\t'); hap = h.iloc[:,4:].to_numpy(np.int8); d = (hap[:,0::2]+hap[:,1::2]).astype(float)
idx = {p:k for k,p in enumerate(h.pos)}
s = pd.read_csv(sp, sep='\t')
obs = s[(abs(s.pos-alvo) <= jan) & (s.pos != alvo)]
X = np.vstack([d[[idx[p] for p in obs.pos]], d[idx[alvo]], d[idx[P129]]])
X = (X - X.mean(1, keepdims=True)) / X.std(1, keepdims=True)
R = X @ X.T / X.shape[1]; n = len(obs)
Rgg = R[:n,:n]; rt = R[:n,n]; r129 = R[:n,n+1]
Si = np.linalg.inv(Rgg + lam*np.eye(n)); z = obs.z_alt.to_numpy()
def gls(cols):
    A = np.column_stack(cols); M = A.T @ Si @ A; B = np.linalg.solve(M, A.T @ Si)
    est = B @ z; V = B @ Rgg @ B.T
    return est, np.sqrt(np.diag(V))
modelos = {'só alvo': [rt], 'alvo + sombra do 129': [rt, obs.z_sombra.to_numpy()],
           'alvo + 129 aditivo (LD)': [rt, r129]}
print(f"alvo {alvo} janela ±{jan} λ={lam} n_snps={n} 129_na_janela={abs(P129-alvo)<=jan} r(alvo,129)={R[n,n+1]:.3f}")
for nome, cols in modelos.items():
    e, se = gls(cols)
    extra = f"  2ª coluna={e[1]:.3f} (EP {se[1]:.3f})" if len(e) > 1 else ""
    print(f"  {nome:26s} b={e[0]:.3f} EP={se[0]:.3f} z={e[0]/se[0]:.2f}{extra}")
