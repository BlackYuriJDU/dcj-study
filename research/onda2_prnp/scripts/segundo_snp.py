"""Teste do segundo sinal (revisão do PR #27): o modelo sombra do 129 mais um SNP livre j, cujo efeito
aditivo é projetado por LD (z = z_sombra + b·R[:,j]), ajustado por mínimos quadrados ponderados
(peso 1/(1 + DP_sombra²)) na janela de ±250 kb do 129. A estatística é o maior ganho de SQE entre
todos os j; a nula vem de 200 resíduos simulados ~ N(0, R) escalados pelo ruído do painel.
Uso: python3 -I segundo_snp.py hap.tsv sombra_por_snp.tsv [semente=1] [n_sim=200]"""
import sys, numpy as np, pandas as pd
hp, sp = sys.argv[1], sys.argv[2]
seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1; nsim = int(sys.argv[4]) if len(sys.argv) > 4 else 200
P129, JAN = 4680251, 250000
h = pd.read_csv(hp, sep='\t'); hap = h.iloc[:,4:].to_numpy(np.int8); d = (hap[:,0::2]+hap[:,1::2]).astype(float)
idx = {p:k for k,p in enumerate(h.pos)}
W = pd.read_csv(sp, sep='\t'); W = W[abs(W.pos-P129) <= JAN].reset_index(drop=True)
X = d[[idx[p] for p in W.pos]]; X = (X-X.mean(1, keepdims=True))/X.std(1, keepdims=True); R = X @ X.T / X.shape[1]
e = W.resid.to_numpy(); sd = W.z_sombra_sd.to_numpy(); wts = 1/(1+sd**2)
def ganhos(res):
    num = (R*(wts*res)[:,None]).sum(0); den = (R**2*wts[:,None]).sum(0)
    return num**2/den, num/den
g, b = ganhos(e); j = int(np.argmax(g))
rng = np.random.default_rng(seed); L = np.linalg.cholesky(R + 1e-3*np.eye(len(W)))
mx = np.array([ganhos((L @ rng.standard_normal(len(W)))*np.sqrt(1+sd**2))[0].max() for _ in range(nsim)])
print(f"n_snps={len(W)} SQE_ponderada_sombra={(wts*e**2).sum():.1f}")
print(f"melhor SNP extra: pos={W.pos[j]} ganho={g[j]:.1f} b={b[j]:.2f} z_obs={W.z_alt[j]:.2f} r_129={W.r_129[j]:.2f}")
print(f"nula: mediana={np.median(mx):.1f} p95={np.percentile(mx,95):.1f} p_empirico={np.mean(mx >= g[j]):.2f} (semente {seed}, {nsim} simulações)")
