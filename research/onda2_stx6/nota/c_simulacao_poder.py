"""Análise C (PLANO.md, Q3): se a variante causal fosse a mesma, o SuSiE recuperaria H4 com esse n e esse LD?

Para cada conjunto, o ajuste do GWAS é o real. O z do eQTL é simulado: z ~ N(λ·R[:, c], R) com o LD do painel.
S1 (variante compartilhada): c sorteada pela PIP do conjunto credível do GWAS; λ = z observado do eQTL no líder do GWAS.
S2 (variante distinta): c = líder observado do eQTL; λ = z observado nele.
Saídas por réplica: PP.H4 máx do coloc.susie (0 se algum traço fica sem conjunto credível) e PP.H4 do ABF
(p12 = 5e-6 nos dois), com os EP observados do eQTL.
Regras: poder = fração de S1 com H4_susie ≥ 0,8; falso positivo = fração de S2 com H4_susie ≥ 0,8.
S3 (PÓS-PLANO, acrescentado depois de ver B): duas variantes causais, c1 sorteada pela PIP do CS do GWAS e
c2 = líder do eQTL, com λ conjunto = R_SS⁻¹ z_S (efeitos conjuntos estilo COJO no líder do GWAS e no do eQTL).
Pergunta: com um sinal compartilhado E outro distinto, o SuSiE acha o compartilhado?
Uso: python3 c_simulacao_poder.py [n_replicas] [S1,S2,S3]"""
import sys
from multiprocessing import Pool

import numpy as np

import comum as K

S = K.S
sys.path.insert(0, str(K.RAIZ / "pipeline" / "lib"))
import coloc_abf as C  # noqa: E402

ALVOS = ["QTD000083", "QTD000082", "QTD000379", "QTD000389"]
SEMENTE = 20261214
P12 = 5e-6


def raiz_ld(R):
    A = np.array(R)
    w, V = np.linalg.eigh((A + A.T) / 2)
    return V * np.sqrt(np.clip(w, 0, None))


def preparar(q):
    d = K.carregar(q)
    f1 = S.run_susie(d["z1"], d["R"], K.N_GWAS)
    l = f1["sets"]["cs_index"][0]
    cs = f1["sets"]["cs"][0]
    pesos = np.array([f1["alpha"][l][j] for j in cs])
    d.update(f1=f1, cs_gwas=cs, pesos=pesos / pesos.sum())
    return d


def uma(d, Lr, rng, cenario):
    i = d["i_lider"]
    if cenario == "S1":
        c = int(rng.choice(d["cs_gwas"], p=d["pesos"]))
        lam = d["z2"][i]
    elif cenario == "S2":
        c = max(range(len(d["z2"])), key=lambda k: abs(d["z2"][k]))
        lam = d["z2"][c]
    else:
        e = max(range(len(d["z2"])), key=lambda k: abs(d["z2"][k]))
        c = int(rng.choice(d["cs_gwas"], p=d["pesos"]))
        A = np.array(d["R"])
        Rss = A[np.ix_([i, e], [i, e])]
        lam1, lam2 = np.linalg.solve(Rss, np.array([d["z2"][i], d["z2"][e]]))
        z = lam1 * A[:, c] + lam2 * A[:, e] + Lr @ rng.standard_normal(Lr.shape[1])
        return _ajustar(d, z.tolist(), c)
    z = lam * np.array(d["R"])[:, c] + Lr @ rng.standard_normal(Lr.shape[1])
    return _ajustar(d, z.tolist(), c)


def _ajustar(d, z, c):
    f2 = S.run_susie(z, d["R"], d["n"])
    cc = S.coloc_susie(d["f1"], f2, 1e-4, 1e-4, P12)
    h4s = max((r["pp"][4] for r in cc), default=0.0)
    abf = C.coloc(list(zip(d["bg"], d["sg"])), [(zz * s, s) for zz, s in zip(z, d["se"])],
                  "cc", "quant", sdY2=1.0, priors=(1e-4, 1e-4, P12))["pp"][4]
    return c, h4s, abf, len(f2["sets"]["cs"])


def tarefa(args):
    q, cenario, nrep, k = args
    d = preparar(q)
    Lr = raiz_ld(d["R"])
    rng = np.random.default_rng(SEMENTE + 1000 * k + {"S1": 0, "S2": 500, "S3": 700}[cenario])
    return q, cenario, [uma(d, Lr, rng, cenario) for _ in range(nrep)], d


def main():
    nrep = int(sys.argv[1]) if len(sys.argv) > 1 else 200
    cens = sys.argv[2].split(",") if len(sys.argv) > 2 else ["S1", "S2"]
    saida = K.AQUI / "resultados"
    saida.mkdir(exist_ok=True)
    sufixo = "" if cens == ["S1", "S2"] else "_" + "".join(cens).lower()
    jobs = [(q, c, nrep, k) for k, q in enumerate(ALVOS) for c in cens]
    with Pool(4) as pool:
        res = pool.map(tarefa, jobs)
    bruto = ["conjunto\tcenario\treplica\tvariante_causal_b37\tPP.H4_susie\tPP.H4_abf\tn_CS_eQTL"]
    resumo = ["conjunto\tcenario\tn\tfracao_H4susie>=0.8\tIC95_Wilson\tfracao_H4abf>=0.8\tmediana_H4susie\t"
              "fracao_sem_CS_eQTL"]
    for q, cen, rs, d in res:
        for r_i, (c, h, a, ncs) in enumerate(rs):
            bruto.append(f"{q}\t{cen}\t{r_i}\t{d['chaves'][c][0]}\t{h:.4f}\t{a:.4f}\t{ncs}")
        n = len(rs)
        x = sum(h >= 0.8 for _, h, _, _ in rs)
        lo, hi = wilson(x, n)
        resumo.append(f"{q} {K.rotulo(q)}\t{cen}\t{n}\t{x / n:.3f}\t{lo:.3f}–{hi:.3f}\t"
                      f"{sum(a >= 0.8 for _, _, a, _ in rs) / n:.3f}\t{float(np.median([h for _, h, _, _ in rs])):.3f}\t"
                      f"{sum(ncs == 0 for *_, ncs in rs) / n:.3f}")
    (saida / f"c_replicas{sufixo}.tsv").write_text("\n".join(bruto) + "\n")
    (saida / f"c_resumo{sufixo}.tsv").write_text("\n".join(resumo) + "\n")
    print("\n".join(resumo))


def wilson(x, n, z=1.959964):
    p = x / n
    den = 1 + z * z / n
    centro = (p + z * z / (2 * n)) / den
    meia = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return max(0.0, centro - meia), min(1.0, centro + meia)


if __name__ == "__main__":
    main()
