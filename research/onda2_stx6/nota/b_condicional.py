"""Análise B (PLANO.md, Q2): o eQTL no líder do GWAS é sinal próprio ou sombra de outra variante?

Condicional de estatística resumida com LD do painel (estilo COJO): z_j|S = (z_j − R_jS R_SS⁻¹ z_S)/√(1 − R_jS R_SS⁻¹ R_Sj).
Para cada conjunto: z do eQTL no líder do GWAS (alelo de risco) condicionado (i) ao líder do eQTL, (ii) a cada
líder de conjunto credível do eQTL (SuSiE L = 10, cobertura 0,95, pureza 0,5) e (iii) a todos esses juntos;
e o z do líder do eQTL condicionado ao líder do GWAS.
PÓS-PLANO (pedido da revisão adversária): também condicionado ao líder do eQTL + rs2331902 (b37 180.994.590,
líder do eQTL do Fairfax naive), para testar um terceiro sinal.
Regra: |z_cond(líder GWAS)| ≥ 3 efeito próprio; < 2 explicado por outra variante; entre 2 e 3 indeterminado.
Uso: python3 b_condicional.py"""
import math

import numpy as np

import comum as K

S = K.S
# Plano: IFNγ, Listeria, Salmonella; controles Fairfax LPS 2 h e cérebro. Fairfax naive e LPS 24 h
# acrescentados ao escrever o script (antes de rodar), por serem os outros conjuntos do mesmo estudo.
ALVOS = ["QTD000082", "QTD000379", "QTD000389", "QTD000083", "QTD000075", "QTD000434", "QTD000051",
         "QTD000081", "QTD000084"]


def condicional_conjunto(z, R, j, S_):
    """z_j condicionado ao conjunto S_ (índices). Devolve None se a variância residual < 0,0975 (r² > 0,9025)."""
    S_ = [s for s in S_ if s != j]
    if not S_:
        return z[j]
    Rss = np.array([[R[a][b] for b in S_] for a in S_]) + 1e-6 * np.eye(len(S_))
    rjs = np.array([R[j][b] for b in S_])
    w = np.linalg.solve(Rss, rjs)
    var = 1.0 - float(rjs @ w)
    if var < 1 - 0.95 ** 2:
        return None
    return (z[j] - float(w @ np.array([z[b] for b in S_]))) / math.sqrt(var)


def veredito(zc):
    if zc is None:
        return "LD quase perfeito"
    a = abs(zc)
    return "efeito próprio" if a >= 3 else ("explicado por outra variante" if a < 2 else "indeterminado")


def main():
    saida = K.AQUI / "resultados" / "b_condicional.tsv"
    saida.parent.mkdir(exist_ok=True)
    cab = ("conjunto\tz_eQTL_lider_GWAS(risco)\tlider_eQTL(b37,rsid,z_risco)\tr(lider_GWAS,lider_eQTL)\t"
           "z_lider_GWAS|lider_eQTL\tz_lider_eQTL|lider_GWAS\tlideres_CS_eQTL(b37,r_com_lider_GWAS)\t"
           "z_lider_GWAS|cada_CS\tz_lider_GWAS|todos_CS\tveredito(|lider_eQTL)\tveredito(|todos_CS)\t"
           "z_lider_GWAS|lider_eQTL+rs2331902(pos-plano)")
    linhas = [cab]
    fmt = lambda v: "LD≈1" if v is None else f"{v:+.2f}"  # noqa: E731
    for q in ALVOS:
        d = K.carregar(q)
        i, z, R = d["i_lider"], d["z2"], d["R"]
        s = 1.0 if d["z1"][i] > 0 else -1.0          # orienta para o alelo de risco do GWAS
        e = max(range(len(z)), key=lambda k: abs(z[k]))
        zc_g = condicional_conjunto(z, R, i, [e])
        zc_e = condicional_conjunto(z, R, e, [i])
        fit = S.run_susie(z, R, d["n"])
        cs_lid = [max(c, key=lambda j, l=l: fit["alpha"][l][j])
                  for l, c in zip(fit["sets"]["cs_index"], fit["sets"]["cs"])]
        cada = [condicional_conjunto(z, R, i, [c]) for c in cs_lid]
        todos = condicional_conjunto(z, R, i, cs_lid) if cs_lid else z[i]
        r2331 = next((k for k, c in enumerate(d["chaves"]) if c[0] == 180_994_590), None)
        extra = condicional_conjunto(z, R, i, sorted({e, r2331})) if r2331 is not None else None
        lid_txt = ";".join(f"{d['chaves'][c][0]},{R[i][c]:+.2f}" for c in cs_lid) or "nenhum"
        cada_txt = ";".join(fmt(None if v is None else s * v) for v in cada) or "—"
        linhas.append(
            f"{q} {K.rotulo(q)}\t{s * z[i]:+.2f}\t{d['chaves'][e][0]},{d['rsid'][e]},{s * z[e]:+.2f}\t{R[i][e]:+.3f}\t"
            f"{fmt(None if zc_g is None else s * zc_g)}\t{fmt(None if zc_e is None else s * zc_e)}\t{lid_txt}\t{cada_txt}\t"
            f"{fmt(None if todos is None else s * todos)}\t{veredito(zc_g) if e != i else 'líder é o mesmo'}\t"
            f"{veredito(todos) if cs_lid else 'sem CS'}\t{fmt(None if extra is None else s * extra)}")
        print(linhas[-1], flush=True)
    saida.write_text("\n".join(linhas) + "\n")


if __name__ == "__main__":
    main()
