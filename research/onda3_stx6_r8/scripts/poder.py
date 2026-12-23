"""Poder dos testes do PLANO.md, calculado antes de baixar qualquer dado novo (usa só GWAS, LD e efeitos já publicados
no repositório).

(1) Direção: poder unicaudal de z = β·√(n·2p(1−p)) (β em SD do traço), com o efeito do Fairfax inteiro e pela metade
    (a metade desconta a maldição do vencedor), em α = 0,05 e no pior passo de Holm com 3 testes (0,05/3).
(2) Colocalização: fração de réplicas com PP.H4 ≥ 0,8 (ABF, p12 = 5e-6) quando o eQTL e o GWAS têm a MESMA variante
    causal, sorteada pela PIP de um sinal só do GWAS; z do eQTL ~ N(λ·R[:, c], R), LD de 503 europeus do 1000G.
Saída: resultados/poder.tsv. Uso: python3 -I poder.py"""
import math
import sys
from pathlib import Path
from statistics import NormalDist

import numpy as np

AQUI = Path(__file__).resolve().parent
RAIZ = AQUI.parents[2]
sys.path.insert(0, str(RAIZ / "research" / "onda2_stx6" / "nota"))
import comum as K  # noqa: E402

N = NormalDist()
NSIM, SEMENTE = 2000, 20261223
PRIORS = (1e-4, 1e-4, 5e-6)
DPQ_LIDER, DPQ_REP = 2 * 0.43 * 0.57, 2 * 0.117 * 0.883  # rs11586493 e rs2331902 no Fairfax
# teste: (rótulo, [n dos conjuntos], 2p(1−p), efeito do Fairfax em SD, tem coloc)
TESTES = {
    "T1": ("MacroMap LPS 6 h, líder do GWAS", [188], DPQ_LIDER, 0.47, True),
    "T2": ("Nassiri IFNγ 24 h + MacroMap IFNγ 24 h, líder do GWAS", [139, 195], DPQ_LIDER, 0.48, True),
    "T3": ("Nassiri repouso, rs2331902", [177], DPQ_REP, 0.70, False),
    "S1": ("Nassiri LPS 24 h, líder do GWAS", [176], DPQ_LIDER, 0.14, True),
}


def poder_direcao(ns, dpq, beta, alfa):
    """Stouffer com pesos √n; com um conjunto só é o teste z simples."""
    ncp = sum(math.sqrt(n) * beta * math.sqrt(n * dpq) for n in ns) / math.sqrt(sum(ns))
    return N.cdf(ncp - N.inv_cdf(1 - alfa))


def labf(z, v, w):
    r = w / (w + v)
    return 0.5 * (np.log(1 - r) + r * z ** 2)


def logsum(x):
    m = x.max(axis=-1, keepdims=True)
    return (m + np.log(np.exp(x - m).sum(axis=-1, keepdims=True)))[..., 0]


def pp4(l1, l2):
    """PP.H4 (coloc ABF) de um GWAS fixo (l1: variantes) contra várias réplicas de eQTL (l2: réplicas × variantes)."""
    p1, p2, p12 = PRIORS
    s1, s2, s12 = logsum(l1[None, :]), logsum(l2), logsum(l1[None, :] + l2)
    h3 = math.log(p1 * p2) + s1 + s2 + np.log1p(-np.exp(np.minimum(s12 - s1 - s2, -1e-12)))
    t = np.stack([np.zeros_like(s2), math.log(p1) + np.broadcast_to(s1, s2.shape), math.log(p2) + s2, h3,
                  math.log(p12) + s12])
    return np.exp(t[4] - logsum(t.T))


def main():
    d = K.carregar("QTD000083")  # mesmas variantes do Fairfax; do eQTL só se usa a lista de variantes
    R = np.array(d["R"])
    z1, s1 = np.array(d["z1"]), np.array(d["sg"])
    l1 = labf(z1, s1 ** 2, 0.2 ** 2)
    pip = np.exp(l1 - l1.max())
    pip /= pip.sum()
    faf = np.array([np.mean(K.painel()[k]) / 2 for k in d["chaves"]])
    dpq = 2 * faf * (1 - faf)
    autoval, autovec = np.linalg.eigh(R)
    raiz = autovec * np.sqrt(np.clip(autoval, 0, None))
    rng = np.random.default_rng(SEMENTE)
    linhas = ["teste\trotulo\tn\tefeito_SD\tfracao_do_Fairfax\tpoder_direcao_0.05\tpoder_direcao_0.0167\tpoder_coloc_H4_0.8"]
    for t, (rot, ns, dq, beta, tem) in TESTES.items():
        for frac in (1.0, 0.5):
            b, nt = beta * frac, sum(ns)
            pc = "NA"
            if tem:
                c = rng.choice(len(pip), NSIM, p=pip)
                ruido = rng.standard_normal((NSIM, len(pip))) @ raiz.T
                z2 = ruido + R[c] * (b * np.sqrt(nt * dpq[c]))[:, None]
                pc = f"{np.mean(pp4(l1, labf(z2, 1 / (nt * dpq), 0.15 ** 2)) >= 0.8):.3f}"
            linhas.append(f"{t}\t{rot}\t{'+'.join(map(str, ns))}\t{b:.3f}\t{frac}\t{poder_direcao(ns, dq, b, 0.05):.3f}\t"
                          f"{poder_direcao(ns, dq, b, 0.05 / 3):.3f}\t{pc}")
    saida = AQUI.parent / "resultados"
    saida.mkdir(exist_ok=True)
    (saida / "poder.tsv").write_text("\n".join(linhas) + "\n", encoding="utf-8")
    print("\n".join(linhas))


if __name__ == "__main__":
    main()
