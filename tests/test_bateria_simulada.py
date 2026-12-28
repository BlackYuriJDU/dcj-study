"""Testes contra erros que o repositório já cometeu (CORRECOES.md: G1, G3, G4 e os alelos trocados de 23/12/2026) e contra a
troca dos p12 padrão. Simulação de métodos, com dados 100% sintéticos: fala do código, não da doença.

Os dois primeiros são determinísticos. A bateria simula 1.600 regiões em cada um de seis estratos, com semente fixa, e
confere identidades que toda implementação correta cumpre, sem comparar com uma versão de referência:

- V1, coloc.abf: π₀·m₀(PP_k) = π_k·m_k(PP₀) para k = 1, 2, em que m_h é a média nas regiões simuladas sob H_h;
- V3, coloc.susie: a mesma identidade entre H3 e H4, com π de p12 = 5e-6;
- V6, cadeia de alelos: com REF/ALT trocados em parte do eQTL, o conjunto de 95% contém a causal em ≥ 95% das vezes.
"""
import math
import sys
from pathlib import Path

import numpy as np
from scipy.stats import binom, norm

RAIZ = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(RAIZ / d) for d in ("pipeline/lib", "pipeline/scripts", "research/onda2_stx6_tipos_celulares/scripts")]
import coloc_abf as C  # noqa: E402
import coloc_tipos_celulares as T  # noqa: E402
import harmoniza as H  # noqa: E402
import susie_rss as S  # noqa: E402
from coloc_susie_stx6 import ler_ld  # noqa: E402

N = 1_600                                      # regiões por estrato: o menor n que pega o p12 trocado
SEMENTE = 10
N_GWAS, N_CASOS, N_EQTL = 17_679, 4_110, 4_000
P_TROCA = 107 / 295                            # fração de alelos trocados no Bryois (CORRECOES.md, 23/12/2026)
# O gerador tem priors próprios. Se lesse os da biblioteca testada, simulador e método errariam juntos e nada reprovaria.
W1, W2, P1, P2, P12_ABF, P12_SUSIE = 0.04, 0.0225, 1e-4, 1e-4, 1e-5, 5e-6


def test_no_painel_inverte_o_sinal_quando_os_alelos_estao_trocados():
    """A variante com REF/ALT trocados fica, com a dosagem do painel e os dois z invertidos; a ausente do painel sai."""
    ld = {(100, "A", "G"): [0, 1, 2], (200, "C", "T"): [2, 1, 0]}

    def par(pos, ref, alt):
        return {"pos": pos, "ref": ref, "alt": alt, "beta_gwas": 0.2, "se_gwas": 0.1, "qtl": {"beta": 0.6, "se": 0.2}}
    dos, z1, z2 = T.no_painel([par(100, "A", "G"), par(200, "T", "C"), par(300, "A", "C")], ld)
    assert dos == [[0, 1, 2], [2, 1, 0]]
    assert np.allclose(z1, [2, -2]) and np.allclose(z2, [3, -3])


def test_p12_padrao_de_cada_metodo():
    """O padrão do coloc.susie é 5e-6; o do coloc.abf é 1e-5 (coloc 5.2.3)."""
    assert S.P12_COLOC_SUSIE == P12_SUSIE and C.PRIORS_PADRAO == (P1, P2, P12_ABF)


class Regiao:
    """LD e frequências versionados; z ~ N(λ·R[:, c], R), com causal uniforme e efeito sorteado do prior do coloc."""

    def __init__(self):
        self.ld = ler_ld()
        dos = np.array(list(self.ld.values()), dtype=float)
        R = np.corrcoef(dos)
        self.R = (R + R.T) / 2
        np.fill_diagonal(self.R, 1.0)
        self.p = len(R)
        w, U = np.linalg.eigh(self.R)
        self.L = U[:, w > 1e-8] * np.sqrt(w[w > 1e-8])
        f = dos.mean(axis=1) / 2
        h, phi = 2 * f * (1 - f), N_CASOS / N_GWAS
        self.ep1, self.ep2 = 1 / np.sqrt(h * N_GWAS * phi * (1 - phi)), 1 / np.sqrt(h * N_EQTL)

    def sorteia(self, rng, hip):
        """(causal do traço 1, z1, z2) sob a hipótese 0–4."""
        c1 = c2 = int(rng.integers(self.p))
        if hip == 3:
            c2 = int(rng.integers(self.p - 1))
            c2 += c2 >= c1
        b1, b2 = rng.standard_normal(2) * np.sqrt([W1, W2])
        z = []
        for c, lam in ((c1, b1 / self.ep1[c1] if hip in (1, 3, 4) else 0), (c2, b2 / self.ep2[c2] if hip in (2, 3, 4) else 0)):
            z.append(lam * self.R[:, c] + self.L @ rng.standard_normal(self.L.shape[1]))
        return c1, *z


def _pi(p, p12):
    """Probabilidade a priori de H0…H4 numa região de p variantes."""
    w = np.array([1.0, p * P1, p * P2, p * (p - 1) * P1 * P2, p * p12])
    return w / w.sum()


def _traco(z, ep):
    return list(zip((z * ep).tolist(), ep.tolist()))


def _lbf(traco, tipo):
    """Pela biblioteca, com o prior dela."""
    w = C.prior_w(tipo)
    return [C.log_abf(b, s, w) for b, s in traco]


def _lbf_proprio(z, ep, w):
    """Log-fator de Bayes do modelo que gerou os dados, para testar o coloc.susie isolado."""
    v = ep ** 2
    return (0.5 * (np.log(v / (v + w)) + z ** 2 * w / (v + w))).tolist()


def _z_identidade(a, b, pa, pb):
    a, b = np.array(a), np.array(b)
    return (pa * a.mean() - pb * b.mean()) / math.sqrt((pa ** 2 * a.var(ddof=1) + pb ** 2 * b.var(ddof=1)) / N)


def _causal_no_conjunto(reg, rng, c, z1, z2):
    """Passa a região por casar_com_gwas → no_painel → coloc.abf, com parte do eQTL no alelo contrário."""
    troca = rng.random(reg.p) < P_TROCA
    gwas, qtl = [], {}
    for i, (pos, ref, alt) in enumerate(reg.ld):
        gwas.append({"pos": pos, "outro": ref, "efeito": alt, "beta": float(z1[i] * reg.ep1[i]), "se": float(reg.ep1[i]),
                     "p": None, "eaf": None})
        b = float(z2[i] * reg.ep2[i])
        qtl[(pos, alt, ref) if troca[i] else (pos, ref, alt)] = {"beta": -b if troca[i] else b, "se": float(reg.ep2[i])}
    dos, x1, x2 = T.no_painel(H.casar_com_gwas(qtl, H.indexar_gwas(gwas))[0], reg.ld)
    onde = {id(d): i for i, d in enumerate(reg.ld.values())}
    idx = [onde[id(d)] for d in dos]
    l1 = _lbf([(z * reg.ep1[i], reg.ep1[i]) for i, z in zip(idx, x1)], "cc")
    l2 = _lbf([(z * reg.ep2[i], reg.ep2[i]) for i, z in zip(idx, x2)], "quant")
    return c in {idx[k] for k in C.conjunto_credivel(C.snp_pp_h4(l1, l2))}


def test_bateria_simulada():
    reg = Regiao()
    acertos, abf, sus = 0, {}, {}
    for i in range(N):
        rng = np.random.default_rng([SEMENTE, 5, i])
        acertos += _causal_no_conjunto(reg, rng, *reg.sorteia(rng, 4))
    for h in range(5):
        for i in range(N):
            _, z1, z2 = reg.sorteia(np.random.default_rng([SEMENTE, h, i]), h)
            if h <= 2:
                l1, l2 = _lbf(_traco(z1, reg.ep1), "cc"), _lbf(_traco(z2, reg.ep2), "quant")
                abf.setdefault(h, []).append(C.combinar(l1, l2, *C.PRIORS_PADRAO))
            else:
                f = [{"p": reg.p, "sets": {"cs_index": [0]}, "lbf_variable": [x]}
                     for x in (_lbf_proprio(z1, reg.ep1, W1), _lbf_proprio(z2, reg.ep2, W2))]
                sus.setdefault(h, []).append(S.coloc_susie(*f)[0]["pp"])
    pi, pis = _pi(reg.p, P12_ABF), _pi(reg.p, P12_SUSIE)
    for k in (1, 2):
        z = _z_identidade([x[k] for x in abf[0]], [x[0] for x in abf[k]], pi[0], pi[k])
        assert abs(z) < norm.isf(0.0005), f"V1: H0 × H{k}, z = {z:.1f}"
    z = _z_identidade([x[4] for x in sus[3]], [x[3] for x in sus[4]], pis[3], pis[4])
    assert abs(z) < norm.isf(0.001), f"V3: z = {z:.1f}"
    assert binom.cdf(acertos, N, 0.95) >= 0.002, f"V6: causal no conjunto de 95% em {acertos}/{N}"
