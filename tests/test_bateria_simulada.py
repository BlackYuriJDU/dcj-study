"""Testes contra erros que o repositório já cometeu (CORRECOES.md: G1, G3, G4 e os alelos trocados de 23/12/2026) e contra a
troca dos p12 padrão. Simulação de métodos, com dados 100% sintéticos: fala do código, não da doença.

Os dois primeiros são determinísticos. O terceiro é a calibração em desenho equilibrado, proposta pela conferência cega da
simulação de métodos: 1.000 regiões com semente fixa, H0 a H4 sorteadas com 20% cada e efeitos do prior do coloc. Cada PP
é corrigido pelo prior declarado; numa implementação correta, a soma dos PP de cada hipótese bate com o número de regiões
em que ela é verdadeira. Não há versão de referência. Reprova se algum |z| > 3,09 (α 1%, Bonferroni para cinco hipóteses).
"""
import sys
from pathlib import Path

import numpy as np
from scipy.stats import norm

RAIZ = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(RAIZ / d) for d in ("pipeline/lib", "pipeline/scripts", "research/onda2_stx6_tipos_celulares/scripts")]
import coloc_abf as C  # noqa: E402
import coloc_tipos_celulares as T  # noqa: E402
import harmoniza as H  # noqa: E402
import susie_rss as S  # noqa: E402
from coloc_susie_stx6 import ler_ld  # noqa: E402

N = 1_000                                      # regiões: no #97, 160 de 160 rodadas deste tamanho pegaram cada erro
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
        """(z1, z2) sob a hipótese 0–4."""
        c1 = c2 = int(rng.integers(self.p))
        if hip == 3:
            c2 = int(rng.integers(self.p - 1))
            c2 += c2 >= c1
        b1, b2 = rng.standard_normal(2) * np.sqrt([W1, W2])
        z = []
        for c, lam in ((c1, b1 / self.ep1[c1] if hip in (1, 3, 4) else 0), (c2, b2 / self.ep2[c2] if hip in (2, 3, 4) else 0)):
            z.append(lam * self.R[:, c] + self.L @ rng.standard_normal(self.L.shape[1]))
        return z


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


def _cadeia(reg, rng, z1, z2):
    """Passa a região por casar_com_gwas → no_painel, com parte do eQTL no alelo contrário: (índices, z1, z2)."""
    troca = rng.random(reg.p) < P_TROCA
    gwas, qtl = [], {}
    for i, (pos, ref, alt) in enumerate(reg.ld):
        gwas.append({"pos": pos, "outro": ref, "efeito": alt, "beta": float(z1[i] * reg.ep1[i]), "se": float(reg.ep1[i]),
                     "p": None, "eaf": None})
        b = float(z2[i] * reg.ep2[i])
        qtl[(pos, alt, ref) if troca[i] else (pos, ref, alt)] = {"beta": -b if troca[i] else b, "se": float(reg.ep2[i])}
    dos, x1, x2 = T.no_painel(H.casar_com_gwas(qtl, H.indexar_gwas(gwas))[0], reg.ld)
    onde = {id(d): i for i, d in enumerate(reg.ld.values())}
    return [onde[id(d)] for d in dos], np.array(x1), np.array(x2)


def _equilibrar(pp, p, p12):
    """PP sob 20% para cada hipótese, a proporção em que as regiões são sorteadas."""
    x = np.array(pp) * 0.2 / _pi(p, p12)
    return x / x.sum()


def _z_calibracao(hips, pp):
    """z de cada hipótese: regiões em que ela é verdadeira menos a soma dos PP."""
    pp = np.array(pp)
    return (np.eye(5)[hips] - pp).sum(0) / np.sqrt((pp * (1 - pp)).sum(0))


def test_calibracao_em_desenho_equilibrado():
    """coloc.abf direto; coloc.susie, com um efeito por traço, depois da cadeia de alelos."""
    reg = Regiao()
    hips, abf, sus = [], [], []
    for i in range(N):
        rng = np.random.default_rng([SEMENTE, i])
        h = int(rng.integers(5))
        z1, z2 = reg.sorteia(rng, h)
        hips.append(h)
        l1, l2 = _lbf(_traco(z1, reg.ep1), "cc"), _lbf(_traco(z2, reg.ep2), "quant")
        abf.append(_equilibrar(C.combinar(l1, l2, *C.PRIORS_PADRAO), reg.p, P12_ABF))
        idx, x1, x2 = _cadeia(reg, rng, z1, z2)
        f = [{"p": len(idx), "sets": {"cs_index": [0]}, "lbf_variable": [x]}
             for x in (_lbf_proprio(x1, reg.ep1[idx], W1), _lbf_proprio(x2, reg.ep2[idx], W2))]
        sus.append(_equilibrar(S.coloc_susie(*f)[0]["pp"], reg.p, P12_SUSIE))
    for nome, pp in (("coloc.abf", abf), ("coloc.susie", sus)):
        z = _z_calibracao(hips, pp)
        assert (abs(z) < norm.isf(0.01 / 2 / 5)).all(), f"{nome}: z de H0 a H4 = {np.round(z, 1)}"
