"""PRIMEIRA PROPOSTA, guardada como registro e fora do `make test`: testes que pegam os cinco erros plantados da simulação de métodos (RELATORIO.md, S1).

A versão adotada, com uma só verificação, é tests/test_bateria_simulada.py. Para rodar esta:
    python -m pytest research/simulacao_metodos/proposta_testes/bateria_minima.py -q
Os dois primeiros são determinísticos e instantâneos. O último é a bateria V1 + V3 + V6 do PLANO.md, com 1.600 regiões
em cada um dos seis estratos (9.600) e semente fixa (cerca de 10 segundos).
"""
import math
import sys
from pathlib import Path

import numpy as np
from scipy.stats import binom, norm

RAIZ = next(p for p in Path(__file__).resolve().parents if (p / "pipeline/lib/coloc_abf.py").exists())
sys.path[:0] = [str(RAIZ / d) for d in ("pipeline/lib", "research/onda2_stx6_tipos_celulares/scripts",
                                        "research/simulacao_metodos/scripts")]
import coloc_tipos_celulares as T  # noqa: E402
import sim_comum as K  # noqa: E402
import harmoniza as H  # noqa: E402

N, N2, BLOCO = 1_600, 4_000, 10
# O gerador não pode ler W da biblioteca testada: com W errado nela, simulador e método errariam juntos e nada reprovaria.
W1, W2 = 0.04, 0.0225
K.W1, K.W2 = W1, W2


def test_no_painel_inverte_o_sinal_quando_os_alelos_estao_trocados():
    """Erro (e), CORRECOES.md de 23/12/2026: a variante com REF/ALT trocados fica, com os dois z invertidos."""
    ld = {(100, "A", "G"): [0, 1, 2], (200, "C", "T"): [2, 1, 0]}

    def par(pos, ref, alt):
        return {"pos": pos, "ref": ref, "alt": alt, "beta_gwas": 0.2, "se_gwas": 0.1, "qtl": {"beta": 0.6, "se": 0.2}}
    dos, z1, z2 = T.no_painel([par(100, "A", "G"), par(200, "T", "C"), par(300, "A", "C")], ld)
    assert dos == [[0, 1, 2], [2, 1, 0]]
    assert np.allclose(z1, [2, -2]) and np.allclose(z2, [3, -3])


def test_p12_padrao_do_coloc_susie():
    """Erro (d): o padrão do coloc.susie é 5e-6, não o 1e-5 do coloc.abf."""
    assert K.S.P12_COLOC_SUSIE == 5e-6


def _lbf(traco, w):
    return [0.5 * (math.log(s * s / (s * s + w)) + (b / s) ** 2 * w / (s * s + w)) for b, s in traco]


def _simetria(a, b, pa, pb):
    """z da identidade π_a·m_a(PP_b) = π_b·m_b(PP_a)."""
    a, b = np.array(a), np.array(b)
    return (pa * a.mean() - pb * b.mean()) / math.sqrt((pa ** 2 * a.var(ddof=1) + pb ** 2 * b.var(ddof=1)) / N)


def _causal_no_conjunto(reg, rng, c, z1, z2):
    """Leva a região pela cadeia de alelos do repositório, com 107/295 das variantes trocadas (V6)."""
    e1, e2 = reg.ep1, reg.ep2[N2]
    troca = rng.random(reg.p) < K.P_TROCA
    gwas, qtl = [], {}
    for i, (pos, ref, alt) in enumerate(reg.chaves):
        gwas.append({"pos": pos, "outro": ref, "efeito": alt, "beta": float(z1[i] * e1[i]), "se": float(e1[i]),
                     "p": None, "eaf": None})
        b = float(z2[i] * e2[i])
        qtl[(pos, alt, ref) if troca[i] else (pos, ref, alt)] = {"beta": -b if troca[i] else b, "se": float(e2[i])}
    dos, x1, x2 = T.no_painel(H.casar_com_gwas(qtl, H.indexar_gwas(gwas))[0], reg.ld)
    onde = {id(d): i for i, d in enumerate(reg.ld.values())}
    idx = [onde[id(d)] for d in dos]
    l1 = K.lbf([(z * e1[i], e1[i]) for i, z in zip(idx, x1)], K.C.prior_w("cc"))
    l2 = K.lbf([(z * e2[i], e2[i]) for i, z in zip(idx, x2)], K.C.prior_w("quant"))
    return c in {idx[k] for k in K.C.conjunto_credivel(K.C.snp_pp_h4(l1, l2))}


def test_bateria_simulada_v1_v3_v6():
    reg = K.Regiao()
    abf, sus, acertos = {}, {}, 0
    for i in range(N):                         # V6 tem estrato próprio, como na bateria do PLANO.md
        rng = K.rng_de(BLOCO, 5, i)
        c, _, z1, z2 = reg.prior(rng, 4, N2)
        acertos += _causal_no_conjunto(reg, rng, c, z1, z2)
    for h in range(5):
        abf[h], sus[h] = [], []
        for i in range(N):
            rng = K.rng_de(BLOCO, h, i)
            _, _, z1, z2 = reg.prior(rng, h, N2)
            t1, t2 = reg.tracos(z1, z2, N2)
            l1, l2 = K.lbf(t1, K.C.prior_w("cc")), K.lbf(t2, K.C.prior_w("quant"))
            if h <= 2:
                abf[h].append(K.C.combinar(l1, l2, *K.C.PRIORS_PADRAO))
            else:
                # log-fator de Bayes do modelo que gerou os dados, para isolar o coloc.susie
                w1, w2 = _lbf(t1, W1), _lbf(t2, W2)
                f = [{"p": reg.p, "sets": {"cs_index": [0]}, "lbf_variable": [x]} for x in (w1, w2)]
                sus[h].append(K.S.coloc_susie(*f)[0]["pp"])
    pi, pis = K.pi_priori(reg.p, 1e-5), K.pi_priori(reg.p, 5e-6)
    for k in (1, 2):
        z = _simetria([x[k] for x in abf[0]], [x[0] for x in abf[k]], pi[0], pi[k])
        assert abs(z) < norm.isf(0.0005), f"V1: H0 × H{k}, z = {z:.1f}"
    z = _simetria([x[4] for x in sus[3]], [x[3] for x in sus[4]], pis[3], pis[4])
    assert abs(z) < norm.isf(0.001), f"V3: z = {z:.1f}"
    assert binom.cdf(acertos, N, 0.95) >= 0.002, f"V6: causal no conjunto de 95% em {acertos}/{N}"
