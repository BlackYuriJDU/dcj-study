"""Bugs plantados (S1): cada mutante é o arquivo REAL lido como texto, com uma troca feita em memória.

Nada é gravado em pipeline/. Se o trecho não aparecer exatamente uma vez, o código mudou e o script para.
"""
import contextlib
import sys
import types

import sim_comum as K

ABF = K.RAIZ / "pipeline/lib/coloc_abf.py"
SUSIE = K.RAIZ / "pipeline/lib/susie_rss.py"
TIPOS = K.RAIZ / "research/onda2_stx6_tipos_celulares/scripts/coloc_tipos_celulares.py"

TROCA_A = ("math.log(p12) + ls12]", "math.log(p1) + math.log(p2) + math.log(p12) + ls12]")
TROCA_B = ("return 0.5 * (math.log(v) - math.log(w + v) + r * z * z)", "return 0.5 * (math.log(r) + r * z * z)")
# W = 0,0016 = 0,04² nos dois traços: as duas constantes que definem W
TROCA_C = (("W_CASO_CONTROLE = 0.2 ** 2 ", "W_CASO_CONTROLE = 0.04 ** 2 "), ("SD_PRIOR_QUANT = 0.15 ", "SD_PRIOR_QUANT = 0.04 "))
TROCA_D = ("P12_COLOC_SUSIE = 5e-6 ", "P12_COLOC_SUSIE = 1e-5 ")
TROCA_E = ("        elif kt in ld:\n            d, s = ld[kt], -1\n", "")


def modulo(caminho, nome, *trocas):
    txt = caminho.read_text(encoding="utf-8")
    for velho, novo in trocas:
        if txt.count(velho) != 1:
            raise SystemExit(f"{caminho.name}: trecho do mutante {nome} aparece {txt.count(velho)} vezes, não 1")
        txt = txt.replace(velho, novo)
    m = types.ModuleType(nome)
    m.__file__ = str(caminho)
    exec(compile(txt, f"{caminho.name}<{nome}>", "exec"), m.__dict__)
    return m


ABF_CERTO = K.C
ABF_MUT = {"a": modulo(ABF, "a", TROCA_A), "b": modulo(ABF, "b", TROCA_B), "c": modulo(ABF, "c", *TROCA_C),
           "v0.4": modulo(ABF, "v04", TROCA_A, TROCA_B, *TROCA_C)}
SUSIE_D = modulo(SUSIE, "d", TROCA_D)
no_painel = modulo(TIPOS, "tipos").no_painel
no_painel_e = modulo(TIPOS, "tipos_e", TROCA_E).no_painel


def pp_abf(mod, t1, t2):
    """PP.H0–H4 do coloc.abf de um módulo, com os padrões dele (tipos, W e priors)."""
    return mod.combinar(K.lbf(t1, mod.prior_w("cc"), mod), K.lbf(t2, mod.prior_w("quant"), mod), *mod.PRIORS_PADRAO)


@contextlib.contextmanager
def coloc_abf_e(mod):
    """`coloc_susie` faz `import coloc_abf` ao ser chamada: aqui ela recebe o módulo mutante."""
    real = sys.modules["coloc_abf"]
    sys.modules["coloc_abf"] = mod
    try:
        yield
    finally:
        sys.modules["coloc_abf"] = real


def pp_susie_um_efeito(l1, l2, susie=K.S, abf=K.C):
    """`coloc_susie` com os priors padrão da função, sobre dois "ajustes" de um efeito só."""
    f = [{"p": len(x), "sets": {"cs_index": [0]}, "lbf_variable": [x]} for x in (l1, l2)]
    with coloc_abf_e(abf):
        return susie.coloc_susie(*f)[0]["pp"]


def cadeia(reg, rng, z1, z2, n2):
    """Leva a região pela cadeia de alelos do repositório (casar_com_gwas → no_painel).

    Cada variante do QTL troca REF/ALT com probabilidade P_TROCA (e o sinal de β). Devolve, para a versão certa
    e para o mutante e, (índices no painel, z1, z2)."""
    H = sys.modules.get("harmoniza") or __import__("harmoniza")
    troca = rng.random(reg.p) < K.P_TROCA
    e2 = reg.ep2[n2]
    gwas, qtl = [], {}
    for i, (pos, ref, alt) in enumerate(reg.chaves):
        gwas.append({"pos": pos, "outro": ref, "efeito": alt, "beta": float(z1[i] * reg.ep1[i]),
                     "se": float(reg.ep1[i]), "p": None, "eaf": None})
        b = float(z2[i] * e2[i])
        if troca[i]:
            qtl[(pos, alt, ref)] = {"beta": -b, "se": float(e2[i])}
        else:
            qtl[(pos, ref, alt)] = {"beta": b, "se": float(e2[i])}
    pares, _ = H.casar_com_gwas(qtl, H.indexar_gwas(gwas))
    if not hasattr(reg, "por_id"):
        reg.por_id = {id(d): i for i, d in enumerate(reg.ld.values())}
    out = []
    for f in (no_painel, no_painel_e):
        dos, a, b = f(pares, reg.ld)
        out.append(([reg.por_id[id(d)] for d in dos], a, b))
    return out


def credivel(reg, idx, z1, z2, n2, mod=K.C):
    """Conjunto credível de 95% da causal compartilhada (coloc.abf), em índices do painel."""
    e1, e2 = reg.ep1, reg.ep2[n2]
    l1 = K.lbf([(z * e1[i], e1[i]) for i, z in zip(idx, z1)], mod.prior_w("cc"), mod)
    l2 = K.lbf([(z * e2[i], e2[i]) for i, z in zip(idx, z2)], mod.prior_w("quant"), mod)
    return {idx[k] for k in mod.conjunto_credivel(mod.snp_pp_h4(l1, l2))}, l1, l2
