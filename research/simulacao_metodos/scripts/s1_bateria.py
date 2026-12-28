"""S1, detecção sem a versão certa (PLANO.md): regiões por estrato e verificações V1–V7 na versão certa e em cada mutante.

1) `python s1_bateria.py gerar`      reserva de seleção (bloco 4), 160 mil regiões por estrato
2) `python s1_bateria.py avaliar`    taxas por verificação × mutante × n e escolha da menor bateria
3) `python s1_bateria.py confirmar`  a escolhida em regiões novas (bloco 5)
Os lotes ficam em _cache/ (não versionado); o que se versiona são as taxas."""
import csv
import itertools
import json
import sys
from multiprocessing import Pool

import sim_comum as K  # antes do NumPy: fixa o BLAS em 1 thread
import numpy as np
from scipy.stats import binom, norm
import mutantes as M

VERSOES = ("certo", "a", "b", "c", "d", "e", "v0.4")
NS = (25, 50, 100, 200, 400, 800, 1600)
N2 = 4_000
ESTRATOS = ("H0", "H1", "H2", "H3", "H4", "forte", "cadeia")
USA = {"V1": ("H0", "H1", "H2"), "V2": ("H3", "H4"), "V3": ("H3", "H4"), "V4": ("H0",), "V5": ("forte",),
       "V6": ("cadeia",), "V7": ("H0", "H1", "H2", "H3", "H4")}
MAX_M, RESERVA, LOTE = (400, 1_600, 200) if K.FUMACA else (400, 160_000, 2_000)
ABF_VERS = ("certo", "a", "b", "c", "v0.4")     # versões que mudam o coloc.abf
SUS_VERS = ("certo", "a", "d", "v0.4")          # versões que mudam o coloc_susie (ADENDOS.md, item 1)
CAD_VERS = ("certo", "b", "c", "e", "v0.4")     # versões que mudam o conjunto credível da cadeia


def m_de(n):
    return min(MAX_M, RESERVA // n)


def lote(t):
    """Um lote de um estrato: PP.H0–H4 por versão (abf), PP.H3/H4 (coloc_susie) ou acerto do conjunto (cadeia)."""
    bloco, e, q, tam = t
    destino = K.CACHE / f"s1_{bloco}_{ESTRATOS[e]}_{q}_{tam}.npz"
    if destino.exists():
        return destino
    reg, nome = K.regiao(), ESTRATOS[e]
    abf = np.empty((len(ABF_VERS), tam, 5))
    sus = np.empty((len(SUS_VERS), tam, 2))
    cad = np.empty((len(CAD_VERS), tam), dtype=bool)
    for i in range(tam):
        rng = K.rng_de(bloco, e, q * LOTE + i)
        if nome == "forte":
            c1, _, z1, z2 = reg.grade(rng, 4, -1, 8.0, 8.0)
        else:
            c1, _, z1, z2 = reg.prior(rng, 4 if nome == "cadeia" else e, N2)
        if nome == "cadeia":
            certo, mut = M.cadeia(reg, rng, z1, z2, N2)
            for k, v in enumerate(CAD_VERS):
                usa = mut if v == "e" else certo
                cad[k, i] = c1 in M.credivel(reg, *usa, N2, M.ABF_MUT.get(v, K.C))[0]
            continue
        t1, t2 = reg.tracos(z1, z2, N2)
        for k, v in enumerate(ABF_VERS):
            abf[k, i] = M.pp_abf(M.ABF_MUT.get(v, K.C), t1, t2)
        if nome in ("H3", "H4"):
            a, b = K.lbf(t1, K.W1), K.lbf(t2, K.W2)
            for k, v in enumerate(SUS_VERS):
                pp = M.pp_susie_um_efeito(a, b, M.SUSIE_D if v == "d" else K.S, M.ABF_MUT.get(v, K.C))
                sus[k, i] = pp[3:]
    K.CACHE.mkdir(parents=True, exist_ok=True)
    tmp = destino.with_suffix(".tmp.npz")
    np.savez(tmp, **({"cad": cad} if nome == "cadeia" else {"abf": abf, "sus": sus}))
    tmp.replace(destino)
    return destino


def gerar(bloco, por_estrato, estratos=range(7)):
    tar = [(bloco, e, q, min(LOTE, por_estrato - q * LOTE)) for e in estratos
           for q in range(-(-por_estrato // LOTE))]
    with Pool(K.PROC, initializer=K._inicio) as pool:
        for k, _ in enumerate(pool.imap_unordered(lote, tar), 1):
            if k % max(1, len(tar) // 20) == 0:
                print(f"  bloco {bloco}: {k}/{len(tar)} lotes", flush=True)


def carregar(bloco, por_estrato, estratos=range(7)):
    """{(estrato, versão): matriz} por tipo de saída."""
    abf, sus, cad = {}, {}, {}
    for e in estratos:
        nome = ESTRATOS[e]
        z = [np.load(K.CACHE / f"s1_{bloco}_{nome}_{q}_{min(LOTE, por_estrato - q * LOTE)}.npz")
             for q in range(-(-por_estrato // LOTE))]
        if nome == "cadeia":
            x = np.concatenate([a["cad"] for a in z], axis=1)
            cad = {v: x[CAD_VERS.index(v) if v in CAD_VERS else 0] for v in VERSOES}
            continue
        x = np.concatenate([a["abf"] for a in z], axis=1)
        for v in VERSOES:
            abf[nome, v] = x[ABF_VERS.index(v) if v in ABF_VERS else 0]
        if nome in ("H3", "H4"):
            x = np.concatenate([a["sus"] for a in z], axis=1)
            for v in VERSOES:
                sus[nome, v] = x[SUS_VERS.index(v) if v in SUS_VERS else 0]
    return abf, sus, cad


# ------------------------------------------------------------------ verificações: True = reprova
def _blocos(x, n, m):
    return x[:n * m].reshape(m, n, *x.shape[1:])


def _z(dif, var):
    ep = np.sqrt(var)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(ep > 0, dif / ep, np.where(np.abs(dif) > 1e-9, np.sign(dif) * np.inf, 0.0))


def _simetria(xi, xj, pi, i, j, ci, cj, n, m):
    """z da identidade π_i·m_i(PP_j) = π_j·m_j(PP_i) em cada bateria."""
    a, b = _blocos(xi[:, cj], n, m), _blocos(xj[:, ci], n, m)
    return _z(pi[i] * a.mean(1) - pi[j] * b.mean(1),
              (pi[i] ** 2 * a.var(1, ddof=1) + pi[j] ** 2 * b.var(1, ddof=1)) / n)


def verificar(dados, versao, n, m, quais=tuple(USA)):
    abf, sus, cad = dados
    p = 388
    pi, pis = K.pi_priori(p, 1e-5), K.pi_priori(p, 5e-6)
    H = {h: abf.get((h, versao)) for h in ESTRATOS[:6]}
    out = {}
    if "V1" in quais:
        out["V1"] = np.any([np.abs(_simetria(H["H0"], H[f"H{k}"], pi, 0, k, 0, k, n, m)) > norm.isf(0.0005)
                            for k in (1, 2)], axis=0)
    if "V2" in quais:
        out["V2"] = np.abs(_simetria(H["H3"], H["H4"], pi, 3, 4, 3, 4, n, m)) > norm.isf(0.001)
    if "V3" in quais:
        out["V3"] = np.abs(_simetria(sus["H3", versao], sus["H4", versao], pis, 3, 4, 0, 1, n, m)) > norm.isf(0.001)
    if "V4" in quais:
        x = _blocos(H["H0"], n, m)
        out["V4"] = np.any([_z(x[:, :, k].mean(1) - p * 1e-4, x[:, :, k].var(1, ddof=1) / n) > norm.isf(0.001)
                            for k in (1, 2)], axis=0)
    if "V5" in quais:
        out["V5"] = binom.cdf((_blocos(H["forte"][:, 4], n, m) > 0.5).sum(1), n, 0.5) < 0.002
    if "V6" in quais:
        out["V6"] = binom.cdf(_blocos(cad[versao], n, m).sum(1), n, 0.95) < 0.002
    if "V7" in quais:
        xs = [_blocos(H[f"H{h}"], n, m) for h in range(5)]
        med = sum(pi[h] * xs[h].mean(1) for h in range(5))
        var = sum(pi[h] ** 2 * xs[h].var(1, ddof=1) for h in range(5)) / n
        out["V7"] = np.any(np.abs(_z(med - pi, var)) > norm.isf(0.0002), axis=1)
    return out


def _grava(nome, campos, linhas):
    with open(K.RESULTADOS / nome, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(campos)
        w.writerows([K.fmt(x) for x in r] for r in linhas)


def _linha(x, m):
    lo, hi = K.ic(int(x), m)
    return int(x), m, x / m, lo, hi


def avaliar():
    dados = carregar(4, RESERVA)
    rep = {(n, v): verificar(dados, v, n, m_de(n)) for n in NS for v in VERSOES}
    _grava("s1_deteccao.tsv", ("verificacao", "versao", "n", "reprovou", "baterias", "taxa", "ic_inf", "ic_sup"),
           [(q, v, n, *_linha(rep[n, v][q].sum(), m_de(n))) for q in USA for v in VERSOES for n in NS])
    linhas, boas = [], []
    for n in NS:
        m = m_de(n)
        for tam in range(1, len(USA) + 1):
            for sub in itertools.combinations(USA, tam):
                x = {v: int(np.any([rep[n, v][q] for q in sub], axis=0).sum()) for v in VERSOES}
                ok = all(K.ic(x[v], m)[0] >= 0.95 for v in "abcde") and K.ic(x["certo"], m)[1] <= 0.05
                regioes = n * len({e for q in sub for e in USA[q]})
                linhas.append(("+".join(sub), tam, n, m, regioes, *(x[v] for v in VERSOES), int(ok)))
                if ok:
                    boas.append((tam, n, regioes, [list(USA).index(q) for q in sub], sub))
    _grava("s1_subconjuntos.tsv", ("bateria", "verificacoes", "n", "baterias", "regioes", *VERSOES, "aceita"), linhas)
    esc = min(boas) if boas else None
    res = {"escolhida": None if esc is None else {"verificacoes": list(esc[4]), "n": esc[1], "regioes": esc[2],
                                                  "baterias": m_de(esc[1])}, "aceitas": len(boas)}
    (K.RESULTADOS / "s1_escolha.json").write_text(json.dumps(res, indent=1) + "\n")
    print(json.dumps(res))


def confirmar():
    esc = json.loads((K.RESULTADOS / "s1_escolha.json").read_text())["escolhida"]
    if esc is None:
        print("nenhuma bateria aceita: nada a confirmar")
        return
    n, m, sub = esc["n"], esc["baterias"], esc["verificacoes"]
    est = [ESTRATOS.index(e) for e in ESTRATOS if e in {e for q in sub for e in USA[q]}]
    gerar(5, n * m, est)
    dados = carregar(5, n * m, est)
    linhas = []
    for v in VERSOES:
        r = verificar(dados, v, n, m, sub)
        linhas += [(q, v, n, *_linha(r[q].sum(), m)) for q in sub]
        linhas.append(("+".join(sub), v, n, *_linha(np.any(list(r.values()), axis=0).sum(), m)))
    _grava("s1_confirmacao.tsv", ("verificacao", "versao", "n", "reprovou", "baterias", "taxa", "ic_inf", "ic_sup"),
           linhas)


if __name__ == "__main__":
    {"gerar": lambda: gerar(4, RESERVA), "avaliar": avaliar, "confirmar": confirmar}[sys.argv[1]]()
