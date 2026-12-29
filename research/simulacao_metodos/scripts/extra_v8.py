"""Extra descritivo (ADENDOS.md, 29/12/2026): V8, calibração em desenho equilibrado, proposta pela conferência cega.

Uso: python extra_v8.py   Escreve resultados/extra_v8.tsv. Para testar com menos regiões: SIM_FUMACA=<pasta> … extra_v8.py 500."""
import csv
import sys
from multiprocessing import Pool

import sim_comum as K  # antes do NumPy: fixa o BLAS em 1 thread
import numpy as np
from scipy.stats import norm
import mutantes as M

VERSOES = ("certo_abf", "certo_susie", "a", "b", "c", "d", "e")
P12 = {v: 5e-6 if v in ("certo_susie", "d", "e") else 1e-5 for v in VERSOES}     # declarado
NS = (100, 200, 400, 500, 800, 1000, 1600)
N2, LOTE, BLOCO = 4_000, 1_000, 20
LIMIAR = norm.isf(0.01 / 2 / 5)


def equilibrar(pp, p12, p=388):
    x = pp * (0.2 / K.pi_priori(p, p12))
    return x / x.sum(axis=-1, keepdims=True)


def regiao(q):
    """(hipótese, PP.H0–H4 equilibrado em cada versão) da região q."""
    reg, rng = K.regiao(), K.rng_de(BLOCO, q)
    h = int(rng.integers(5))
    _, _, z1, z2 = reg.prior(rng, h, N2)
    t1, t2 = reg.tracos(z1, z2, N2)
    pp = {"certo_abf": M.pp_abf(K.C, t1, t2), **{v: M.pp_abf(M.ABF_MUT[v], t1, t2) for v in "abc"}}
    e1, e2 = reg.ep1, reg.ep2[N2]
    for v, (idx, a, b) in zip(("certo_susie", "e"), M.cadeia(reg, rng, z1, z2, N2)):
        l1 = K.lbf([(z * e1[i], e1[i]) for i, z in zip(idx, a)], K.W1)
        l2 = K.lbf([(z * e2[i], e2[i]) for i, z in zip(idx, b)], K.W2)
        pp[v] = M.pp_susie_um_efeito(l1, l2)
        if v == "certo_susie":
            pp["d"] = M.pp_susie_um_efeito(l1, l2, M.SUSIE_D)
    return h, np.array([equilibrar(np.asarray(pp[v]), P12[v]) for v in VERSOES])


def lote(limites):
    r = [regiao(i) for i in range(*limites)]
    return np.array([x[0] for x in r]), np.stack([x[1] for x in r], axis=1)


def reprova(h, pp, n, m):
    """Uma resposta por bateria de n regiões. pp: (regiões, 5)."""
    dif = (np.eye(5)[h] - pp)[:n * m].reshape(m, n, 5).sum(1)
    var = (pp * (1 - pp))[:n * m].reshape(m, n, 5).sum(1)
    return (np.abs(dif) > LIMIAR * np.sqrt(var) + 1e-12).any(axis=1)


def tabela(h, pp):
    out = []
    for n in NS:
        m = min(400, len(h) // n)
        for k, v in enumerate(VERSOES if m else ()):
            x = int(reprova(h, pp[k], n, m).sum())
            lo, hi = K.ic(x, m)
            ok = hi <= 0.05 if v.startswith("certo") else lo >= 0.95
            out.append({"n": n, "versao": v, "baterias": m, "reprovou": x, "taxa": f"{x / m:.4f}", "ic_inf": f"{lo:.4f}",
                        "ic_sup": f"{hi:.4f}", "cumpre": "sim" if ok else "não"})
    return out


if __name__ == "__main__":
    total = K.pedido(sys.argv[1] if len(sys.argv) > 1 else None, 160_000)
    if total < NS[0]:
        sys.exit(f"peça pelo menos {NS[0]} regiões")
    with Pool(K.PROC, initializer=K._inicio) as pool:
        r = pool.map(lote, [(i, min(i + LOTE, total)) for i in range(0, total, LOTE)], chunksize=1)
    linhas = tabela(np.concatenate([x[0] for x in r]), np.concatenate([x[1] for x in r], axis=1))
    destino = K.RESULTADOS / "extra_v8.tsv"
    destino.parent.mkdir(parents=True, exist_ok=True)
    with destino.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, linhas[0], delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(linhas)
