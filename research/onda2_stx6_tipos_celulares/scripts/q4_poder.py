"""Q4 do PLANO.md: nos tipos celulares sem conjunto credível de eQTL de STX6, um resultado negativo é ausência de
efeito ou falta de poder? Mesmo desenho da análise C de ../onda2_stx6/nota/c_simulacao_poder.py:
o ajuste do GWAS é o real; o z do eQTL é simulado como z ~ N(λ·R[:, c], R), com o LD do painel de 503 europeus,
c sorteada pela PIP do conjunto credível do GWAS, e n = N_EQTL.
- λ observado (como na análise C): z do eQTL desse tipo celular no líder do GWAS.
- Grade de λ (PÓS-PLANO: o plano não fixou λ; acrescentada para dar o menor efeito detectável): 4, 6, 8, 10,66
  (este último é o z observado em oligodendrócitos).
Poder = fração de réplicas com PP.H4 do coloc.susie >= 0,8 (p12 = 5e-6). Semente fixa.
Uso: python3 -I scripts/q4_poder.py [n_replicas]"""
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np

AQUI = Path(__file__).resolve().parent
sys.path.insert(0, str(AQUI))
import coloc_tipos_celulares as T  # noqa: E402

S, H = T.S, T.H
N_EQTL = 192
SEMENTE = 20261218
NEGATIVOS = ["Astrocytes", "Endothelial_cells", "Excitatory_neurons", "Inhibitory_neurons", "Microglia",
             "OPCs_COPs"]
GRADE = [4.0, 6.0, 8.0, 10.66]


def preparar(tipo):
    ld = T.ler_ld()
    gw = H.indexar_gwas(T.carregar_regiao("1", *T.REGIAO_B37))
    var, _ = H.deduplicar(T.ler(T.DADOS / f"bryois_{tipo}_stx6.tsv"))
    pares, _ = H.casar_com_gwas(var, gw, 0)
    pl = [p for p in pares if (p["pos"], p["ref"], p["alt"]) in ld]
    ch = [(p["pos"], p["ref"], p["alt"]) for p in pl]
    R = S.ld_de_dosagens([ld[k] for k in ch])
    z1 = [p["beta_gwas"] / p["se_gwas"] for p in pl]
    z2 = [p["qtl"]["beta"] / p["qtl"]["se"] for p in pl]
    f1 = S.run_susie(z1, R, T.N_GWAS)
    l, cs = f1["sets"]["cs_index"][0], f1["sets"]["cs"][0]
    pesos = np.array([f1["alpha"][l][j] for j in cs])
    # z observado no líder do GWAS, com todos os pares (o líder pode faltar no painel de LD)
    zl = [p["qtl"]["beta"] / p["qtl"]["se"] for p in pares if p["pos"] == T.LIDER]
    A = np.array(R)
    w, V = np.linalg.eigh((A + A.T) / 2)
    return {"R": R, "A": A, "Lr": V * np.sqrt(np.clip(w, 0, None)), "f1": f1, "cs": cs,
            "pesos": pesos / pesos.sum(), "z_lider": zl[0]}


def tarefa(args):
    tipo, lam_rot, nrep, k = args
    d = preparar(tipo)
    lam = abs(d["z_lider"]) if lam_rot == "obs" else float(lam_rot)
    rng = np.random.default_rng(SEMENTE + 100 * k + (0 if lam_rot == "obs" else int(float(lam_rot) * 10)))
    h = []
    for _ in range(nrep):
        c = int(rng.choice(d["cs"], p=d["pesos"]))
        z = lam * d["A"][:, c] + d["Lr"] @ rng.standard_normal(d["Lr"].shape[1])
        f2 = S.run_susie(z.tolist(), d["R"], N_EQTL)
        cc = S.coloc_susie(d["f1"], f2, 1e-4, 1e-4, 5e-6)
        h.append(max((r["pp"][4] for r in cc), default=0.0))
    x = sum(v >= 0.8 for v in h)
    return tipo, lam_rot, lam, nrep, x / nrep, float(np.median(h))


def main():
    nrep = int(sys.argv[1]) if len(sys.argv) > 1 else 200
    jobs = [(t, lr, nrep, k) for k, t in enumerate(NEGATIVOS) for lr in ["obs"] + [str(g) for g in GRADE]]
    with Pool(4) as pool:
        res = pool.map(tarefa, jobs)
    out = ["tipo\tlambda\tlambda_valor\treplicas\tpoder(H4susie>=0.8)\tmediana_H4susie"]
    out += [f"{t}\t{lr}\t{lv:.2f}\t{n}\t{p:.3f}\t{m:.3f}" for t, lr, lv, n, p, m in res]
    (AQUI.parent / "q4_poder.tsv").write_text("\n".join(out) + "\n")
    print("\n".join(out))


if __name__ == "__main__":
    main()
