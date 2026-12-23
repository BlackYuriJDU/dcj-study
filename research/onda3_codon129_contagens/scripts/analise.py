"""Códon 129 com contagens publicadas (Bishop 2009) no teto de prevenção e nos dois alvos do modelo sombra (PLANO.md).

Uso: python3 -I analise.py. Não precisa do GWAS: os betas de STX6 e GAL3ST1 vêm de ../teto_prevencao/resultados/teto.json.
Saída: resultados/{razoes,teto,sombra}.tsv. Cerca de 10 s."""
import csv
import importlib.util
import json
from pathlib import Path

import numpy as np

AQUI = Path(__file__).resolve().parents[1]
PESQ = AQUI.parent
spec = importlib.util.spec_from_file_location("teto", PESQ / "teto_prevencao/scripts/teto_genetico.py")
teto = importlib.util.module_from_spec(spec)
spec.loader.exec_module(teto)
NCA, NCO = 4110, 13569
SORTEIOS, SEMENTE = 5000, 129


def contagens():
    with open(AQUI / "dados/bishop2009_tabela2.tsv", encoding="utf-8", newline="") as f:
        d = {r["grupo"]: np.array([int(r[k]) for k in ("MM", "MV", "VV")], float) for r in csv.DictReader(f, delimiter="\t")}
    ca, uk, esc = d["sCJD Reino Unido"], d["controles UK DNA"], d["doadores escoceses"]
    return ca, {"controles somados": uk + esc, "só UK DNA": uk, "só doadores escoceses": esc}


def razao(ca, co, i):
    """Razão de chances do genótipo i contra MV, com IC 95% de Woolf."""
    lo = np.log(ca[i] * co[1] / (ca[1] * co[i]))
    ep = np.sqrt(1 / ca[i] + 1 / ca[1] + 1 / co[i] + 1 / co[1])
    return np.exp(lo), np.exp(lo - 1.959964 * ep), np.exp(lo + 1.959964 * ep)


def topo1(rMM, rVV, freq, add, inc):
    fr, rr = teto.grupos(add, {"rMM_vs_MV": rMM, "rVV_vs_MV": rVV, "freq_129_MM_MV_VV": list(freq)})
    t = teto.topo(fr, rr, 0.01)["rr_medio"]
    return t, teto.ensaio(t, inc)["n_participantes"], teto.auc(fr, rr, 1 / 7000)


def z_dif(a, b, na, nb):
    f = (na * a + nb * b) / (na + nb)
    return (a - b) / np.sqrt(f * (1 - f) * (1 / na + 1 / nb))


def alvos_sombra(rMM, rVV, freq):
    """z aditivo (alelo Val) e |z| do heterozigoto que o GWAS veria; fórmulas de ../onda2_prnp/scripts/sombra_129.py."""
    pg = np.asarray(freq, float)
    pc = pg * np.array([rMM, 1.0, rVV])
    pc = pc / pc.sum()
    val = lambda p: p[2] + p[1] / 2  # noqa: E731
    return z_dif(val(pc), val(pg), 2 * NCA, 2 * NCO), -z_dif(pc[1], pg[1], NCA, NCO)


def grava(nome, cab, linhas):
    with open(AQUI / "resultados" / nome, "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(cab)
        w.writerows([[f"{x:.6g}" if isinstance(x, float) else x for x in l] for l in linhas])
    print("==", nome, *("\t".join(map(str, l)) for l in linhas), sep="\n")


def main():
    ca, ctl = contagens()
    J = json.load(open(PESQ / "teto_prevencao/resultados/teto.json", encoding="utf-8"))
    S = json.load(open(PESQ / "onda2_prnp/dados/sombra_resumo.json", encoding="utf-8"))
    add = [(J["loci_gwas"][k]["beta"], J["loci_gwas"][k]["eaf"]) for k in ("STX6", "GAL3ST1")]
    inc = J["incidencia_65_esporadica"]
    linhas = []
    for nome, co in ctl.items():
        for i, g, mod in ((0, "MM", S["rMM_vs_MV"]), (2, "VV", S["rVV_vs_MV"])):
            o, a, b = map(float, razao(ca, co, i))
            linhas.append([nome, f"{g} contra MV", o, a, b, mod, "sim" if a <= mod <= b else "não"])
    grava("razoes.tsv", ["controles", "contraste", "OR", "IC95_inf", "IC95_sup", "modelo_sombra", "modelo_no_IC"], linhas)
    lt, ls = [["modelo sombra (publicado)", *map(float, topo1(S["rMM_vs_MV"], S["rVV_vs_MV"], S["freq_129_MM_MV_VV"], add, inc)), *["NA"] * 4]], []
    for nome, co in ctl.items():
        rng = np.random.default_rng(SEMENTE)
        pca, pco = rng.dirichlet(ca + 0.5, SORTEIOS), rng.dirichlet(co + 0.5, SORTEIOS)
        r = (pca / pco) / (pca[:, 1:2] / pco[:, 1:2])
        T = np.array([topo1(x[0], x[2], p, add, inc)[:2] for x, p in zip(r, pco)])
        Z = np.array([alvos_sombra(x[0], x[2], p) for x, p in zip(r, pco)])
        q = lambda v: [float(np.quantile(v, k)) for k in (0.025, 0.975)]  # noqa: E731
        o = [float(razao(ca, co, i)[0]) for i in (0, 2)]
        f = co / co.sum()
        lt.append([nome, *map(float, topo1(*o, f, add, inc)), *q(T[:, 0]), *q(T[:, 1])])
        for rot, k, obs in (("z aditivo do rs1799990 (Val)", 0, S["z129_obs"]), ("|z| do modelo heterozigoto", 1, S["z_het_alvo"])):
            a, b = q(Z[:, k])
            ls.append([nome, rot, float(alvos_sombra(*o, f)[k]), a, b, float(obs), "sim" if a <= obs <= b else "não"])
    grava("teto.tsv", ["codon129", "RR_topo1", "participantes", "AUC", "RR_inf", "RR_sup", "part_inf", "part_sup"], lt)
    grava("sombra.tsv", ["controles", "alvo", "previsto", "IC95_inf", "IC95_sup", "observado_no_GWAS", "dentro"], ls)


if __name__ == "__main__":
    main()
