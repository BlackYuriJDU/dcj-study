"""Oráculo em R da fase 2 (ADENDOS.md): 3 primeiras repetições de cada célula de S3 (4 matrizes) e de S4 (4 conjuntos de n).
Uso: python oraculo_fase2.py exportar; Rscript oraculo_fase2.R <pasta>; python oraculo_fase2.py conferir"""
import csv
import sys

import sim_comum as K  # antes do NumPy: fixa o BLAS em 1 thread
import numpy as np

import s3_painel as P
import s4_n as Q

PASTA = K.CACHE / "oraculo_fase2"
N_REP, TOL = 3, 1e-6
CASOS_S3 = [("s3", *c, i, k) for c in P.CELULAS for i in range(N_REP) for k in range(4)]
CASOS_S4 = [("s4", *c, i, v) for c in Q.CELULAS for i in range(N_REP) for v in Q.SUSIE]


def exportar():
    PASTA.mkdir(parents=True, exist_ok=True)
    reg = K.regiao()
    np.savetxt(PASTA / "maf.txt", np.minimum(reg.f, 1 - reg.f), fmt="%.17g")
    reg.R.astype("<f8").tofile(PASTA / "R_0.bin")
    with open(PASTA / "casos.tsv", "w", encoding="utf-8") as fh:
        fh.write("caso\tz\tR\tn1\tn2\tabf\n")
        for caso in CASOS_S3 + CASOS_S4:
            bloco, *t, k = caso
            zs = "_".join(map(str, (bloco, *t)))
            _, _, z1, z2 = (P if bloco == "s3" else Q).dados(*t)
            np.concatenate([z1, z2]).astype("<f8").tofile(PASTA / f"z_{zs}.bin")
            R, n1, n2 = "R_0", K.N_GWAS, P.N2
            if bloco == "s3" and k:
                R = f"R_{zs}_{k}"
                P.matriz(*t, k).astype("<f8").tofile(PASTA / f"{R}.bin")
            if bloco == "s4":
                n1, n2 = Q.SUSIE[k]
            fh.write(f"{zs}_{k}\tz_{zs}\t{R}\t{n1}\t{n2}\t{int(bloco == 's4' and k == 'certo')}\n")
    with open(PASTA / "abf.tsv", "w", encoding="utf-8") as fh:
        fh.write("variante\tn1\tphi\tn2\n")
        fh.writelines(f"{v}\t{a:.17g}\t{b:.17g}\t{c}\n" for v, (a, b, c) in Q.ABF.items())
    print(PASTA)


def _dif(r, meu):
    """Maior |Δ| entre PP.H3 e PP.H4; 0 se os dois lados ficaram sem par de conjuntos."""
    a, b = [r["h3"], r["h4"]], list(meu)
    if a[1] == "NA" or b[1] == "":
        return 0.0 if (a[1] == "NA") == (b[1] == "") else float("nan")
    return max(abs(float(x) - float(y)) for x, y in zip(a, b))


def conferir():
    s3 = {(*(r[c] for c in P.CHAVE), r["painel"]): r for r in K.ler_tsv(K.RESULTADOS / "s3_painel.tsv")}
    s4 = {tuple(r[c] for c in Q.CHAVE): r for r in K.ler_tsv(K.RESULTADOS / "s4_n.tsv")}
    R = {(r["caso"], r["metodo"]): r for r in K.ler_tsv(PASTA / "saida_R.tsv")}
    saida, esperado = [], set()
    for caso in CASOS_S3 + CASOS_S4:
        bloco, *t, k = caso
        t, nome = tuple(map(str, t)), "_".join(map(str, caso))
        if bloco == "s3":
            m = s3[(*t, str(P.PAINEIS[k]))]
            meu, falha, cs = (m["susie_h3"], m["susie_h4"]), bool(m["falha1"] or m["falha2"]), (m["n_cs1"], m["n_cs2"])
        else:
            m = s4[t]
            meu, falha = (m[f"susie_{k}_h3"], m[f"susie_{k}_h4"]), m[f"susie_{k}_cs1"] == ""
            cs = (m[f"susie_{k}_cs1"], m[f"susie_{k}_cs2"])
        r = R[nome, "susie"]
        esperado.add((nome, "susie"))
        d = 0.0 if falha and r["falha"] == "1" else _dif(r, meu)
        ok = d <= TOL and (falha == (r["falha"] == "1")) and (falha or cs == (r["n_cs1"], r["n_cs2"]))
        saida.append((nome, "susie", K.fmt(d), r["falha"], int(falha), r["maior_cs"], int(ok)))
        if bloco == "s4" and k == "certo":
            for v in Q.ABF:
                esperado.add((nome, f"abf_{v}"))
                d = _dif(R[nome, f"abf_{v}"], (m[f"abf_{v}_h3"], m[f"abf_{v}_h4"]))
                saida.append((nome, f"abf_{v}", K.fmt(d), 0, 0, "", int(d <= TOL)))
    if set(R) != esperado:
        raise SystemExit("saída do R com casos a mais ou a menos")
    with open(K.RESULTADOS / "oraculo_r_fase2.tsv", "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(("caso", "metodo", "delta", "falha_r", "falha_python", "maior_cs_r", "confere"))
        w.writerows(saida)
    print(f"{sum(s[-1] for s in saida)} de {len(saida)} conferem (tolerância {TOL:g})")


if __name__ == "__main__":
    {"exportar": exportar, "conferir": conferir}[sys.argv[1]]()
