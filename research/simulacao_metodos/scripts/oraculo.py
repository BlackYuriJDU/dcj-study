"""Oráculo em R (PLANO.md): exporta as 5 primeiras regiões de cada célula do bloco B e confere a saída do R.
Uso: python oraculo.py exportar; Rscript oraculo.R <pasta>; python oraculo.py conferir"""
import csv
import gzip
import sys

import sim_comum as K
import s2_susie as B

PASTA = K.CACHE / "oraculo"
N_REP = 5
TOL = 1e-6


def exportar():
    PASTA.mkdir(parents=True, exist_ok=True)
    reg = K.regiao()
    with gzip.open(PASTA / "R.tsv.gz", "wt") as fh:
        for linha in reg.R:
            fh.write("\t".join(f"{x:.17g}" for x in linha) + "\n")
    with gzip.open(PASTA / "regioes.tsv.gz", "wt") as fh:
        fh.write("hip\tfaixa\tcfg\trep\tn2\tvar\tz1\tep1\tz2\tep2\n")
        for cel in B.CELULAS:
            for rep in range(N_REP):
                _, _, z1, z2, n2 = B.dados(*cel, rep)
                for i in range(reg.p):
                    fh.write("\t".join(map(str, (*cel, rep, n2, i))) + "".join(
                        f"\t{x:.17g}" for x in (z1[i], reg.ep1[i], z2[i], reg.ep2[n2][i])) + "\n")
    print(PASTA)


def conferir():
    meu = {tuple(r[c] for c in B.CHAVE): r for r in K.ler_tsv(K.RESULTADOS / "s2_susie.tsv")}
    saida, r_ = [], K.ler_tsv(PASTA / "saida_R.tsv")
    chaves = [tuple(r[c] for c in B.CHAVE) for r in r_]
    if sorted(chaves) != sorted(tuple(map(str, (*c, rep))) for c in B.CELULAS for rep in range(N_REP)):
        raise SystemExit(f"saída do R incompleta ou repetida: {len(chaves)} linhas, {len(set(chaves))} regiões")
    for r in r_:
        m = meu[tuple(r[c] for c in B.CHAVE)]
        d_abf = max(abs(float(r[f"abf_h{h}"]) - float(m[f"abf_h{h}_1e5"])) for h in (3, 4))
        vazio = r["susie_h4"] in ("NA", "") and m["susie_h4_5e6"] == ""
        d_sus = 0.0 if vazio else float("nan")
        if not vazio and "NA" not in (r["susie_h4"], m["susie_h4_5e6"] or "NA"):
            d_sus = max(abs(float(r[f"susie_h{h}"]) - float(m[f"susie_h{h}_5e6"])) for h in (3, 4))
        cs = (r["n_cs1"], r["n_cs2"]) == (m["n_cs1"], m["n_cs2"])
        saida.append([*(r[c] for c in B.CHAVE), K.fmt(d_abf), K.fmt(d_sus), int(cs), r["maior_cs"],
                      int(d_abf <= TOL and d_sus <= TOL and cs)])
    with open(K.RESULTADOS / "oraculo_r.tsv", "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow([*B.CHAVE, "delta_abf", "delta_susie", "mesmos_cs", "maior_cs_r", "confere"])
        w.writerows(saida)
    print(f"{sum(s[-1] for s in saida)} de {len(saida)} regiões conferem (tolerância {TOL:g})")


if __name__ == "__main__":
    {"exportar": exportar, "conferir": conferir}[sys.argv[1]]()
