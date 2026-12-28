"""Plano G, parte G1: refaz a grade da segunda sonda com susieR/coloc em R (g_confere_R.R) e compara com sonda2/resultados/a_grade.tsv.

Confere os dois conjuntos de que o manuscrito trata (Fairfax LPS 2 h e IFNγ 24 h). Precisa de Rscript com coloc 5.2.3 e susieR 0.14.2.
Saída: sonda2/resultados/confere_R.tsv. Uso: python3 g_confere_R.py"""
import csv
import subprocess
import tempfile
from pathlib import Path

import comum as K
import g_segunda_sonda as G

CONJ = ("QTD000083", "QTD000082")


def exportar(q, pasta):
    d = K.carregar(q)
    with open(pasta / f"{q}_z.csv", "w", newline="") as f:
        csv.writer(f).writerows([["pos", "z1", "z2"]] + [[k[0], repr(a), repr(b)] for k, a, b in zip(d["chaves"], d["z1"], d["z2"])])
    with open(pasta / f"{q}_R.csv", "w", newline="") as f:
        csv.writer(f).writerows([[repr(float(x)) for x in linha] for linha in d["R"]])
    return f"{q}:{d['n']}"


def main():
    G.preparar()
    with tempfile.TemporaryDirectory() as t:
        t = Path(t)
        procs = [subprocess.Popen(["Rscript", str(G.AQUI / "g_confere_R.R"), str(t), str(t / f"{q}.tsv"), exportar(q, t)])
                 for q in CONJ]
        assert all(p.wait() == 0 for p in procs), "o R falhou"
        txt = [(t / f"{q}.tsv").read_text().splitlines() for q in CONJ]
    versao, r_linhas = txt[0][0].strip(), list(csv.DictReader(txt[0][1:] + txt[1][2:], delimiter="\t"))
    with open(G.SAIDA / "a_grade.tsv", encoding="utf-8") as f:
        py = {(x["conjunto"].split()[0], int(x["L"]), float(x["cobertura"]), float(x["pureza_min"]), float(x["p12"])): x
              for x in csv.DictReader(f, delimiter="\t")}
    out = [versao, "conjunto\tL\tcobertura\tpureza_min\tp12\tn_CS_eQTL_R\tn_CS_eQTL_py\tPP.H4_R\tPP.H4_py"]
    for r in r_linhas:
        k = (r["conjunto"], int(r["L"]), float(r["cobertura"]), float(r["pureza_min"]), float(r["p12"]))
        h = "—" if r["H4_R"] == "NA" else f"{float(r['H4_R']):.3f}"
        out.append("\t".join([k[0], str(k[1]), str(k[2]), str(k[3]), f"{k[4]:g}", r["n_CS_eQTL"], py[k]["n_CS_eQTL"], h, py[k]["PP.H4"]]))
    (G.SAIDA / "confere_R.tsv").write_text("\n".join(out) + "\n", encoding="utf-8")
    dif = [abs(float(a) - float(b)) for a, b in (x.split("\t")[7:] for x in out[2:]) if a != "—" and b != "—"]
    print(f"{versao}: {len(out) - 2} configurações; maior diferença de PP.H4 {max(dif):.3f}; "
          f"sem conjunto credível em lugares diferentes: {sum((x.split(chr(9))[7] == '—') != (x.split(chr(9))[8] == '—') for x in out[2:])}")


if __name__ == "__main__":
    main()
