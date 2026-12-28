"""Plano G (PLANO_G.md): as análises A–E e o release 8 com a segunda sonda de STX6 do HT-12, ILMN_1777915.

Reaproveita os scripts de cada análise sem mudar regra nem semente; só troca os arquivos de entrada (../dados_sonda2/) e a
pasta de saída (sonda2/resultados/, com os mesmos nomes de arquivo). Partes: G1 grade, G2 condicional, G3 poder (S1),
G4 interação, G5 teste pós-hoc do RELATORIO §5c, G6 posição e variantes da sonda (precisa de rede), G7 release 8.
Uso: python3 g_segunda_sonda.py G1 G2 G3 G4 G5 G6 G7"""
import contextlib
import io
import sys
from pathlib import Path

import comum as K

AQUI = Path(__file__).resolve().parent
SONDA2 = "ILMN_1777915"
DADOS2 = AQUI.parent / "dados_sonda2"
SAIDA = AQUI / "sonda2" / "resultados"
FAIRFAX = ("QTD000081", "QTD000083", "QTD000082", "QTD000084")
R8 = FAIRFAX + ("QTD000069", "QTD000752", "QTD000756", "QTD000755")


def preparar():
    SAIDA.mkdir(parents=True, exist_ok=True)
    K.DIRS = [DADOS2]
    K.CONJ = {q: K.CONJ[q] for q in FAIRFAX}
    K.AQUI = AQUI / "sonda2"


def g1():
    import a_grade_sensibilidade as A
    sys.argv = ["a"]
    A.main()


def g2():
    import b_condicional as B
    B.ALVOS = list(FAIRFAX)
    B.main()


def g3():
    import c_simulacao_poder as C
    C.ALVOS = ["QTD000083", "QTD000082"]  # mesma ordem do plano original: as sementes por conjunto não mudam
    sys.argv = ["c", "200", "S1"]
    C.main()


def g4():
    import d_interacao as D
    D.CONTRASTES = [c for c in D.CONTRASTES if c[0] in FAIRFAX]
    D.main()


def g5():
    sys.path.insert(0, str(AQUI.parent / "scripts"))
    import condicional_fairfax as F
    F.CONJ = {q: v for q, v in F.CONJ.items() if q in FAIRFAX}
    sys.argv = ["f", str(DADOS2)]
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        F.main()
    (SAIDA / "condicional_5c.tsv").write_text(buf.getvalue(), encoding="utf-8")
    print(buf.getvalue())


def g6():
    import e_sonda as E
    E.SONDA, E.CACHE, E.SAIDA = SONDA2, AQUI / "dados_sonda" / "sonda2", SAIDA / "e_sonda.tsv"
    E.CACHE.mkdir(parents=True, exist_ok=True)
    E.main()


def g7():
    sys.path.insert(0, str(K.RAIZ / "research" / "onda3_stx6_r8" / "scripts"))
    import analise as R
    cab = ("dataset\testudo\tcondicao\tn\tn_var\tz_risco\tb_risco_SD\tep_risco_SD\tfonte_risco\ttopo_eQTL_b37\tz_topo\t"
           "CS_eQTL(topo,tam,contem_lider)\tcoloc_susie(H3,H4,hit_eQTL)\tabf_H3\tabf_H4\tlambda_LD\t"
           "correlacao_z_entre_sondas")
    linhas = [cab]
    orig, prov = R.DADOS, R.proveniencia()  # n, estudo e condição são os mesmos nas duas sondas
    R.proveniencia = lambda: prov
    for q in R8:
        sonda1 = {k: v["beta"] / v["se"] for k, v in R.variantes(q).items()}
        R.DADOS = DADOS2
        d = R.linha_painel(q)
        sonda2 = {k: v["beta"] / v["se"] for k, v in R.variantes(q).items()}
        R.DADOS = orig
        ks = sorted(set(sonda1) & set(sonda2))
        rho = float(R.np.corrcoef([sonda1[k] for k in ks], [sonda2[k] for k in ks])[0, 1])
        x = d["risco"]
        linhas.append("\t".join([q, d["estudo"], d["condicao"], str(d["n"]), str(d["n_var"]), f"{x['z']:.3f}",
                                 f"{x['b']:.3f}", f"{x['ep']:.3f}", x["fonte"], str(d["topo"][0]), f"{d['topo'][1]:.3f}",
                                 R.txt_cs(d), R.txt_pares(d), f"{d['abf_h3']:.3f}", f"{d['abf_h4']:.3f}",
                                 f"{d['lambda']:.3f}", f"{rho:.3f}"]))
        print(linhas[-1], flush=True)
    (SAIDA / "r8_painel.tsv").write_text("\n".join(linhas) + "\n", encoding="utf-8")


if __name__ == "__main__":
    pedidas = sys.argv[1:] or ["G1", "G2", "G3", "G4", "G5", "G6", "G7"]
    preparar()
    for g in pedidas:
        print(f"== {g}", flush=True)
        globals()[g.lower()]()
