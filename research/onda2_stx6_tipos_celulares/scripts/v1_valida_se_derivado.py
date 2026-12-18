"""V1 do PLANO.md (§2): o erro padrão derivado de p e beta (se = |beta| / |z|, z de p bicaudal)
reproduz o se publicado? Testado em conjuntos do eQTL Catalogue que publicam se, na mesma janela de STX6.
Critério fixado no plano: erro relativo mediano <= 5% e máximo <= 20% entre variantes com p > 1e-10.
Uso: python3 -I scripts/v1_valida_se_derivado.py"""
import sys
from pathlib import Path
from statistics import NormalDist, median

RAIZ = Path(__file__).resolve().parents[3]
DATA = RAIZ / "pipeline" / "data"
N = NormalDist()
CONJ = {"QTD000051": "BrainSeq DLPFC", "QTD000075": "CommonMind DLPFC", "QTD000434": "ROSMAP DLPFC"}


def erros(caminho):
    out, excl = [], 0
    for linha in caminho.read_text().splitlines():
        f = linha.split("\t")
        p, beta, se = float(f[4]), float(f[5]), float(f[6])
        if not p > 1e-10 or beta == 0 or p >= 1:
            excl += 1
            continue
        z = N.inv_cdf(1 - p / 2)
        out.append(abs(abs(beta) / z - se) / se)
    return sorted(out), excl


def main():
    ok = True
    print("conjunto\tvariantes_usadas\texcluidas\terro_mediano\terro_maximo\tpassa")
    for q, rot in CONJ.items():
        e, excl = erros(DATA / f"eqtl_{q}_stx6.tsv")
        passa = median(e) <= 0.05 and e[-1] <= 0.20
        ok &= passa
        print(f"{q} {rot}\t{len(e)}\t{excl}\t{median(e):.4f}\t{e[-1]:.4f}\t{'sim' if passa else 'não'}")
    print("V1:", "PASSA" if ok else "FALHA")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
