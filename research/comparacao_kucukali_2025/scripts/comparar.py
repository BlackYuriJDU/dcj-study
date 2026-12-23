"""Compara o fine-mapping e a colocalização do repositório com os números publicados em Küçükali 2025 (../dados/artigo.tsv).

Fine-mapping daqui: ABF de Wakefield (W = 0,04), um sinal por locus, sem LD. O do artigo: FINEMAP. Uso: python3 -I comparar.py
(segundos; precisa do GWAS: make dados-gwas)."""
import csv
import math
import sys
from pathlib import Path

AQUI = Path(__file__).resolve().parent
RAIZ = AQUI.parents[2]
sys.path[:0] = [str(RAIZ / "pipeline" / "lib"), str(RAIZ / "pipeline" / "scripts")]
import coloc_abf as C  # noqa: E402
import fontes_qtl as F  # noqa: E402
import harmoniza as H  # noqa: E402
from gwas_fonte import carregar_regiao  # noqa: E402

REGIOES = {"STX6": ("1", 180_900_000, 181_000_000), "GAL3ST1": ("22", 30_900_000, 31_000_000), "PRNP": ("20", 4_600_000, 4_700_000)}
RS = {"rs2267158": 30_950_360, "rs2267161": 30_953_295}


def finemap(variantes):
    """[(posterior, posição)] em ordem decrescente e o tamanho do conjunto credível de 95%."""
    l = [C.log_abf(v["beta"], v["se"], 0.04) for v in variantes]
    total = C.logsum(l)
    pp = sorted(((math.exp(x - total), v["pos"]) for x, v in zip(l, variantes)), reverse=True)
    soma = n = 0
    while soma < 0.95:
        soma += pp[n][0]
        n += 1
    return pp, n


def h4_bulk(dataset):
    reg = next(r for r in F.datasets("ge") if r["dataset_id"] == dataset)
    var, _ = H.deduplicar(F.ler_eqtl(reg))
    pares, _ = H.casar_com_gwas(var, H.indexar_gwas(carregar_regiao("1", *F.REGIAO_B37)), F.OFFSET_B38_B37)
    return C.coloc([(p["beta_gwas"], p["se_gwas"]) for p in pares], [(p["qtl"]["beta"], p["qtl"]["se"]) for p in pares])["pp"][4]


def main():
    nosso = {}
    for locus, reg in REGIOES.items():
        v = carregar_regiao(*reg)
        pp, n = finemap(v)
        # p do teste de Wald: o mesmo do arquivo (β e EP o reproduzem; ver relatorio_conferencia_n_qtl_gwas.md)
        nosso[f"{locus}: SNPs com p ≤ 5e-8"] = sum(math.erfc(abs(x["beta"] / x["se"]) / math.sqrt(2)) <= 5e-8 for x in v)
        nosso[f"{locus}: tamanho do conjunto credível de 95%"] = n
        nosso[f"{locus}: maior probabilidade posterior (%)"] = 100 * pp[0][0]
        nosso[f"{locus}: menor probabilidade no conjunto (%)"] = 100 * pp[n - 1][0]
        for rs, pos in RS.items():
            nosso.setdefault(f"{locus}: probabilidade de {rs} (%)", 100 * sum(p for p, q in pp if q == pos))
    with open(RAIZ / "research/onda2_stx6_tipos_celulares/resultado_n192.tsv", encoding="utf-8", newline="") as f:
        olig = next(r for r in csv.DictReader(f, delimiter="\t") if (r["gene"], r["tipo"]) == ("stx6", "Oligodendrocytes"))
    nosso["STX6 × oligodendrócito (Bryois): PP.H4 (%)"] = 100 * float(olig["PP.H4_ABF"])
    nosso["STX6 × ROSMAP DLPFC: PP.H4 (%)"] = 100 * h4_bulk("QTD000434")
    nosso["STX6 × GTEx córtex frontal: PP.H4 (%)"] = 100 * h4_bulk("QTD000176")
    with open(AQUI.parent / "dados" / "artigo.tsv", encoding="utf-8", newline="") as f:
        art = list(csv.DictReader(f, delimiter="\t"))
    with open(AQUI.parent / "resultados" / "comparacao.tsv", "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["item", "artigo", "repositorio", "bate"])
        for r in art:
            c, x = int(r["casas"]), nosso[r["item"]]
            a, b = float(r["valor_min"]), float(r["valor_max"])
            folga = 0.1 if c else 0                      # uma unidade na última casa publicada
            linha = [r["item"], f"{a:.{c}f}" if a == b else f"{a:.{c}f} a {b:.{c}f}", f"{x:.{c}f}",
                     "sim" if a - folga - 1e-9 <= round(x, c) <= b + folga + 1e-9 else "não"]
            w.writerow(linha)
            print(*linha, sep="\t")


if __name__ == "__main__":
    main()
