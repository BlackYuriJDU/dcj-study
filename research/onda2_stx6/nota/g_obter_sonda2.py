"""Plano G: baixa os eQTL de STX6 medidos pela segunda sonda do HT-12 (ILMN_1777915) e grava em ../dados_sonda2/.

r7: os quatro conjuntos do Fairfax, da mesma pasta `sumstats/`, com a janela e o formato de `../scripts/obter_eqtl_mieloide.py`
(precisa de pysam). r8: Fairfax, CEDAR e Kim-Hellmuth, com o leitor de `research/onda3_stx6_r8/scripts` (precisa de pyarrow).
Os testes não usam a rede. Uso: python3 g_obter_sonda2.py r7|r8"""
import datetime
import hashlib
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

AQUI = Path(__file__).resolve().parent
RAIZ = AQUI.parents[2]
DADOS = AQUI.parent / "dados_sonda2"
SONDA2, GENE = "ILMN_1777915", "ENSG00000135823"
JANELA = ("1", 180_930_000, 181_132_000)
R7 = "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats"
FAIRFAX = ("QTD000081", "QTD000082", "QTD000083", "QTD000084")
OUTROS_R8 = ("QTD000069", "QTD000752", "QTD000756", "QTD000755")


def baixar_r7(q):
    import pysam
    url = f"{R7}/QTS000010/{q}/{q}.all.tsv.gz"
    for tent in range(1, 6):
        try:
            v = [x.split("\t") for x in pysam.TabixFile(url).fetch(*JANELA)]
            break
        except (OSError, ValueError):
            if tent == 5:
                raise
            time.sleep(3 * tent)
    out = ["\t".join(map(str, (int(f[2]), f[3], f[4], f[18], float(f[8]), float(f[9]), float(f[10]), float(f[7]))))
           for f in v if f[0] == SONDA2 and f[16] == GENE]
    return q, "\n".join(out), url


def baixar_r8(q):
    sys.path.insert(0, str(RAIZ / "research" / "onda3_stx6_r8" / "scripts"))
    import obter_r8 as O
    linhas, info = O.P.ler_janela(O.CONJ[q][0], q, *JANELA)
    sel = sorted((r["position"], r["ref"], r["alt"], str(r["rsid"]).strip(), r["pvalue"], r["beta"], r["se"], r["maf"])
                 for r in linhas if r["molecular_trait_id"] == SONDA2)
    return q, "\n".join("\t".join(map(str, s)) for s in sel), info["url"]


def main():
    modo = sys.argv[1]
    f, qs, pre = {"r7": (baixar_r7, FAIRFAX, "eqtl"), "r8": (baixar_r8, FAIRFAX + OUTROS_R8, "r8")}[modo]
    DADOS.mkdir(exist_ok=True)
    prov = ["dataset\tsonda\tarquivo\tlinhas\tsha256\turl\tbaixado_em"]
    with ThreadPoolExecutor(4) as ex:
        for q, txt, url in ex.map(f, qs):
            arq = DADOS / f"{pre}_{q}_stx6.tsv"
            arq.write_text(txt, encoding="utf-8")
            prov.append(f"{q}\t{SONDA2}\t{arq.name}\t{len(txt.splitlines())}\t{hashlib.sha256(txt.encode()).hexdigest()}\t"
                        f"{url}\t{datetime.date.today().isoformat()}")
            print(prov[-1], flush=True)
    (DADOS / f"proveniencia_{modo}.tsv").write_text("\n".join(prov) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
