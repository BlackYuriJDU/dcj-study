"""Baixa do r8 (parquet, GTEx v10) a janela de PRNP do PLANO.md: todos os genes no cerebelo e no hemisfério, e os traços
de PRNP em exon, transcrito, txrevise e leafcutter (arquivos .cc). Precisa de pyarrow e rede.
Saída: dados/*.tsv.gz (traco, gene, pos_b38, ref, alt, rsid, p, beta, se, maf) e dados/proveniencia.tsv."""
import datetime
import gzip
import hashlib
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

AQUI = Path(__file__).resolve().parent
sys.path.insert(0, str(AQUI.parents[1] / "onda3_stx6_r8" / "scripts"))
import parquet_r8 as P  # noqa: E402

DADOS = AQUI.parent / "dados"
JANELA = ("20", 4_419_354, 4_969_354)
PRNP = "ENSG00000171867"
CONJ = {  # dataset: (tecido, método, n da metadata r8, tipo de arquivo, só PRNP)
    "QTD000166": ("cerebelo", "ge", 263, "all", False), "QTD000161": ("hemisfério cerebelar", "ge", 276, "all", False),
    "QTD000167": ("cerebelo", "exon", 263, "cc", True), "QTD000168": ("cerebelo", "tx", 263, "cc", True),
    "QTD000169": ("cerebelo", "txrev", 263, "cc", True), "QTD000170": ("cerebelo", "leafcutter", 263, "cc", True)}


def baixar(q):
    tec, met, n, tipo, so = CONJ[q]
    linhas, info = P.ler_janela("QTS000015", q, *JANELA, tipo=tipo)
    sel = sorted((r["molecular_trait_id"], str(r["gene_id"]), r["position"], r["ref"], r["alt"], str(r["rsid"]).strip(),
                  r["pvalue"], r["beta"], r["se"], r["maf"]) for r in linhas if not so or PRNP in str(r["gene_id"]))
    txt = "\n".join("\t".join(map(str, s)) for s in sel)
    arq = DADOS / f"gtex_v10_{q}_{met}.tsv.gz"
    with open(arq, "wb") as f, gzip.GzipFile(fileobj=f, mode="wb", mtime=0, filename="") as g:
        g.write(txt.encode())
    print(q, tec, met, len(sel), "linhas", len({s[0] for s in sel}), "traços", flush=True)
    return [q, tec, met, str(n), arq.name, str(len(sel)), hashlib.sha256(txt.encode()).hexdigest(), info["url"],
            str(info["tamanho"]), info["modificado"], datetime.date.today().isoformat()]


if __name__ == "__main__":
    DADOS.mkdir(exist_ok=True)
    with ThreadPoolExecutor(3) as ex:
        res = list(ex.map(baixar, CONJ))
    (DADOS / "proveniencia.tsv").write_text(
        "dataset\ttecido\tmetodo\tn_metadata\tarquivo\tlinhas\tsha256_conteudo\turl\tbytes_origem\tlast_modified\t"
        "baixado_em\n" + "\n".join("\t".join(r) for r in res) + "\n", encoding="utf-8")
