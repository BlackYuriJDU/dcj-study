"""Baixa, por tabix remoto (eQTL Catalogue r8, GRCh38), as sumstats completas de PRNP
(ENSG00000171867) na janela chr20:4.40-4.98 Mb para uma lista de conjuntos.
Uso: python3 -I obter_eqtl_prnp.py QTS:QTD[:sufixo] ..."""
import sys, pysam, hashlib
BASE = "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats"
GENE = "ENSG00000171867"
for arg in sys.argv[1:]:
    qts, qtd = arg.split(':')[:2]
    url = f"{BASE}/{qts}/{qtd}/{qtd}.all.tsv.gz"
    tb = pysam.TabixFile(url)
    hdr = tb.header[0] if tb.header else None
    n = 0
    with open(f"{qtd}_prnp.tsv", "w") as f:
        for linha in tb.fetch("20", 4419354, 4969354):
            c = linha.split('\t')
            if GENE in linha:
                f.write(linha + "\n"); n += 1
    print(qtd, n, url, flush=True)
