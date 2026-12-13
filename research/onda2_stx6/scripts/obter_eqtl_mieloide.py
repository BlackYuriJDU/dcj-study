"""Baixa por tabix remoto (eQTL Catalogue r8, GRCh38) os eQTL de STX6 (ENSG00000135823) em conjuntos
mieloides naive, na mesma janela e no mesmo formato dos caches de pipeline/data (pos_b38, ref, alt,
rsid, p, beta, se, maf). Lista de conjuntos fixada antes de ver qualquer resultado (ver RELATORIO.md §2).
Segundo bloco (análise secundária, definida DEPOIS de ver que as colocalizações mieloides do Open
Targets 26.12 são só em células estimuladas): os mesmos estudos em condições de estímulo e o Fairfax
naive. No microarray do Fairfax o traço é a sonda ILMN_2157951 (a mesma do Open Targets).
Uso: python3 -I obter_eqtl_mieloide.py destino/ [naive|estimulados]"""
import sys, time, hashlib, pysam
from pathlib import Path
BASE = "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats"
GENE, JANELA = "ENSG00000135823", (180_930_000, 181_132_000)
CONJUNTOS = [  # (study, dataset, rótulo, n do metadata r8 commit 7a5b65b)
    ("QTS000002", "QTD000021", "BLUEPRINT monócito", 191),
    ("QTS000024", "QTD000409", "Quach_2016 monócito naive", 200),
    ("QTS000038", "QTD000609", "OneK1K CD14 monócito", 560),
    ("QTS000038", "QTD000610", "OneK1K CD16 monócito", 373),
    ("QTS000037", "QTD000603", "Perez_2022 monócito clássico", 165),
    ("QTS000001", "QTD000001", "Alasoo_2018 macrófago naive", 84),
    ("QTS000021", "QTD000384", "Nedelec_2016 macrófago naive", 163),
    ("QTS000031", "QTD000559", "Young_2019 micróglia naive", 104),
]
ESTIMULADOS = [
    ("QTS000010", "QTD000081", "Fairfax_2014 monócito naive", 420),
    ("QTS000010", "QTD000082", "Fairfax_2014 monócito IFNg 24h", 370),
    ("QTS000010", "QTD000083", "Fairfax_2014 monócito LPS 2h", 256),
    ("QTS000010", "QTD000084", "Fairfax_2014 monócito LPS 24h", 325),
    ("QTS000024", "QTD000414", "Quach_2016 monócito LPS 6h", 184),
    ("QTS000021", "QTD000379", "Nedelec_2016 macrófago Listeria", 163),
    ("QTS000021", "QTD000389", "Nedelec_2016 macrófago Salmonella", 167),
    ("QTS000001", "QTD000006", "Alasoo_2018 macrófago IFNg", 84),
    ("QTS000001", "QTD000011", "Alasoo_2018 macrófago Salmonella", 84),
]
SONDA = "ILMN_2157951"
dest = Path(sys.argv[1]); dest.mkdir(parents=True, exist_ok=True)
lista = ESTIMULADOS if len(sys.argv) > 2 and sys.argv[2] == "estimulados" else CONJUNTOS
for qts, qtd, rot, n in lista:
    for tent in range(1, 5):
        try:
            tb = pysam.TabixFile(f"{BASE}/{qts}/{qtd}/{qtd}.all.tsv.gz")
            linhas = []
            for l in tb.fetch("1", *JANELA):
                f = l.split("\t")
                if f[0] == GENE or (f[0] == SONDA and f[16] == GENE):
                    linhas.append("\t".join(map(str, (int(f[2]), f[3], f[4], f[18], float(f[8]),
                                                      float(f[9]), float(f[10]), float(f[7])))))
            break
        except (OSError, ValueError) as e:
            if tent == 4: raise
            print(f"[aviso] {qtd}: {e}; nova tentativa"); time.sleep(15*tent)
    dados = "\n".join(linhas).encode()
    (dest / f"eqtl_{qtd}_stx6.tsv").write_bytes(dados)
    print(f"{qtd}\t{rot}\tn={n}\tlinhas={len(linhas)}\tsha256={hashlib.sha256(dados).hexdigest()}", flush=True)
