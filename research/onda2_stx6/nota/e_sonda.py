"""E (pós-plano): a sonda do Fairfax para STX6 (ILMN_2157951, Illumina HT-12 v4) cobre alguma variante comum?

Uma variante comum dentro dos 50 nt da sonda muda a hibridização e pode imitar um eQTL. O script:
1. lê a sequência da sonda na anotação GEO GPL10558;
2. acha a posição dela no GRCh37 (sequência da região pelo Ensembl GRCh37 REST, fita + e reversa);
3. lista as variantes conhecidas nessa janela e a frequência delas no 1000G fase 3 (EUR e ALL).

Saída: resultados/e_sonda.tsv. Precisa de rede; as respostas brutas ficam em cache em dados_sonda/ (fora do git).
"""
import csv
import gzip
import json
import urllib.request
from pathlib import Path

AQUI = Path(__file__).resolve().parent
CACHE = AQUI / "dados_sonda"
SAIDA = AQUI / "resultados" / "e_sonda.tsv"
SONDA = "ILMN_2157951"
GPL = "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL10nnn/GPL10558/annot/GPL10558.annot.gz"
ENS = "https://grch37.rest.ensembl.org"
REGIAO = (180_941_000, 181_031_000)  # STX6 inteiro, b37
COMUM = 0.01


def baixar(url, nome, json_ok=True):
    CACHE.mkdir(exist_ok=True)
    p = CACHE / nome
    if not p.exists():
        cab = {"Content-Type": "application/json" if json_ok else "text/plain"}
        with urllib.request.urlopen(urllib.request.Request(url, headers=cab), timeout=120) as r:
            p.write_bytes(r.read())
    return p


def seq_sonda():
    p = baixar(GPL, "GPL10558.annot.gz", json_ok=False)
    with gzip.open(p, "rt", encoding="utf-8", errors="replace") as fh:
        for linha in fh:
            if linha.startswith(SONDA + "\t"):
                return linha.rstrip("\n").split("\t")[-1].upper()
    raise SystemExit(f"{SONDA} não está em GPL10558")


def rc(s):
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


def posicao(sonda):
    a, b = REGIAO
    reg = baixar(f"{ENS}/sequence/region/human/1:{a}..{b}:1", "regiao.txt", json_ok=False)
    s = reg.read_text().strip().upper()
    achados = [(fita, i) for fita, q in (("+", sonda), ("-", rc(sonda))) for i in _todas(s, q)]
    if len(achados) != 1:
        raise SystemExit(f"esperava 1 alinhamento exato, achei {achados}")
    fita, i = achados[0]
    return fita, a + i, a + i + len(sonda) - 1


def _todas(s, q):
    i = s.find(q)
    while i >= 0:
        yield i
        i = s.find(q, i + 1)


def freq_1000g(rsid):
    p = baixar(f"{ENS}/variation/human/{rsid}?pops=1", f"var_{rsid}.json")
    d = json.loads(p.read_text())
    f = {}
    for pop_id in ("EUR", "ALL"):
        # MAF = 1 − frequência do alelo mais comum; ausente do 1000G fase 3 = "" (não genotipada lá)
        fr = [x["frequency"] for x in d.get("populations", [])
              if x["population"] == f"1000GENOMES:phase_3:{pop_id}"]
        f[pop_id] = round(1 - max(fr), 6) if fr else ""
    return f


def main():
    sonda = seq_sonda()
    fita, ini, fim = posicao(sonda)
    p = baixar(f"{ENS}/overlap/region/human/1:{ini}-{fim}?feature=variation", "variantes.json")
    vs = json.loads(p.read_text())
    linhas = []
    for v in sorted(vs, key=lambda x: (x["start"], x["id"])):
        f = freq_1000g(v["id"])
        linhas.append({"rsid": v["id"], "pos_b37": v["start"], "alelos": "/".join(v.get("alleles", [])),
                       "maf_1000g_eur": f["EUR"], "maf_1000g_all": f["ALL"]})
    SAIDA.parent.mkdir(exist_ok=True)
    with open(SAIDA, "w", newline="") as fh:
        fh.write(f"# sonda {SONDA} {sonda} fita {fita} b37 chr1:{ini}-{fim}\n")
        w = csv.DictWriter(fh, fieldnames=list(linhas[0]) if linhas else ["rsid"], delimiter="\t",
                           lineterminator="\n")
        w.writeheader()
        w.writerows(linhas)
    comuns = [x for x in linhas if (x["maf_1000g_eur"] or 0) >= COMUM or (x["maf_1000g_all"] or 0) >= COMUM]
    print(f"{SONDA}: chr1:{ini}-{fim} (fita {fita}); {len(linhas)} variantes conhecidas; "
          f"{len(comuns)} com MAF ≥ {COMUM} no 1000G")


if __name__ == "__main__":
    main()
