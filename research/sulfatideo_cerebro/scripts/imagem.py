#!/usr/bin/env python3
"""Recorta de um GWAS de imagem cerebral do UK Biobank (GWAS Catalog, arquivo harmonizado, com
indice tabix lido direto pelo FTP do EBI) a janela de um locus, e devolve o recorte com posicao
GRCh37, casando por rsID com o recorte do GWAS de risco da sCJD.

Os arquivos harmonizados do GWAS Catalog trazem a posicao em GRCh38, mesmo quando o nome diz
GRCh37, entao a busca e feita na janela convertida pelo deslocamento informado, e a posicao
GRCh37 de cada variante vem do recorte da sCJD, pelo rsID, nao do deslocamento.

Uso: python3 -I imagem.py <scjd_janela.tsv> <exposicao_janela.tsv> <chr> <ini37> <fim37>
                          <deslocamento> <GCST> <saida_imagem.tsv> <saida_exposicao.tsv>
"""
import csv, subprocess, sys, zlib
import pysam

BASE = "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics"


def url(g):
    lote = f"GCST{(int(g[4:]) - 1) // 1000 * 1000 + 1:08d}-GCST{(int(g[4:]) - 1) // 1000 * 1000 + 1000:08d}"
    return f"{BASE}/{lote}/{g}/harmonised/{g}.h.tsv.gz"


def cabecalho(u):
    """Le o cabecalho do arquivo harmonizado por uma requisicao de faixa, porque a ordem das
    colunas muda de um arquivo para outro no GWAS Catalog."""
    b = subprocess.run(["curl", "-s", "-m", "120", "-r", "0-6000", u], capture_output=True).stdout
    try:
        t = zlib.decompressobj(31).decompress(b).decode("utf-8", "replace")
    except zlib.error:
        t = zlib.decompressobj(31).decompress(b[:len(b) - 1]).decode("utf-8", "replace")
    return t.split("\n")[0].rstrip("\r").split("\t")


def main(fscjd, fexp, ch, ini, fim, desl, g, saida_img, saida_exp):
    ini, fim, desl = int(ini), int(fim), int(desl)
    S = list(csv.DictReader(open(fscjd, newline=""), delimiter="\t"))
    por_rs = {d["rsid"]: d for d in S if d.get("rsid")}
    u = url(g)
    cab = cabecalho(u)
    def i(*nomes):
        for n in nomes:
            if n in cab:
                return cab.index(n)
        raise SystemExit(f"{g}: coluna ausente {nomes} em {cab}")
    i_rs = cab.index("rsid") if "rsid" in cab else cab.index("hm_rsid") if "hm_rsid" in cab else i("variant_id")
    i_ea, i_oa, i_b, i_se, i_p = i("effect_allele"), i("other_allele"), i("beta"), i("standard_error"), i("p_value")
    img = {}
    f = pysam.TabixFile(u)
    for r in f.fetch(ch, ini + desl - 1, fim + desl):
        x = r.split("\t")
        rs = x[i_rs] if len(x) > i_rs else ""
        if not rs.startswith("rs") and "variant_id" in cab and x[cab.index("variant_id")].startswith("rs"):
            rs = x[cab.index("variant_id")]
        ea, oa, b, se, p = x[i_ea], x[i_oa], x[i_b], x[i_se], x[i_p]
        if not rs.startswith("rs") or len(ea) != 1 or len(oa) != 1:
            continue
        if b in ("", "NA") or se in ("", "NA"):
            continue
        img[rs] = (ea.upper(), oa.upper(), b, se, p)
    with open(saida_img, "w", newline="") as gi:
        w = csv.writer(gi, delimiter="\t")
        w.writerow(["chromosome", "base_pair_location", "effect_allele", "other_allele",
                    "beta", "standard_error", "p_value", "rsid"])
        n = 0
        for rs, d in por_rs.items():
            t = img.get(rs)
            if t is None:
                continue
            w.writerow([ch, d["pos37"], t[0], t[1], t[2], t[3], t[4], rs])
            n += 1
    E = {}
    for d in csv.DictReader(open(fexp, newline=""), delimiter="\t"):
        E.setdefault(int(d["base_pair_location"]), []).append(d)
    with open(saida_exp, "w", newline="") as ge:
        w = csv.writer(ge, delimiter="\t")
        w.writerow(["rsid", "chr", "pos37", "ea", "oa", "beta_scjd", "se_scjd", "p_scjd"])
        m = 0
        for rs, d in por_rs.items():
            for e in E.get(int(d["pos37"]), []):
                if {e["effect_allele"].upper(), e["other_allele"].upper()} == {d["ea"].upper(), d["oa"].upper()}:
                    w.writerow([rs, ch, d["pos37"], e["effect_allele"].upper(), e["other_allele"].upper(),
                                e["beta"], e["standard_error"], e["p_value"]])
                    m += 1
                    break
    print(f"{g} imagem={n} exposicao={m} de {len(por_rs)} variantes da sCJD na janela", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
