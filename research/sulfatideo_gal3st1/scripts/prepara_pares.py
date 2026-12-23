#!/usr/bin/env python3
"""Junta, por locus, o GWAS da sCJD e os dez traços lipídicos de Cadby 2022 numa tabela pequena,
versionada em `dados/pares_*.tsv.gz`, para que as colocalizações possam ser refeitas sem baixar 1,8 GB.

Os alelos seguem o alelo de efeito da sCJD; o beta do lipídio troca de sinal quando preciso. Entram só SNVs com
beta e erro-padrão nos onze arquivos. Beta, erro-padrão e p ficam como no arquivo original (o Cadby arredonda).

Uso: python3 -I prepara_pares.py <GCST90001389_buildGRCh37.tsv.gz> <dir dos lipídios> <dir de saída> [GCST90318542.h.tsv.gz]
O último argumento, opcional, grava também pares_cerebro.tsv.gz (GRCh38, deslocado para GRCh37 como em extrai_regiao.py).
No diretório dos lipídios, para cada traço: GCST*_buildGRCh37.tsv.gz do GWAS Catalog, ou GCST*.tsv já recortado nas JANELAS.
"""
import csv
import gzip
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from extrai_regiao import DESLOC  # noqa: E402
from mr import orienta  # noqa: E402

JANELAS = {"gal3st1": ("22", 30_700_000, 31_200_000), "prnp": ("20", 4_400_000, 4_950_000),
           "stx6": ("1", 180_700_000, 181_200_000)}
TRACOS = {"total": "GCST90025214", "sm16_0": "GCST90025134", "sm16_0_oh": "GCST90025135", "sm24_0": "GCST90025136",
          "sm24_0_oh": "GCST90025137", "sm24_1": "GCST90025138", "sm24_1_oh": "GCST90025139",
          "dihex": "GCST90025193", "monohex": "GCST90025203", "trihex": "GCST90025217"}


def abre(pasta, acc):
    recorte = Path(pasta) / f"{acc}.tsv"
    return open(recorte, newline="") if recorte.exists() else gzip.open(Path(pasta) / f"{acc}_buildGRCh37.tsv.gz", "rt", newline="")


def na_janela(ch, pos):
    return any(ch == c and i <= int(pos) <= f for c, i, f in JANELAS.values())


def casa(ea, oa, ex, ox):
    """+1 ou -1 para levar o beta de (ex, ox) ao alelo de efeito ea; None se não casa. Palindrômica só casa sem troca de fita."""
    if len(ex) != 1 or len(ox) != 1 or ({ea, oa} in ({"A", "T"}, {"C", "G"}) and {ex, ox} != {ea, oa}):
        return None
    return orienta(ea, oa, ex, ox, 1)


def grava(caminho, linhas):
    with open(caminho, "wb") as bruto, gzip.GzipFile(filename="", mode="wb", fileobj=bruto, mtime=0) as gz:
        gz.write(("\n".join("\t".join(x) for x in linhas) + "\n").encode())


def main(gwas, lipidios, saida, cerebro=None):
    scjd = {n: [] for n in JANELAS}
    with gzip.open(gwas, "rt") as f:
        r = csv.reader(f, delimiter="\t")
        c = {n: i for i, n in enumerate(next(r))}
        for d in r:
            for n, (ch, ini, fim) in JANELAS.items():
                if d[c["chromosome"]] == ch and ini <= int(d[c["base_pair_location"]]) <= fim:
                    scjd[n].append({k: d[i] for k, i in c.items()})
    lip = {}
    for t, acc in TRACOS.items():
        with abre(lipidios, acc) as f:
            for d in csv.DictReader(f, delimiter="\t"):
                if na_janela(d["chromosome"], d["base_pair_location"]):
                    lip.setdefault((d["chromosome"], d["base_pair_location"]), {}).setdefault(t, []).append(d)
    for n, (ch, _, _) in JANELAS.items():
        locais = TRACOS if n == "gal3st1" else {"total": TRACOS["total"]}
        linhas = []
        for d in scjd[n]:
            ea, oa = d["effect_allele"].upper(), d["other_allele"].upper()
            if len(ea) != 1 or len(oa) != 1 or not d["beta"] or not d["standard_error"]:
                continue
            aqui, rs = [], ""
            for t in locais:
                for x in lip.get((ch, d["base_pair_location"]), {}).get(t, []):
                    b = casa(ea, oa, x["effect_allele"].upper(), x["other_allele"].upper())
                    if b is not None and x["beta"] and x["standard_error"]:
                        beta = x["beta"] if b > 0 else (x["beta"][1:] if x["beta"].startswith("-") else "-" + x["beta"])
                        aqui += [beta, x["standard_error"], x["p_value"]]
                        rs = rs or x["variant_id"].strip('"')
                        break
            if len(aqui) == 3 * len(locais):
                linhas.append([rs, d["base_pair_location"], ea, oa, d["beta"], d["standard_error"], d["p_value"], *aqui])
        cab = ["rsid", "pos37", "ea", "oa", "beta_scjd", "se_scjd", "p_scjd"] + [f"{q}_{t}" for t in locais for q in ("beta", "se", "p")]
        grava(Path(saida) / f"pares_{n}.tsv.gz", [cab, *linhas])
        print(n, len(scjd[n]), "variantes da sCJD na janela;", len(linhas), "pares", flush=True)
    if cerebro:
        cer = {}
        with gzip.open(cerebro, "rt") as f:
            for d in csv.DictReader(f, delimiter="\t"):
                if d["chromosome"] == "22" and na_janela("22", int(d["base_pair_location"]) - DESLOC["22"]):
                    cer.setdefault(str(int(d["base_pair_location"]) - DESLOC["22"]), []).append(d)
        linhas = [["rsid", "pos37", "ea", "oa", "beta_scjd", "se_scjd", "p_scjd", "beta_cerebro", "se_cerebro", "p_cerebro", "freq_ea_cerebro"]]
        for d in scjd["gal3st1"]:
            ea, oa = d["effect_allele"].upper(), d["other_allele"].upper()
            for x in cer.get(d["base_pair_location"], []):
                s = casa(ea, oa, x["effect_allele"].upper(), x["other_allele"].upper())
                if s:
                    fr = float(x["effect_allele_frequency"])
                    linhas.append([x["rsid"], d["base_pair_location"], ea, oa, d["beta"], d["standard_error"], d["p_value"],
                                   f"{s * float(x['beta']):g}", x["standard_error"], x["p_value"], f"{fr if s > 0 else 1 - fr:.4f}"])
                    break
        grava(Path(saida) / "pares_cerebro.tsv.gz", linhas)
        print("cerebro", len(linhas) - 1, "pares", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
