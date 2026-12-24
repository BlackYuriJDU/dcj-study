#!/usr/bin/env python3
"""Extrai de Bryois e col. 2022 (Zenodo 6104982) os pares eQTL de GAL3ST1 e UGT8 nas janelas dos
dois loci, para os 8 tipos de celula do cerebro, no formato usado pelo coloc deste repositorio:
pos37, other_allele, effect_allele, rsid, p_value, beta, standard_error, maf.

As posicoes vem de snp_pos.txt.gz (coluna SNP_id_hg19), entao ja sao GRCh37. O erro-padrao e
derivado de p e beta, como em ../onda2_stx6_tipos_celulares/PLANO.md. Pares com p fora de
(1e-300, 1) ou beta zero ficam de fora e sao contados.

Uso: python3 -I extrai_bryois_via.py <pasta_do_zenodo> <pasta_de_saida>
"""
import gzip, hashlib, sys
from pathlib import Path
from statistics import NormalDist

TIPOS = ["Astrocytes", "Endothelial.cells", "Excitatory.neurons", "Inhibitory.neurons", "Microglia",
         "Oligodendrocytes", "OPCs...COPs", "Pericytes"]
GENES = {"GAL3ST1_ENSG00000128242": ("GAL3ST1", "22", 30_700_000, 31_200_000),
         "UGT8_ENSG00000174607": ("UGT8", "4", 115_200_000, 115_750_000)}
N = NormalDist()


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def main(pasta, saida):
    pasta, saida = Path(pasta), Path(saida)
    saida.mkdir(parents=True, exist_ok=True)
    linhas, rsids = {}, set()
    for t in TIPOS:
        for chave, (nome, ch, _i, _f) in GENES.items():
            arq = pasta / f"{t}.{ch}.gz"
            with gzip.open(arq, "rt") as fh:
                for l in fh:
                    if l.startswith(chave):
                        c = l.split()
                        linhas.setdefault((t, nome), []).append(c)
                        rsids.add(c[1])
    pos = {}
    with gzip.open(pasta / "snp_pos.txt.gz", "rt") as fh:
        next(fh)
        for l in fh:
            c = l.rstrip("\n").split("\t")
            if c[0] in rsids:
                pos[c[0]] = (c[2], c[3], c[4], float(c[5]))
    prov = ["tipo\tgene\tlinhas_gene\tna_janela\tsem_posicao\tp_ou_beta_invalido\tgravadas\tarquivo\tsha256"]
    for (t, nome), ls in sorted(linhas.items()):
        ch, ini, fim = GENES[[k for k, v in GENES.items() if v[0] == nome][0]][1:]
        out, semp, inval, jan = [], 0, 0, 0
        for _gene, rs, _dist, p, beta in ls:
            if rs not in pos:
                semp += 1
                continue
            cr, eff, oth, maf = pos[rs]
            c, x = cr.split(":")
            x = int(x)
            if c != f"chr{ch}" or not ini <= x <= fim:
                continue
            jan += 1
            p, beta = float(p), float(beta)
            if not 1e-300 < p < 1 or beta == 0:
                inval += 1
                continue
            se = abs(beta) / -N.inv_cdf(p / 2)
            out.append(f"{ch}\t{x}\t{oth}\t{eff}\t{beta!r}\t{se!r}\t{p!r}\t{rs}\t{maf!r}")
        cab = "chromosome\tbase_pair_location\tother_allele\teffect_allele\tbeta\tstandard_error\tp_value\trsid\tmaf"
        arq = saida / f"bryois_{t.replace('...', '_').replace('.', '_')}_{nome.lower()}.tsv"
        arq.write_text(cab + "\n" + "\n".join(out) + ("\n" if out else ""))
        prov.append(f"{t}\t{nome}\t{len(ls)}\t{jan}\t{semp}\t{inval}\t{len(out)}\t{arq.name}\t"
                    f"{hashlib.sha256(arq.read_bytes()).hexdigest()}")
    fontes = ["# Fonte: Bryois e col. 2022, Zenodo 6104982 (CC-BY-4.0), baixado em 23/12/2026",
              "# MD5 dos arquivos de origem, conferidos contra os publicados no registro do Zenodo:"]
    for t in TIPOS:
        for ch in ("4", "22"):
            fontes.append(f"# {t}.{ch}.gz\t{md5(pasta / f'{t}.{ch}.gz')}")
    fontes.append(f"# snp_pos.txt.gz\t{md5(pasta / 'snp_pos.txt.gz')}")
    (saida / "proveniencia_bryois.tsv").write_text("\n".join(fontes + prov) + "\n")
    print("\n".join(prov))


if __name__ == "__main__":
    main(*sys.argv[1:])
