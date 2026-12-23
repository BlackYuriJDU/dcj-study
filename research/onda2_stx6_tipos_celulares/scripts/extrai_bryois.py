"""Extrai de Bryois et al. 2022 (Zenodo 6104982) os pares eQTL de STX6 e KIAA1614 na janela de análise
(REGIAO_B37 de pipeline/lib/fontes_qtl.py), para os 8 tipos celulares, no formato dos caches do repositório:
pos_b37, ref (outro alelo), alt (alelo testado), rsid, p, beta, se, maf.
O se é derivado de p e beta (PLANO.md §2; V1 em v1_resultado.tsv). Posições e alelo testado vêm de snp_pos.txt.gz
(coluna SNP_id_hg19), então o offset de build é 0. Pares com p <= 1e-300 ou beta = 0 ficam de fora e são contados.
Uso: python3 -I scripts/extrai_bryois.py <pasta_com_os_arquivos_do_zenodo>"""
import gzip
import hashlib
import sys
from pathlib import Path
from statistics import NormalDist

RAIZ = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(RAIZ / "pipeline" / "lib"))
from fontes_qtl import REGIAO_B37  # noqa: E402

TIPOS = ["Astrocytes", "Endothelial.cells", "Excitatory.neurons", "Inhibitory.neurons", "Microglia",
         "Oligodendrocytes", "OPCs...COPs", "Pericytes"]
GENES = {"STX6": "STX6_ENSG00000135823", "KIAA1614": "KIAA1614_ENSG00000135835"}
N = NormalDist()


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def main(pasta):
    pasta = Path(pasta)
    alvo = set(GENES.values())
    linhas = {(t, g): [] for t in TIPOS for g in GENES}
    rsids = set()
    for t in TIPOS:
        with gzip.open(pasta / f"{t}.1.gz", "rt") as fh:
            for l in fh:
                gene = l.split(" ", 1)[0]
                if gene in alvo:
                    f = l.split()
                    g = "STX6" if gene.startswith("STX6") else "KIAA1614"
                    linhas[(t, g)].append(f)
                    rsids.add(f[1])
    pos = {}
    with gzip.open(pasta / "snp_pos.txt.gz", "rt") as fh:
        next(fh)
        for l in fh:
            f = l.rstrip("\n").split("\t")
            if f[0] in rsids:
                pos[f[0]] = (f[2], f[3], f[4], float(f[5]))
    dest = Path(__file__).resolve().parents[1] / "dados"
    dest.mkdir(exist_ok=True)
    prov = ["tipo\tgene\tlinhas_gene\tna_janela\tsem_posicao\tp_ou_beta_invalido\tgravadas\tarquivo\tsha256"]
    for (t, g), ls in linhas.items():
        out, semp, inval, jan = [], 0, 0, 0
        for gene, rs, _dist, p, beta in ls:
            if rs not in pos:
                semp += 1
                continue
            cr, eff, oth, maf = pos[rs]
            c, x = cr.split(":")
            x = int(x)
            if c != "chr1" or not REGIAO_B37[0] <= x <= REGIAO_B37[1]:
                continue
            jan += 1
            p, beta = float(p), float(beta)
            if not 1e-300 < p < 1 or beta == 0:
                inval += 1
                continue
            se = abs(beta) / -N.inv_cdf(p / 2)
            out.append(f"{x}\t{oth}\t{eff}\t{rs}\t{p!r}\t{beta!r}\t{se!r}\t{maf!r}")
        arq = dest / f"bryois_{t.replace('...', '_').replace('.', '_')}_{g.lower()}.tsv"
        arq.write_text("\n".join(out) + ("\n" if out else ""))
        prov.append(f"{t}\t{g}\t{len(ls)}\t{jan}\t{semp}\t{inval}\t{len(out)}\t{arq.name}\t"
                    f"{hashlib.sha256(arq.read_bytes()).hexdigest()}")
    fontes = ["# Fonte: Bryois et al. 2022, Zenodo 6104982 (CC-BY-4.0), baixado em 18/12/2026",
              "# MD5 dos arquivos de origem, conferidos contra os publicados no registro do Zenodo:"]
    for t in TIPOS:
        fontes.append(f"# {t}.1.gz\t{md5(pasta / f'{t}.1.gz')}")
    fontes.append(f"# snp_pos.txt.gz\t{md5(pasta / 'snp_pos.txt.gz')}")
    (dest / "proveniencia_bryois.tsv").write_text("\n".join(fontes + prov) + "\n")
    print("\n".join(prov))


if __name__ == "__main__":
    main(sys.argv[1])
