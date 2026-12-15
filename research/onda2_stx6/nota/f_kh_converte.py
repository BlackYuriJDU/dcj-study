"""Plano F: converte as linhas FastQTL nominais do Kim-Hellmuth 2017 (E-MTAB-5631) para o formato dos caches de eQTL.

Entrada: bruto/stx6_{ctrl,lps90,lps6h}.txt (linhas da sonda ILMN_2157951 tiradas de nominal_*.txt.gz; ver
f_kh_obter.sh). Colunas FastQTL: sonda, rsid, distância, p, inclinação (efeito por cópia do ALT).
Saída: ../dados_kh/eqtl_KH_{cond}_stx6.tsv com (pos_b38, ref, alt, rsid, p, beta, se, maf), como em
../scripts/obter_eqtl_mieloide.py, para `comum.carregar`. Posição e alelos vêm do painel de 503 europeus do
1000G fase 3. O painel não tem rsid (coluna id_1000g vazia), então o rsid vira (pos_b38, ref, alt) pelos caches
de eQTL do eQTL Catalogue já no repositório (../dados*/eqtl_*_stx6.tsv e pipeline/data/eqtl_*_stx6.tsv) e a
variante só entra se (pos_b38 + OFFSET_B38_B37, ref, alt) estiver no painel. Desvio mecânico do PLANO_F (que dizia
"rsid no painel"), feito antes de ver qualquer resultado: a primeira execução casou 0 variantes.
EP = |inclinação| / |Φ⁻¹(p/2)|. maf = frequência do ALT no painel EUR.

Codificação do alelo (resolvida em f_kh_diag_alelos.py, depois de a checagem de orientação do PLANO_F falhar com a
suposição "efeito por ALT"): a inclinação é por cópia do alelo MENOR do painel EUR. Com ela, o λ de discordância
z × LD cai de 0,31/0,52/0,88 para 0,03/0,04/0,24 (controle/LPS 90/LPS 6 h). Por isso beta_ALT = inclinação × (−1 se a
frequência do ALT no painel > 0,5). Os arquivos eqtl_KHalt_* guardam a suposição original (sem inversão), só para o
diagnóstico."""
import gzip
import hashlib
import sys
from pathlib import Path
from statistics import NormalDist

AQUI = Path(__file__).resolve().parent
RAIZ = AQUI.parents[2]
sys.path.insert(0, str(RAIZ / "pipeline" / "lib"))
from fontes_qtl import OFFSET_B38_B37  # noqa: E402

BRUTO = AQUI / "bruto"
DEST = AQUI.parent / "dados_kh"
PAINEL = RAIZ / "pipeline" / "data" / "ld_1000g_eur_stx6.tsv.gz"
SONDA = "ILMN_2157951"
CONDS = ("ctrl", "lps90", "lps6h")


def painel_por_rsid():
    """{rsid: (pos_b37, ref, alt, freq_alt_eur)} para as variantes do painel achadas nos caches de eQTL."""
    pan = {}
    with gzip.open(PAINEL, "rt") as fh:
        cab = None
        for linha in fh:
            if linha.startswith("#"):
                continue
            f = linha.rstrip("\n").split("\t")
            if cab is None:
                cab = f
                continue
            pan[(int(f[0]), f[1], f[2])] = float(f[4])
    caches = sorted(RAIZ.glob("research/onda2_stx6/dados*/eqtl_QTD*_stx6.tsv")) + \
        sorted(RAIZ.glob("pipeline/data/eqtl_QTD*_stx6.tsv"))
    out, conflito = {}, set()
    for c in caches:
        for l in c.read_text().splitlines():
            f = l.split("\t")
            if len(f) < 4 or not f[3].startswith("rs"):
                continue
            k = (int(f[0]) + OFFSET_B38_B37, f[1], f[2])
            if k not in pan:
                continue
            for rs in f[3].split(","):
                if rs in out and out[rs][:3] != k:
                    conflito.add(rs)
                out[rs] = (*k, pan[k])
    for rs in conflito:
        out.pop(rs)
    return out


def converter(cond, painel, menor=True):
    z = NormalDist()
    linhas, sem, se0 = [], 0, 0
    for l in (BRUTO / f"stx6_{cond}.txt").read_text().split("\n"):
        if not l.strip():
            continue
        sonda, rsid, _dist, p, inc = l.split()
        assert sonda == SONDA
        if rsid not in painel:
            sem += 1
            continue
        p, inc = float(p), float(inc)
        zz = -z.inv_cdf(p / 2) if p > 0 else float("inf")
        if not (0 < zz < float("inf")) or inc == 0:
            se0 += 1
            continue
        pos37, ref, alt, faf = painel[rsid]
        beta = -inc if (menor and faf > 0.5) else inc
        linhas.append((pos37 - OFFSET_B38_B37, ref, alt, rsid, p, beta, abs(inc) / zz, faf))
    DEST.mkdir(exist_ok=True)
    txt = "\n".join("\t".join(map(str, x)) for x in sorted(linhas))
    (DEST / f"eqtl_KH{'' if menor else 'alt'}_{cond}_stx6.tsv").write_text(txt)
    sha = hashlib.sha256((BRUTO / f"stx6_{cond}.txt").read_bytes()).hexdigest()[:16]
    print(f"KH {cond}: {len(linhas)} variantes no painel; {sem} sem rsid no painel; {se0} sem EP; "
          f"sha256 bruto {sha}")


def main():
    painel = painel_por_rsid()
    for c in CONDS:
        converter(c, painel, menor=True)
        converter(c, painel, menor=False)


if __name__ == "__main__":
    main()
