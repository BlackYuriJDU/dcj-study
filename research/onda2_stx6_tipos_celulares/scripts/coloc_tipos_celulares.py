"""Q1, Q3 e Q5 do PLANO.md: colocalização do sinal de sCJD (GCST90001389) com os eQTL de STX6 (e, como
controle negativo, KIAA1614) nos 8 tipos celulares de Bryois et al. 2022.
- coloc ABF (pipeline/lib/coloc_abf.py), priors padrão e p12 = 5e-6.
- coloc.susie (pipeline/lib/susie_rss.py) com o LD de 503 europeus do 1000G (pipeline/data), restrito às
  variantes genotipadas no painel, orientadas pelo ALT do painel (no_painel). LD de referência, não da amostra.
- z do eQTL no líder do GWAS (b37 180.961.245), orientado para o alelo que aumenta o risco.
n do eQTL no coloc.susie: N_EQTL (ver RELATORIO.md, limitação).
Uso: python3 -I scripts/coloc_tipos_celulares.py [n_eqtl]"""
import sys
from pathlib import Path

RAIZ = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(RAIZ / "pipeline" / "lib"))
sys.path.insert(0, str(RAIZ / "pipeline" / "scripts"))
import coloc_abf as C  # noqa: E402
import harmoniza as H  # noqa: E402
import susie_rss as S  # noqa: E402
from fontes_qtl import REGIAO_B37  # noqa: E402
from gwas_fonte import carregar_regiao  # noqa: E402
from coloc_susie_stx6 import ler_ld  # noqa: E402

N_GWAS = 17_679
LIDER = 180_961_245
DADOS = Path(__file__).resolve().parents[1] / "dados"
TIPOS = ["Astrocytes", "Endothelial_cells", "Excitatory_neurons", "Inhibitory_neurons", "Microglia",
         "Oligodendrocytes", "OPCs_COPs", "Pericytes"]


def ler(p):
    return [(int(f[0]), f[1], f[2], f[3], float(f[4]), float(f[5]), float(f[6]), float(f[7]))
            for f in (linha.split("\t") for linha in p.read_text().splitlines())]


def no_painel(pares, ld):
    """Variantes com genótipo no painel, orientadas pelo ALT do painel.

    No Bryois o ALT é o alelo testado, não o da referência: em 107 das 295 variantes ele é o REF do painel.
    Essas entram com a dosagem do painel e os dois z com o sinal trocado (antes eram descartadas; ver
    CORRECOES.md, conferência cega 08). Devolve (dosagens, z_gwas, z_eqtl)."""
    dos, z1, z2 = [], [], []
    for p in pares:
        k, kt = (p["pos"], p["ref"], p["alt"]), (p["pos"], p["alt"], p["ref"])
        if k in ld:
            d, s = ld[k], 1
        elif kt in ld:
            d, s = ld[kt], -1
        else:
            continue
        dos.append(d)
        z1.append(s * p["beta_gwas"] / p["se_gwas"])
        z2.append(s * p["qtl"]["beta"] / p["qtl"]["se"])
    return dos, z1, z2


def classificar(h4_abf, h4_susie, h3_abf):
    if h4_abf >= 0.8 and h4_susie is not None and h4_susie >= 0.8:
        return "colocaliza"
    if h4_abf >= 0.8 or (h4_susie is not None and h4_susie >= 0.8):
        return "discordante"
    if h3_abf >= 0.8:
        return "não colocaliza (H3)"
    return "indeterminado"


def main(n_eqtl):
    ld = ler_ld()
    gw = H.indexar_gwas(carregar_regiao("1", *REGIAO_B37))
    print("gene\ttipo\tn_var\tPP.H3_ABF\tPP.H4_ABF\tPP.H4_ABF(p12=5e-6)\tPP.H4_susie_max\t"
          "CS_GWAS\tCS_eQTL\tz_lider(alelo_risco)\tlider_eQTL(pos,z)\tclasse")
    for gene in ("stx6", "kiaa1614"):
        for t in TIPOS:
            linhas = ler(DADOS / f"bryois_{t}_{gene}.tsv")
            if not linhas:
                print(f"{gene}\t{t}\t0\t—\t—\t—\t—\t—\t—\t—\t—\tnão testado pelo Bryois")
                continue
            var, _ = H.deduplicar(linhas)
            pares, st = H.casar_com_gwas(var, gw, 0)
            tg = [(p["beta_gwas"], p["se_gwas"]) for p in pares]
            te = [(p["qtl"]["beta"], p["qtl"]["se"]) for p in pares]
            res = C.coloc(tg, te, "cc", "quant", sdY2=1.0)
            pp = res["pp"]
            pp2 = C.coloc(tg, te, "cc", "quant", sdY2=1.0, priors=(1e-4, 1e-4, 5e-6))["pp"]
            zl = "ausente"
            for i, p in enumerate(pares):
                if p["pos"] == LIDER:
                    s = 1 if tg[i][0] > 0 else -1
                    zl = f"{s * te[i][0] / te[i][1]:+.2f}"
            il = max(range(len(pares)), key=lambda i: abs(te[i][0] / te[i][1]))
            # coloc.susie nas variantes com genótipo no painel
            dos, z1, z2 = no_painel(pares, ld)
            R = S.ld_de_dosagens(dos)
            f1 = S.run_susie(z1, R, N_GWAS)
            f2 = S.run_susie(z2, R, n_eqtl)
            cc = S.coloc_susie(f1, f2, 1e-4, 1e-4, 5e-6)
            h4s = max((r["pp"][4] for r in cc), default=None)
            ncs1, ncs2 = len(f1["sets"]["cs_index"]), len(f2["sets"]["cs_index"])
            print(f"{gene}\t{t}\t{len(pares)}\t{pp[3]:.3f}\t{pp[4]:.3f}\t{pp2[4]:.3f}\t"
                  f"{'sem CS' if h4s is None else f'{h4s:.3f}'}\t{ncs1}\t{ncs2}\t{zl}\t"
                  f"{pares[il]['pos']},{te[il][0] / te[il][1]:+.2f}\t{classificar(pp[4], h4s, pp[3])}",
                  flush=True)


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 192)
