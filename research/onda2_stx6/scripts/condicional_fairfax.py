"""E4b, passo 3: o eQTL de STX6 em monócitos estimulados tem um sinal que coincide com o do GWAS de sCJD
quando se retira, por análise condicional, o outro sinal do mesmo locus? E o efeito do eQTL no líder do
GWAS muda com o estímulo?

Parte A (condicional). Para cada conjunto, condiciona o eQTL na(s) variante(s) que lideram os sinais que
NÃO são o do GWAS (achadas pelo SuSiE em coloc_susie_estimulados.py) e refaz o coloc ABF contra o GWAS
nas mesmas variantes. Também condiciona o eQTL no líder do GWAS, para ver se o outro sinal sobrevive.
Fórmula (estatísticas resumidas + LD de referência, como no GCTA-COJO com um conjunto fixo S):
    z_j|S = (z_j - R_jS R_SS^-1 z_S) / sqrt(1 - R_jS R_SS^-1 R_Sj)
    se_j|S = se_j / sqrt(1 - R_jS R_SS^-1 R_Sj),  beta_j|S = z_j|S * se_j|S
Variantes com R_jS R_SS^-1 R_Sj > 0,95 (quase idênticas a S) saem do coloc condicionado.
LD: 503 europeus do 1000G (pipeline/data/ld_1000g_eur_stx6.tsv.gz). O Fairfax é de doadores britânicos;
o Nedelec é de ancestralidade mista (λ 0,12–0,17), então ali o condicional é menos confiável.

Parte B (efeito por estímulo). No líder do GWAS, compara o beta do eQTL entre condições do Fairfax:
    z_dif = (b1 - b2) / sqrt(se1^2 + se2^2)
As condições do Fairfax vêm em boa parte dos mesmos doadores; a correlação positiva entre as estimativas
torna esse EP conservador (o EP verdadeiro da diferença é menor). Cada condição foi normalizada à parte
(microarray), então só o sinal e a ordem de grandeza são comparáveis com segurança.

Parte C (teste principal, depois da conferência cega 05). Condiciona as quatro condições do Fairfax no mesmo
conjunto (180994590 + 181012797), divide o beta por um SD_y estimado (mediana de se*sqrt(2n p(1-p)), p do painel)
e compara com o repouso com EP calculado com ρ = 0 (covariância zero entre as estimativas das duas condições),
com correção de Benjamini-Hochberg nos três contrastes. Com os mesmos doadores, o esperado é ρ > 0, e aí ρ = 0
é conservador; mas o sinal de ρ não é observado aqui, então o script mostra a sensibilidade a ρ de −0,3 a 0,6.
Também dá o contraste direto LPS 2 h − LPS 24 h e o IC 95% de cada efeito.

Uso: python3 -I condicional_fairfax.py dados_estimulados/
"""
import math
import sys
from pathlib import Path

RAIZ = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(RAIZ / "pipeline" / "lib"))
sys.path.insert(0, str(RAIZ / "pipeline" / "scripts"))
import coloc_abf as C  # noqa: E402
import harmoniza as H  # noqa: E402
import susie_rss as S  # noqa: E402
from fontes_qtl import REGIAO_B37, OFFSET_B38_B37  # noqa: E402
from gwas_fonte import carregar_regiao  # noqa: E402
from coloc_susie_stx6 import ler_ld  # noqa: E402

LIDER = 180_961_245
Q_MAX = 0.95
PRIORS = {"5e-6": (1e-4, 1e-4, 5e-6), "1e-5": (1e-4, 1e-4, 1e-5)}
# dataset: (rótulo, variantes b37 que lideram os sinais do eQTL que não são o do GWAS, segundo o SuSiE)
CONJ = {
    "QTD000081": ("Fairfax repouso", [180_994_590]),
    "QTD000083": ("Fairfax LPS 2 h", []),
    "QTD000082": ("Fairfax IFNγ 24 h", [181_012_797]),
    "QTD000084": ("Fairfax LPS 24 h", []),
    "QTD000389": ("Nedelec Salmonella", [180_994_590, 181_008_916]),
    "QTD000379": ("Nedelec Listeria", []),
}
FAIRFAX = ["QTD000081", "QTD000083", "QTD000082", "QTD000084"]
# Sensibilidade: conjuntos de condicionamento a mais (IFNγ também no sinal do repouso).
EXTRA = {"QTD000082": [[181_012_797, 180_994_590]], "QTD000083": [[180_940_588]]}
# Parte C: condicionamento comum às quatro condições e efeito padronizado (sugestão da conferência cega 05).
COMUM = [180_994_590, 181_012_797]
N_FAIRFAX = {"QTD000081": 420, "QTD000083": 256, "QTD000082": 370, "QTD000084": 325}
# Controle negativo: condicionar numa variante sem LD com o líder (|r| < R_NEG) não deve mexer no líder.
R_NEG = 0.05


def ler_arquivo(p):
    return [(int(f[0]), f[1], f[2], f[3], float(f[4]), float(f[5]), float(f[6]), float(f[7]))
            for f in (linha.split("\t") for linha in Path(p).read_text().splitlines())]


def resolver(A, b):
    """Resolve A x = b (A pequena, simétrica positiva) por eliminação de Gauss."""
    n = len(A)
    M = [list(A[i]) + [b[i]] for i in range(n)]
    for c in range(n):
        p = max(range(c, n), key=lambda i: abs(M[i][c]))
        M[c], M[p] = M[p], M[c]
        for i in range(c + 1, n):
            f = M[i][c] / M[c][c]
            for k in range(c, n + 1):
                M[i][k] -= f * M[c][k]
    x = [0.0] * n
    for i in reversed(range(n)):
        x[i] = (M[i][n] - sum(M[i][k] * x[k] for k in range(i + 1, n))) / M[i][i]
    return x


def condicionar(z, se, R, idx_S):
    """Devolve (z_c, se_c, q) para cada variante, condicionando no conjunto idx_S."""
    RSS = [[R[a][b] for b in idx_S] for a in idx_S]
    zS = [z[a] for a in idx_S]
    w = resolver(RSS, zS)  # R_SS^-1 z_S
    out = []
    for j in range(len(z)):
        rjS = [R[j][a] for a in idx_S]
        u = resolver(RSS, rjS)  # R_SS^-1 R_Sj
        q = sum(r * v for r, v in zip(rjS, u))
        if q > Q_MAX:
            out.append((None, None, q))
            continue
        d = math.sqrt(1.0 - q)
        out.append(((z[j] - sum(r * v for r, v in zip(rjS, w))) / d, se[j] / d, q))
    return out


def coloc_em(pares, gwas_b, gwas_se, beta, se):
    t1 = [(gwas_b[i], gwas_se[i]) for i in pares]
    t2 = [(beta[i], se[i]) for i in pares]
    return {k: C.coloc(t1, t2, "cc", "quant", sdY2=1.0, priors=p)["pp"] for k, p in PRIORS.items()}


def fmt_pp(pp):
    return f"{pp[3]:.3f}\t{pp[4]:.3f}"


def main():
    ld = ler_ld()
    gw = H.indexar_gwas(carregar_regiao("1", *REGIAO_B37))
    arqs = {f.name.split("_")[1]: f for d in sys.argv[1:] for f in Path(d).glob("eqtl_QTD*_stx6.tsv")}
    print("## Parte A: eQTL condicionado")
    print("conjunto\tcondicionado_em\tn_var\tr_com_lider\tz_lider_antes\tz_lider_depois\t"
          "max|z|_depois(pos)\tr(max,lider)\tH3_5e-6\tH4_5e-6\tH3_1e-5\tH4_1e-5")
    no_lider = {}
    no_lider_cond = {}
    comum = {}
    for q, (rot, outros) in CONJ.items():
        var, _ = H.deduplicar(ler_arquivo(arqs[q]))
        pares, _ = H.casar_com_gwas(var, gw, OFFSET_B38_B37)
        pares = [p for p in pares if (p["pos"], p["ref"], p["alt"]) in ld]
        chaves = [(p["pos"], p["ref"], p["alt"]) for p in pares]
        pos = [k[0] for k in chaves]
        R = S.ld_de_dosagens([ld[k] for k in chaves])
        gb = [p["beta_gwas"] for p in pares]
        gs = [p["se_gwas"] for p in pares]
        b = [p["qtl"]["beta"] for p in pares]
        s = [p["qtl"]["se"] for p in pares]
        z = [x / y for x, y in zip(b, s)]
        il = pos.index(LIDER)
        no_lider[q] = (rot, b[il], s[il])
        if q in FAIRFAX:
            # SD_y estimado = mediana de se*sqrt(2 n p(1-p)), p do painel, 0,05 < p < 0,95
            fr = [sum(ld[k]) / (2 * len(ld[k])) for k in chaves]
            sdy = sorted(s[j] * math.sqrt(2 * N_FAIRFAX[q] * fr[j] * (1 - fr[j]))
                         for j in range(len(pos)) if 0.05 < fr[j] < 0.95)
            m = len(sdy)
            sdy = sdy[m // 2] if m % 2 else (sdy[m // 2 - 1] + sdy[m // 2]) / 2
            cc = condicionar(z, s, R, [pos.index(a) for a in COMUM])
            comum[q] = (rot, sdy, b[il], s[il], cc[il][0] * cc[il][1], cc[il][1])
        todos = list(range(len(pos)))
        pp = coloc_em(todos, gb, gs, b, s)
        print(f"{rot}\tnada\t{len(pos)}\t1.000\t{z[il]:+.2f}\t{z[il]:+.2f}\t"
              f"{max(abs(x) for x in z):.2f}({pos[max(todos, key=lambda j: abs(z[j]))]})\t"
              f"{R[max(todos, key=lambda j: abs(z[j]))][il]:+.2f}\t"
              f"{fmt_pp(pp['5e-6'])}\t{fmt_pp(pp['1e-5'])}")
        livres = [j for j in todos if abs(R[j][il]) < R_NEG]
        neg = [pos[max(livres, key=lambda j: abs(z[j]))]]
        alvos = ([outros] if outros else []) + EXTRA.get(q, []) + [[LIDER]]
        for alvo in alvos + [neg]:
            idx = [pos.index(a) for a in alvo]
            c = condicionar(z, s, R, idx)
            ok = [j for j in todos if c[j][0] is not None]
            zc = {j: c[j][0] for j in ok}
            bc = [c[j][0] * c[j][1] if c[j][0] is not None else None for j in todos]
            sc = [c[j][1] for j in todos]
            pp = coloc_em(ok, gb, gs, bc, sc)
            jmax = max(ok, key=lambda j: abs(zc[j]))
            r_l = ";".join(f"{R[il][i]:.2f}" for i in idx)
            zl = f"{zc[il]:+.2f}" if il in zc else "—"
            nome = "+".join(str(a) for a in alvo) + (" (controle negativo)" if alvo is neg else "")
            print(f"{rot}\t{nome}\t{len(ok)}\t{r_l}\t{z[il]:+.2f}\t{zl}\t"
                  f"{abs(zc[jmax]):.2f}({pos[jmax]})\t{R[jmax][il]:+.2f}\t"
                  f"{fmt_pp(pp['5e-6'])}\t{fmt_pp(pp['1e-5'])}")
            if q in FAIRFAX and outros and alvo == outros and il in zc:
                no_lider_cond[q] = (rot, bc[il], sc[il], "+".join(str(a) for a in alvo))
    print()
    print("## Parte B: efeito do eQTL no líder do GWAS (alelo ALT, b37 180961245), por condição do Fairfax")
    print("condição\tbeta\tse\tz")
    for q in FAIRFAX:
        rot, bb, ss = no_lider[q]
        print(f"{rot}\t{bb:+.4f}\t{ss:.4f}\t{bb / ss:+.2f}")
    print("comparação\tdif_beta\tse_dif(conservador)\tz_dif\tp_bilateral")
    base = no_lider["QTD000081"]
    for q in FAIRFAX[1:]:
        rot, bb, ss = no_lider[q]
        d = bb - base[1]
        sd = math.sqrt(ss ** 2 + base[2] ** 2)
        zd = d / sd
        print(f"{rot} − repouso\t{d:+.4f}\t{sd:.4f}\t{zd:+.2f}\t{math.erfc(abs(zd) / math.sqrt(2)):.2g}")
    print()
    print("## Parte B2: o mesmo, com o eQTL condicionado no outro sinal (repouso e IFNγ; os demais sem outro sinal)")
    print("condição\tcondicionado_em\tbeta\tse\tz")
    cond = {q: no_lider_cond.get(q, no_lider[q] + ("nada",)) for q in FAIRFAX}
    for q in FAIRFAX:
        rot, bb, ss, em = cond[q]
        print(f"{rot}\t{em}\t{bb:+.4f}\t{ss:.4f}\t{bb / ss:+.2f}")
    print("comparação\tdif_beta\tse_dif(conservador)\tz_dif\tp_bilateral")
    base = cond["QTD000081"]
    for q in FAIRFAX[1:]:
        rot, bb, ss, _ = cond[q]
        d = bb - base[1]
        sd = math.sqrt(ss ** 2 + base[2] ** 2)
        zd = d / sd
        print(f"{rot} − repouso\t{d:+.4f}\t{sd:.4f}\t{zd:+.2f}\t{math.erfc(abs(zd) / math.sqrt(2)):.2g}")
    print()
    print("## Parte C: condicionamento comum (180994590 + 181012797) nas quatro condições, efeito padronizado por SD_y")
    print("condição\tSD_y\tbeta_std_sem\tse_std_sem\tbeta_std_comum\tse_std_comum")
    for q in FAIRFAX:
        rot, sdy, b0, s0, bc, sc = comum[q]
        print(f"{rot}\t{sdy:.4f}\t{b0 / sdy:+.4f}\t{s0 / sdy:.4f}\t{bc / sdy:+.4f}\t{sc / sdy:.4f}")
    print("versão\tcomparação\tdif_std\tse\tz\tp\tp_BH")
    for versao, ib, isd in (("sem condicionar", 2, 3), ("comum", 4, 5)):
        base = comum["QTD000081"]
        linhas = []
        for q in FAIRFAX[1:]:
            c = comum[q]
            d = c[ib] / c[1] - base[ib] / base[1]
            sd = math.sqrt((c[isd] / c[1]) ** 2 + (base[isd] / base[1]) ** 2)
            linhas.append((c[0], d, sd, d / sd, math.erfc(abs(d / sd) / math.sqrt(2))))
        ps = sorted(range(3), key=lambda i: linhas[i][4])
        bh = [0.0] * 3
        ant = 1.0
        for r in reversed(range(3)):  # Benjamini-Hochberg
            i = ps[r]
            ant = min(ant, linhas[i][4] * 3 / (r + 1))
            bh[i] = ant
        for (rot, d, sd, zd, pv), padj in zip(linhas, bh):
            print(f"{versao}\t{rot} − repouso\t{d:+.4f}\t{sd:.4f}\t{zd:+.2f}\t{pv:.3g}\t{padj:.3g}")
    print()
    print("## Parte C2: IC 95% do efeito padronizado no líder (condicionamento comum)")
    print("condição\tbeta_std\tIC95_inf\tIC95_sup")
    for q in FAIRFAX:
        rot, sdy, _, _, bc, sc = comum[q]
        print(f"{rot}\t{bc / sdy:+.3f}\t{(bc - 1.959964 * sc) / sdy:+.3f}\t{(bc + 1.959964 * sc) / sdy:+.3f}")
    print()
    print("## Parte C3: sensibilidade a ρ (condicionamento comum); EP = sqrt(se1² + se2² − 2ρ·se1·se2), BH nos três contrastes com o repouso")
    print("ρ\tcomparação\tz\tp\tp_BH")
    base = comum["QTD000081"]
    for rho in (-0.3, 0.0, 0.3, 0.6):
        linhas = []
        for q in FAIRFAX[1:]:
            c = comum[q]
            d = c[4] / c[1] - base[4] / base[1]
            s1, s2 = c[5] / c[1], base[5] / base[1]
            sd = math.sqrt(s1 ** 2 + s2 ** 2 - 2 * rho * s1 * s2)
            linhas.append((c[0], d / sd, math.erfc(abs(d / sd) / math.sqrt(2))))
        ordem = sorted(range(3), key=lambda i: linhas[i][2])
        bh, ant = [0.0] * 3, 1.0
        for r in reversed(range(3)):
            ant = min(ant, linhas[ordem[r]][2] * 3 / (r + 1))
            bh[ordem[r]] = ant
        for (rot, zd, pv), padj in zip(linhas, bh):
            print(f"{rho:+.1f}\t{rot} − repouso\t{zd:+.2f}\t{pv:.3g}\t{padj:.3g}")
    print()
    print("## Parte C4: contraste direto LPS 2 h − LPS 24 h (condicionamento comum, ρ = 0)")
    a, b = comum["QTD000083"], comum["QTD000084"]
    d = a[4] / a[1] - b[4] / b[1]
    sd = math.sqrt((a[5] / a[1]) ** 2 + (b[5] / b[1]) ** 2)
    print("dif_std\tse\tz\tp\tIC95")
    print(f"{d:+.4f}\t{sd:.4f}\t{d / sd:+.2f}\t{math.erfc(abs(d / sd) / math.sqrt(2)):.3g}\t"
          f"{d - 1.959964 * sd:+.3f} a {d + 1.959964 * sd:+.3f}")


if __name__ == "__main__":
    main()
