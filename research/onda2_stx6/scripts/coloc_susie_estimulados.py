"""E4b, passo 2: com SuSiE-RSS (vários sinais por traço) e coloc.susie, o sinal de sCJD em STX6
colocaliza com os eQTL de STX6 em monócitos e macrófagos estimulados? O sinal colocalizado é o mesmo
do cérebro? E o eQTL do Fairfax em repouso (PP.H3 ≈ 1 no ABF) é outro sinal?

Usa pipeline/lib/susie_rss.py (reproduz susieR 0.14.2 + coloc 5.2.3; PR #28) e o LD de 503 europeus do
1000G em pipeline/data/ld_1000g_eur_stx6.tsv.gz, restrito às variantes com genótipo nesse painel. LD de
painel de referência, não da amostra. p12 = 5e-6 (padrão do coloc.susie). n do eQTL: metadata r8.
Uso: python3 -I coloc_susie_estimulados.py dados/ dados_estimulados/"""
import sys
from pathlib import Path
RAIZ = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(RAIZ / "pipeline" / "lib"))
sys.path.insert(0, str(RAIZ / "pipeline" / "scripts"))
import coloc_abf as C  # noqa: E402
import harmoniza as H  # noqa: E402
import susie_rss as S  # noqa: E402
from fontes_qtl import REGIAO_B37, OFFSET_B38_B37, datasets, ler_eqtl  # noqa: E402
from gwas_fonte import carregar_regiao  # noqa: E402
from coloc_susie_stx6 import ler_ld  # noqa: E402

N_GWAS = 17_679
LIDER = 180_961_245
CONJ = {  # dataset: (rótulo, n do metadata r8, commit 7a5b65b)
    "QTD000075": ("cérebro CommonMind DLPFC", 586),
    "QTD000434": ("cérebro ROSMAP DLPFC", 560),
    "QTD000051": ("cérebro BrainSeq DLPFC", 479),
    "QTD000081": ("Fairfax monócito repouso", 420),
    "QTD000083": ("Fairfax monócito LPS 2 h", 256),
    "QTD000082": ("Fairfax monócito IFNγ 24 h", 370),
    "QTD000379": ("Nedelec macrófago Listeria", 163),
    "QTD000389": ("Nedelec macrófago Salmonella", 167),
}


def ler_arquivo(p):
    return [(int(f[0]), f[1], f[2], f[3], float(f[4]), float(f[5]), float(f[6]), float(f[7]))
            for f in (linha.split("\t") for linha in Path(p).read_text().splitlines())]


def resumo_cs(fit, chaves):
    out = []
    for l, cs in zip(fit["sets"]["cs_index"], fit["sets"]["cs"]):
        top = max(cs, key=lambda j: fit["alpha"][l][j])
        out.append((chaves[top][0], len(cs), any(chaves[j][0] == LIDER for j in cs)))
    return out


def main():
    ld = ler_ld()
    gw = H.indexar_gwas(carregar_regiao("1", *REGIAO_B37))
    cer = {r["dataset_id"]: r for r in datasets("ge")}
    arqs = {f.name.split("_")[1]: f for d in sys.argv[1:] for f in Path(d).glob("eqtl_QTD*_stx6.tsv")}
    print("conjunto\tn_var\tCS_GWAS(lead_b37,tam,contém_líder)\tCS_eQTL(lead_b37,tam,contém_líder)\t"
          "pares(PP.H3,PP.H4,hit_GWAS,hit_eQTL)\tPP.H4_ABF_mesmas_variantes\tlambda_LD_GWAS\tlambda_LD_eQTL")
    fmt = lambda cs: ";".join(f"{a},{b},{'sim' if c else 'não'}" for a, b, c in cs) or "nenhum"  # noqa: E731
    for q, (rot, n) in CONJ.items():
        linhas = ler_eqtl(cer[q]) if q in cer else ler_arquivo(arqs[q])
        var, _ = H.deduplicar(linhas)
        pares, _ = H.casar_com_gwas(var, gw, OFFSET_B38_B37)
        pares = [p for p in pares if (p["pos"], p["ref"], p["alt"]) in ld]
        chaves = [(p["pos"], p["ref"], p["alt"]) for p in pares]
        R = S.ld_de_dosagens([ld[k] for k in chaves])
        z1 = [p["beta_gwas"] / p["se_gwas"] for p in pares]
        z2 = [p["qtl"]["beta"] / p["qtl"]["se"] for p in pares]
        f1, f2 = S.run_susie(z1, R, N_GWAS), S.run_susie(z2, R, n)
        cc = S.coloc_susie(f1, f2, 1e-4, 1e-4, 5e-6)
        abf = C.coloc([(p["beta_gwas"], p["se_gwas"]) for p in pares],
                      [(p["qtl"]["beta"], p["qtl"]["se"]) for p in pares], "cc", "quant", sdY2=1.0, priors=(1e-4, 1e-4, 5e-6))["pp"][4]
        prs = ";".join(f"{r['pp'][3]:.3f},{r['pp'][4]:.3f},{chaves[r['hit1']][0]},{chaves[r['hit2']][0]}"
                       for r in cc) or "—"
        autos = S.autodecomposicao(R)
        l1, l2 = S.estimar_s_rss(z1, autos, N_GWAS), S.estimar_s_rss(z2, autos, n)
        print(f"{q} {rot}\t{len(chaves)}\t{fmt(resumo_cs(f1, chaves))}\t{fmt(resumo_cs(f2, chaves))}\t"
              f"{prs}\t{abf:.3f}\t{l1:.3f}\t{l2:.3f}", flush=True)


if __name__ == "__main__":
    main()
