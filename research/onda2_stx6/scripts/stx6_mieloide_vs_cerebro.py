"""E4b: o sinal de sCJD em STX6 (1q25) colocaliza com eQTL de STX6 em células mieloides, e com que
sinal, comparado com o cérebro? Mesmo pipeline do repositório (pipeline/lib: harmonização pelos dois
alelos, offset b38->b37 constante validado para STX6, coloc ABF com priors padrão).
Para cada conjunto: PP.H3, PP.H4, SNP de maior SNP.PP.H4, z do eQTL no líder do GWAS (alelo de risco)
e sensibilidade a p12 = 5e-6.  Uso: python3 -I stx6_mieloide_vs_cerebro.py dados/ [dados_estimulados/]"""
import sys
from pathlib import Path
RAIZ = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(RAIZ / "pipeline" / "lib"))
import coloc_abf as C, harmoniza as H
from fontes_qtl import REGIAO_B37, OFFSET_B38_B37, datasets, ler_eqtl
from gwas_fonte import carregar_regiao

def ler_arquivo(p):
    out = []
    for l in Path(p).read_text().splitlines():
        f = l.split("\t")
        out.append((int(f[0]), f[1], f[2], f[3], float(f[4]), float(f[5]), float(f[6]), float(f[7])))
    return out

gw = H.indexar_gwas(carregar_regiao("1", *REGIAO_B37))
lider = min((r for v in gw.values() for r in v), key=lambda r: r["p"])
print(f"líder do GWAS na janela: b37 {lider['pos']} efeito={lider['efeito']} outro={lider['outro']} "
      f"beta={lider['beta']:.3f} p={lider['p']:.2e}")
conj = [(r["dataset_id"], f"cérebro: {r['rotulo']}", r["n_amostras"], ler_eqtl(r)) for r in datasets("ge")]
dirs = [Path(a) for a in sys.argv[1:]]
ROT = {"QTD000021": "BLUEPRINT monócito", "QTD000409": "Quach monócito", "QTD000609": "OneK1K CD14",
       "QTD000610": "OneK1K CD16", "QTD000603": "Perez monócito clássico", "QTD000001": "Alasoo macrófago",
       "QTD000384": "Nedelec macrófago", "QTD000559": "Young micróglia",
       "QTD000081": "Fairfax monócito naive", "QTD000082": "Fairfax monócito IFNg 24h",
       "QTD000083": "Fairfax monócito LPS 2h", "QTD000084": "Fairfax monócito LPS 24h",
       "QTD000414": "Quach monócito LPS 6h", "QTD000379": "Nedelec macrófago Listeria",
       "QTD000389": "Nedelec macrófago Salmonella", "QTD000006": "Alasoo macrófago IFNg",
       "QTD000011": "Alasoo macrófago Salmonella"}
for f in sorted(x for d in dirs for x in d.glob("eqtl_QTD*_stx6.tsv")):
    q = f.name.split("_")[1]
    conj.append((q, f"mieloide: {ROT[q]}", None, ler_arquivo(f)))
print("conjunto\tn_var\tPP.H3\tPP.H4\tPP.H4(p12=5e-6)\tlider_eQTL(rsid,z)\tz_eQTL_no_lider_GWAS(alelo_risco)\tSNP_top_H4(rsid,PP)")
for q, rot, n, linhas in conj:
    if not linhas:
        print(f"{q} {rot}\t0\t—\t—\t—\tsem pares STX6 na janela\t—\t—"); continue
    var, _ = H.deduplicar(linhas)
    pares, _ = H.casar_com_gwas(var, gw, OFFSET_B38_B37)
    tg = [(p["beta_gwas"], p["se_gwas"]) for p in pares]; te = [(p["qtl"]["beta"], p["qtl"]["se"]) for p in pares]
    res = C.coloc(tg, te, "cc", "quant", sdY2=1.0); pp = res["pp"]
    pp2 = C.coloc(tg, te, "cc", "quant", sdY2=1.0, priors=(1e-4, 1e-4, 5e-6))["pp"]
    il = max(range(len(pares)), key=lambda i: abs(te[i][0]/te[i][1]))
    ih = max(range(len(pares)), key=lambda i: res["snp_pp_h4"][i])
    # z do eQTL no líder do GWAS, orientado para o alelo que aumenta o risco
    zl = "ausente"
    for i, p in enumerate(pares):
        if p["pos"] == lider["pos"]:
            z = te[i][0]/te[i][1]; s = 1 if tg[i][0] > 0 else -1
            zl = f"{s*z:+.2f}"
    print(f"{q} {rot}\t{len(pares)}\t{pp[3]:.3f}\t{pp[4]:.3f}\t{pp2[4]:.3f}\t"
          f"{pares[il]['qtl']['rsids'][0]},{te[il][0]/te[il][1]:+.2f}\t{zl}\t"
          f"{pares[ih]['qtl']['rsids'][0]},{res['snp_pp_h4'][ih]:.2f}")
