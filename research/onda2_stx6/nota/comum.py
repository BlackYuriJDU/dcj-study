"""Entrada comum das análises A–D da nota STX6 × mieloides (PLANO.md).

Mesma harmonização, offset e LD de E4b (`../scripts/coloc_susie_estimulados.py`): pares eQTL × GWAS
casados pelos dois alelos, restritos às variantes com genótipo no painel de 503 europeus do 1000G.
Tudo orientado para o ALT do eQTL; `risco` dá o sinal que leva ao alelo de risco do GWAS em cada variante."""
import math
import sys
from pathlib import Path

AQUI = Path(__file__).resolve().parent
RAIZ = AQUI.parents[2]
sys.path.insert(0, str(RAIZ / "pipeline" / "lib"))
sys.path.insert(0, str(RAIZ / "pipeline" / "scripts"))
import harmoniza as H  # noqa: E402
import susie_rss as S  # noqa: E402
from fontes_qtl import REGIAO_B37, OFFSET_B38_B37, datasets, ler_eqtl  # noqa: E402
from gwas_fonte import carregar_regiao  # noqa: E402
from coloc_susie_stx6 import ler_ld  # noqa: E402

N_GWAS = 17_679
LIDER = 180_961_245
DIRS = [AQUI.parent / "dados", AQUI.parent / "dados_estimulados"]
# dataset: (estudo, rótulo, estado, n do metadata r8) — n como em ../scripts/obter_eqtl_mieloide.py
CONJ = {
    "QTD000075": ("CommonMind", "cérebro DLPFC", "cérebro", 586),
    "QTD000434": ("ROSMAP", "cérebro DLPFC", "cérebro", 560),
    "QTD000051": ("BrainSeq", "cérebro DLPFC", "cérebro", 479),
    "QTD000021": ("BLUEPRINT", "monócito", "naive", 191),
    "QTD000409": ("Quach", "monócito", "naive", 200),
    "QTD000609": ("OneK1K", "monócito CD14", "naive", 560),
    "QTD000603": ("Perez", "monócito clássico", "naive", 165),
    "QTD000001": ("Alasoo", "macrófago", "naive", 84),
    "QTD000384": ("Nedelec", "macrófago", "naive", 163),
    "QTD000559": ("Young", "micróglia", "naive", 104),
    "QTD000081": ("Fairfax", "monócito", "naive", 420),
    "QTD000082": ("Fairfax", "monócito IFNγ 24 h", "estimulado", 370),
    "QTD000083": ("Fairfax", "monócito LPS 2 h", "estimulado", 256),
    "QTD000084": ("Fairfax", "monócito LPS 24 h", "estimulado", 325),
    "QTD000414": ("Quach", "monócito LPS 6 h", "estimulado", 184),
    "QTD000379": ("Nedelec", "macrófago Listeria", "estimulado", 163),
    "QTD000389": ("Nedelec", "macrófago Salmonella", "estimulado", 167),
    "QTD000006": ("Alasoo", "macrófago IFNγ", "estimulado", 84),
    "QTD000011": ("Alasoo", "macrófago Salmonella", "estimulado", 84),
}
# OneK1K CD16 (QTD000610) não tem pares de STX6 na janela (E4b) e fica fora.


def ler_arquivo(p):
    return [(int(f[0]), f[1], f[2], f[3], float(f[4]), float(f[5]), float(f[6]), float(f[7]))
            for f in (linha.split("\t") for linha in Path(p).read_text().splitlines())]


_GW = None
_LD = None


def gwas():
    global _GW
    if _GW is None:
        _GW = H.indexar_gwas(carregar_regiao("1", *REGIAO_B37))
    return _GW


def painel():
    global _LD
    if _LD is None:
        _LD = ler_ld()
    return _LD


def carregar(q):
    """Devolve dict: chaves [(pos_b37, ref, alt)], rsid, bg/sg (GWAS no ALT), be/se (eQTL no ALT),
    z1, z2, n, R (lista de listas, LD do painel), i_lider (índice do líder do GWAS ou None)."""
    cer = {r["dataset_id"]: r for r in datasets("ge")}
    if q in cer:
        linhas = ler_eqtl(cer[q])
    else:
        arq = [d / f"eqtl_{q}_stx6.tsv" for d in DIRS if (d / f"eqtl_{q}_stx6.tsv").exists()]
        linhas = ler_arquivo(arq[0])
    var, _ = H.deduplicar(linhas)
    pares, _ = H.casar_com_gwas(var, gwas(), OFFSET_B38_B37)
    ld = painel()
    pares = [p for p in pares if (p["pos"], p["ref"], p["alt"]) in ld]
    chaves = [(p["pos"], p["ref"], p["alt"]) for p in pares]
    d = {
        "q": q, "chaves": chaves, "rsid": [p["qtl"]["rsids"][0] for p in pares],
        "bg": [p["beta_gwas"] for p in pares], "sg": [p["se_gwas"] for p in pares],
        "be": [p["qtl"]["beta"] for p in pares], "se": [p["qtl"]["se"] for p in pares],
        "n": CONJ[q][3], "R": S.ld_de_dosagens([ld[k] for k in chaves]),
    }
    d["z1"] = [b / s for b, s in zip(d["bg"], d["sg"])]
    d["z2"] = [b / s for b, s in zip(d["be"], d["se"])]
    d["i_lider"] = next((i for i, k in enumerate(chaves) if k[0] == LIDER), None)
    return d


def rotulo(q):
    e, r, _, _ = CONJ[q]
    return f"{e} {r}"


def condicional(z, R, j, l):
    """z da variante j condicionado à variante l (uma variante por vez, estatística resumida):
    (z_j − r·z_l)/√(1 − r²). Devolve (z_cond, r); None quando |r| > 0,95 (LD quase perfeito)."""
    r = R[j][l]
    if abs(r) > 0.95:
        return None, r
    return (z[j] - r * z[l]) / math.sqrt(1.0 - r * r), r


def z_interacao(b1, s1, b0, s0, rho):
    """Diferença de efeito entre condições do mesmo estudo, com correlação rho dos erros."""
    v = s1 * s1 + s0 * s0 - 2.0 * rho * s1 * s0
    if v <= 0:
        raise ValueError("variância não positiva: rho grande demais para estes EP")
    return (b1 - b0) / math.sqrt(v)
