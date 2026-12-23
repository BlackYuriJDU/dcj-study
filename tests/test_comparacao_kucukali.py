"""Protege research/comparacao_kucukali_2025/: os números daqui saem de arquivos versionados, sem o GWAS, e o texto segue a tabela."""
import csv
import importlib.util
import re
from pathlib import Path

import pytest

RAIZ = Path(__file__).resolve().parents[1]
D = RAIZ / "research" / "comparacao_kucukali_2025"
spec = importlib.util.spec_from_file_location("kucukali", D / "scripts" / "comparar.py")
K = importlib.util.module_from_spec(spec)
spec.loader.exec_module(K)


def _tsv(p):
    with open(p, encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


RES = {r["item"]: r for r in _tsv(D / "resultados" / "comparacao.tsv")}


def test_stx6_recalculado_da_entrada_versionada():
    v = [{"pos": int(r["pos_b37"]), "beta": float(r["beta_gwas"]), "se": float(r["se_gwas"])}
         for r in _tsv(RAIZ / "pipeline/data/stx6_crosscheck_input.tsv") if 180_900_000 <= int(r["pos_b37"]) <= 181_000_000]
    pp, n = K.finemap(v)
    assert n == int(RES["STX6: tamanho do conjunto credível de 95%"]["repositorio"]) == 22
    assert 100 * pp[0][0] == pytest.approx(float(RES["STX6: maior probabilidade posterior (%)"]["repositorio"]), abs=0.15)
    import sys

    import numpy as np
    sys.path.insert(0, str(RAIZ / "pipeline" / "scripts"))
    from coloc_susie_stx6 import ler_ld
    ld = {k[0]: np.array(x, float) for k, x in ler_ld().items()}
    assert all(np.corrcoef(ld[180_961_245], ld[p])[0, 1] ** 2 >= 0.8 for _, p in pp[:n])      # "têm todas r² ≥ 0,8 com o líder"


@pytest.mark.parametrize("arquivo", ["relatorio_finemap_loci.md", "relatorio_finemap_loci_EUR.md"])
def test_gal3st1_e_prnp_batem_com_o_relatorio_de_finemapping(arquivo):
    rel = (RAIZ / "pipeline/reports" / arquivo).read_text(encoding="utf-8")
    pp = {int(p.replace(",", "")): float(x) for p, x in re.findall(r"^\| ([\d,]+) \| [ACGT]+>.*\| ([\d.]+)% \|$", rel, re.M)}
    for item, pos in (("GAL3ST1: probabilidade de rs2267158 (%)", 30_950_360), ("GAL3ST1: probabilidade de rs2267161 (%)", 30_953_295),
                      ("PRNP: maior probabilidade posterior (%)", 4_672_307)):
        assert pp[pos] == pytest.approx(float(RES[item]["repositorio"]), abs=0.05), item
    prnp = sorted((x for p, x in pp.items() if 4_600_000 <= p <= 4_700_000), reverse=True)
    assert sum(prnp[:4]) > 95 > sum(prnp[:3])


def test_texto_segue_a_tabela():
    rel, fin = (D / "RELATORIO.md").read_text(encoding="utf-8"), (RAIZ / "FINDINGS.md").read_text(encoding="utf-8")
    for r in RES.values():
        assert f"| {r['item']} | {r['artigo'].replace('.', ',')} | {r['repositorio'].replace('.', ',')} | {r['bate']} |" in rel
    art = {r["item"]: r for r in _tsv(D / "dados" / "artigo.tsv")}
    assert set(art) == set(RES)
    nao = [i for i, r in RES.items() if r["bate"] == "não"]
    assert nao == ["STX6 × GTEx córtex frontal: PP.H4 (%)"] and len(RES) == 13
    assert "Batem 12 dos 13" in rel and "12 of 13" in fin


def test_gtex_frontal_nao_se_explica_pelo_sdy():
    """0,70 com sdY = 1 e 0,61 com o estimado (n 175 do GTEx v8), sem o GWAS completo."""
    gwas = {(int(r["pos_b37"]), r["ref"], r["alt"]): (float(r["beta_gwas"]), float(r["se_gwas"]))
            for r in _tsv(RAIZ / "pipeline/data/stx6_crosscheck_input.tsv")}
    reg = next(r for r in K.F.datasets("ge") if r["dataset_id"] == "QTD000176")
    var, _ = K.H.deduplicar(K.F.ler_eqtl(reg))
    sd = K.C.estimar_sdY([v["se"] for v in var.values()], [v["maf"] for v in var.values()], 175)
    pares = [(gwas[k], (v["beta"], v["se"])) for (p, a, b), v in var.items() if (k := (p + K.F.OFFSET_B38_B37, a, b)) in gwas]
    h4 = [K.C.coloc([x for x, _ in pares], [y for _, y in pares], "cc", "quant", sdY2=s)["pp"][4] for s in (1.0, sd)]
    assert h4 == pytest.approx([0.702, 0.606], abs=0.01)
    assert "70,2%" in (D / "RELATORIO.md").read_text(encoding="utf-8") and "60,6%" in (D / "RELATORIO.md").read_text(encoding="utf-8")
