"""Fine-mapping (pipeline/scripts/finemap_ld.py): a massa do STX6 é recalculada por outra rota, sem rede e sem o script.

Até 23/12/2026 a suíte exigia a string "90.5%", que estava errada (CORRECOES.md). Aqui o valor sai dos dados: β e EP do GWAS
(stx6_crosscheck_input.tsv), fator de Wakefield escrito neste arquivo e r² calculado das dosagens de 503 europeus do 1000G."""
import csv
import json
import math
import re
import sys
from pathlib import Path

import numpy as np
import pytest

RAIZ = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(RAIZ / "pipeline" / "scripts"))
REL = RAIZ / "pipeline" / "reports"
LIDER, JANELA = 180_961_245, (180_900_000, 181_000_000)


def _locus(nome, arquivo):
    return re.search(rf"## Locus {nome} .*?(?=\n## )", (REL / arquivo).read_text(encoding="utf-8"), re.S).group(0)


def _massa(bloco, limiar):
    return float(re.search(rf"r²≥{re.escape(limiar)}: ([\d.]+)%", bloco).group(1))


@pytest.fixture(scope="module")
def recalculo():
    """(massa r² ≥ 0,8; massa r² ≥ 0,5) nas 40 variantes de menor p da janela, em %."""
    from coloc_susie_stx6 import ler_ld
    ld = {k[0]: np.array(v, float) for k, v in ler_ld().items()}
    with open(RAIZ / "pipeline/data/stx6_crosscheck_input.tsv", encoding="utf-8", newline="") as f:
        v = [(float(r["p_gwas"]), int(r["pos_b37"]), float(r["beta_gwas"]), float(r["se_gwas"]))
             for r in csv.DictReader(f, delimiter="\t") if JANELA[0] <= int(r["pos_b37"]) <= JANELA[1]]
    v = sorted(v)[:40]
    assert v[0][1] == LIDER
    log_bf = []
    for _, _, b, s in v:
        r = 0.04 / (0.04 + s * s)
        log_bf.append(0.5 * math.log(1 - r) + 0.5 * r * (b / s) ** 2)
    w = np.exp(np.array(log_bf) - max(log_bf))
    w /= w.sum()
    r2 = np.array([np.corrcoef(ld[LIDER], ld[x[1]])[0, 1] ** 2 if x[1] in ld else 0.0 for x in v])
    return 100 * w[r2 >= 0.8].sum(), 100 * w[r2 >= 0.5].sum()


def test_massa_do_stx6_por_rota_independente(recalculo):
    assert recalculo[0] == pytest.approx(98.1, abs=0.1)
    for arq in ("relatorio_finemap_loci.md", "relatorio_finemap_loci_EUR.md"):
        b = _locus("STX6", arq)
        assert _massa(b, "0.8") == pytest.approx(recalculo[0], abs=0.15), arq
        assert _massa(b, "0.50") == pytest.approx(recalculo[1], abs=0.15), arq


def test_massa_do_cluster_e_a_soma_da_tabela_no_gal3st1():
    """O líder está no painel e as duas variantes do sinal somam a massa toda."""
    for arq in ("relatorio_finemap_loci.md", "relatorio_finemap_loci_EUR.md"):
        b = _locus("GAL3ST1", arq)
        assert "rs2267158" in b.splitlines()[0] and "âncora" in b.split("| 30,950,360 |")[1].splitlines()[0]
        linhas = [[c.strip() for c in l.strip("|").split("|")] for l in b.splitlines() if l.startswith("| 30,")]
        massa = sum(float(l[-1].rstrip("%")) for l in linhas if l[5] == "âncora" or float(l[5].removeprefix("r²=")) >= 0.8)
        assert massa == pytest.approx(_massa(b, "0.8"), abs=0.2) and massa > 99


def test_textos_citam_o_valor_recalculado(recalculo):
    ponto = f"{recalculo[0]:.1f}%"
    alvos = {"README.md": ponto, "README.es.md": ponto, "docs/en/scientists.md": ponto, "docs/es/cientificos.md": ponto,
             "README.pt-BR.md": ponto.replace(".", ","), "docs/pt-BR/cientistas.md": ponto.replace(".", ",")}
    for arq, valor in alvos.items():
        linha = next(l for l in (RAIZ / arq).read_text(encoding="utf-8").splitlines() if re.search(r"^\| [^|]*STX6[^|]*\|", l) and "ine-mapping" in l)
        assert valor in linha, arq
    num = {n["number_id"]: n["value"] for n in json.load(open(RAIZ / "corpus/numbers.json", encoding="utf-8"))["numbers"]}
    assert num["dcj-gwas:finemap:STX6_posterior"] == ponto.rstrip("%")
    assert float(num["dcj-gwas:finemap:GAL3ST1_posterior"]) == _massa(_locus("GAL3ST1", "relatorio_finemap_loci.md"), "0.8")
