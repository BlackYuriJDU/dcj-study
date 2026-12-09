"""Issue #14: poder do GWAS chinês de sCJD para os efeitos europeus.

Valores de referência de uma implementação independente (NumPy/SciPy, fora
do repositório), com OR = exp(beta) com sinal e a frequência do alelo de
efeito: STX6 0,173 (f 0,42) e 0,178 (f 0,58); GAL3ST1 0,148 a 0,217 (f 0,2 a
0,8); com encolhimento de 30%, 0,098 a 0,130."""
import sys
from pathlib import Path

import pytest

RAIZ = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(RAIZ / "pipeline" / "scripts"))
import ancestralidade_eas as E  # noqa: E402


@pytest.mark.parametrize("beta,f,ref,ref_enc", [
    (-0.149, 0.419624, 0.173, 0.110), (-0.149, 0.580376, 0.178, 0.111),
    (-0.169, 0.2, 0.148, 0.098), (-0.169, 0.3, 0.183, 0.115),
    (-0.169, 0.4, 0.206, 0.126), (-0.169, 0.5, 0.217, 0.130),
    (-0.169, 0.6, 0.214, 0.128), (-0.169, 0.7, 0.196, 0.119),
    (-0.169, 0.8, 0.163, 0.103)])
def test_poder_com_sinal(beta, f, ref, ref_enc):
    assert E.poder(beta, f)[1] == pytest.approx(ref, abs=5e-4)
    assert E.poder(0.7 * beta, f)[1] == pytest.approx(ref_enc, abs=5e-4)


def test_sinal_do_or_importa():
    """O alelo de efeito protetor (OR < 1) com f = 0,2 não tem o mesmo poder
    que o alelo de risco com f = 0,2: a versão antiga usava |beta|."""
    assert E.poder(-0.169, 0.2)[1] != pytest.approx(E.poder(0.169, 0.2)[1], abs=1e-3)


def test_relatorio_e_o_que_o_script_gera(tmp_path, monkeypatch):
    import re
    monkeypatch.setattr(E, "REPORTS", tmp_path)
    E.main()
    sem_data = lambda t: re.sub(r"em \d{4}-\d{2}-\d{2}\.", "em DATA.", t)
    gerado = (tmp_path / "relatorio_gwas_chines.md").read_text(encoding="utf-8")
    versionado = (RAIZ / "pipeline" / "reports" / "relatorio_gwas_chines.md").read_text(encoding="utf-8")
    assert sem_data(gerado) == sem_data(versionado)
    assert "GVP000095" in gerado
    assert "ainda não foram verificados" in gerado
    assert "não traz declaração de depósito" not in gerado


@pytest.mark.parametrize("arq", ["docs/pt-BR/cientistas.md", "docs/en/scientists.md",
                                 "docs/es/cientificos.md"])
def test_faixa_de_poder_nas_docs_e_a_calculada(arq):
    """A faixa citada nas docs sai do cálculo (CodeRabbit, PR #19)."""
    pws = [pw for *_, pw, _ in E.linhas_de_poder()]
    lo, hi = f"{min(pws):.2f}", f"{max(pws):.2f}"
    txt = (RAIZ / arq).read_text(encoding="utf-8").replace(",", ".")
    assert f"{lo}–{hi}" in txt or f"{lo} a {hi}" in txt or f"{lo} to {hi}" in txt \
        or f"{lo} y {hi}" in txt, (arq, lo, hi)
