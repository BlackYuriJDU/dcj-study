"""Issue #14: poder do GWAS chinês de sCJD para os efeitos europeus.

Valores de referência de uma implementação independente (NumPy/SciPy, fora
do repositório): STX6 z 1,03 / poder 0,178; GAL3ST1 com frequência 0,2–0,5
poder 0,163–0,217; com encolhimento de 30%, 0,111 (STX6) e 0,128 (GAL3ST1,
frequência 0,4)."""
import sys
from pathlib import Path

import pytest

RAIZ = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(RAIZ / "pipeline" / "scripts"))
import ancestralidade_eas as E  # noqa: E402


def test_poder_stx6():
    z, pw = E.poder(-0.149, 0.419624)
    assert z == pytest.approx(1.03, abs=0.005)
    assert pw == pytest.approx(0.178, abs=5e-4)
    assert E.poder(0.7 * -0.149, 0.419624)[1] == pytest.approx(0.111, abs=5e-4)


@pytest.mark.parametrize("f,ref", [(0.2, 0.163), (0.3, 0.196), (0.4, 0.214), (0.5, 0.217)])
def test_poder_gal3st1(f, ref):
    assert E.poder(-0.169, f)[1] == pytest.approx(ref, abs=5e-4)


def test_relatorio_e_o_que_o_script_gera(tmp_path, monkeypatch):
    import re
    monkeypatch.setattr(E, "REPORTS", tmp_path)
    E.main()
    sem_data = lambda t: re.sub(r"em \d{4}-\d{2}-\d{2}\.", "em DATA.", t)
    gerado = (tmp_path / "relatorio_gwas_chines.md").read_text(encoding="utf-8")
    versionado = (RAIZ / "pipeline" / "reports" / "relatorio_gwas_chines.md").read_text(encoding="utf-8")
    assert sem_data(gerado) == sem_data(versionado)
