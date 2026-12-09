"""Figuras do preprint: o PDF precisa trazê-las, e o texto delas, em inglês.

Até a v0.5.0 o PDF não tinha nenhuma figura (só os nomes dos arquivos no
rodapé), os rótulos estavam em português e a linha tracejada dos volcanos
ficava em p = 0,05 nominal enquanto a cor marcava FDR < 0,05.
"""
import re
from pathlib import Path

RAIZ = Path(__file__).resolve().parents[1]
MD = RAIZ / "preprint" / "manuscrito_preprint.md"
PDF = RAIZ / "preprint" / "manuscrito_preprint.pdf"
FIGURA = re.compile(r"^!\[(.+)\]\((.+)\)$", re.M)


def _figuras():
    return FIGURA.findall(MD.read_text(encoding="utf-8"))


def test_manuscrito_cita_as_figuras_numeradas():
    figs = _figuras()
    assert len(figs) == 3
    for i, (legenda, caminho) in enumerate(figs, 1):
        assert legenda.startswith(f"**Figure {i}.**")
        assert (RAIZ / caminho).is_file(), caminho


def test_pdf_embute_as_figuras():
    dados = PDF.read_bytes()
    # cada PNG vira ao menos um XObject de imagem (mais a máscara, se tem alfa)
    assert len(re.findall(rb"/Subtype\s*/Image", dados)) >= len(_figuras())


def test_rotulos_das_figuras_em_ingles():
    src = (RAIZ / "pipeline" / "scripts" / "gera_figuras.py").read_text(encoding="utf-8")
    textos = re.findall(r'"([^"\n]*)"', src)
    for proibido in ("média", "controle", "(real)", "expressão", "sangue", "Córtex"):
        assert not any(proibido in t for t in textos), proibido


def test_linha_do_volcano_no_limiar_do_fdr():
    import importlib.util
    spec = importlib.util.spec_from_file_location(
        "gf_lim", RAIZ / "pipeline" / "scripts" / "gera_figuras.py")
    src = spec.loader.get_source("gf_lim")
    # só a função pura; importar o módulo inteiro rodaria as análises
    ns = {}
    bloco = src[src.index("def p_limiar_fdr"):src.index("def volcano")]
    exec(bloco, ns)
    pares = [("a", 1.0, 0.001), ("b", -1.0, 0.02), ("c", 0.5, 0.04)]
    q = {"a": 0.003, "b": 0.03, "c": 0.06}
    assert ns["p_limiar_fdr"](pares, q) == 0.02
    assert ns["p_limiar_fdr"](pares, {}) is None
