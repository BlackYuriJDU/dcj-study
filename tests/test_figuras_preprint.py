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
        # relativo ao manuscrito, como um leitor de Markdown resolve
        assert (MD.parent / caminho).resolve().is_file(), caminho


def _imagens_de_figura(dados: bytes) -> set:
    """Objetos de imagem do PDF que não são máscara de transparência
    (/SMask) de outra imagem: um PNG com alfa vira imagem + máscara, e uma
    máscara pode ser partilhada por duas figuras."""
    imagens, atual = set(), None
    for m in re.finditer(rb"(\d+) 0 obj|/Subtype\s*/Image", dados):
        if m.group(1):
            atual = int(m.group(1))
        elif atual is not None:
            imagens.add(atual)
    mascaras = {int(x) for x in re.findall(rb"/SMask\s+(\d+)\s+0\s+R", dados)}
    return imagens - mascaras


def test_pdf_embute_as_figuras():
    assert len(_imagens_de_figura(PDF.read_bytes())) == len(_figuras()) == 3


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
