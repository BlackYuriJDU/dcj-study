# -*- coding: utf-8 -*-
"""test_metadados_citacao.py — CITATION.cff, .zenodo.json e manuscrito não divergem.

Com `.zenodo.json` presente, o Zenodo ignora o CITATION.cff ao arquivar uma
release do GitHub. Os dois arquivos precisam dizer a mesma coisa (título,
versão, autores, licença, data), e a versão/data precisam bater com o
cabeçalho do manuscrito. Sem este teste, nada impede que um deles envelheça.
"""
import json
import re
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]


def _ler(rel: str) -> str:
    p = BASE / rel
    assert p.exists(), f"arquivo ausente: {rel}"
    return p.read_text(encoding="utf-8")


def _escalar(v: str) -> str:
    v = v.strip()
    if len(v) >= 2 and v[0] == v[-1] and v[0] in "\"'":
        v = v[1:-1]
    return v


def _cff() -> dict:
    """Leitor mínimo do CITATION.cff: escalares de topo e a lista `authors`."""
    dados, autores, atual, em_autores = {}, [], None, False
    for linha in _ler("CITATION.cff").splitlines():
        if not linha.strip() or linha.lstrip().startswith("#"):
            continue
        if not linha.startswith(" "):
            em_autores = linha.startswith("authors:")
            if ":" in linha and not em_autores:
                k, v = linha.split(":", 1)
                if v.strip():
                    dados[k.strip()] = _escalar(v)
            continue
        if em_autores:
            m = re.match(r"\s*(-\s+)?([\w-]+):\s*(.*)", linha)
            if m:
                if m.group(1):
                    atual = {}
                    autores.append(atual)
                atual[m.group(2)] = _escalar(m.group(3))
    dados["authors"] = autores
    return dados


def _zenodo() -> dict:
    return json.loads(_ler(".zenodo.json"))


def _cabecalho_manuscrito():
    m = re.search(r"Preprint draft (v[\d.]+) — (\d{4}-\d{2}-\d{2})",
                  _ler("preprint/manuscrito_preprint.md"))
    assert m, "cabeçalho do manuscrito sem 'Preprint draft vX — AAAA-MM-DD'"
    return m.group(1), m.group(2)


def test_titulo_igual():
    assert _cff()["title"] == _zenodo()["title"]


def test_versao_igual_e_coerente_com_o_manuscrito():
    cff, zen = _cff(), _zenodo()
    assert cff["version"] == zen["version"]
    versao_ms, _ = _cabecalho_manuscrito()
    assert re.fullmatch(r"v\d+\.\d+\.\d+", cff["version"]), cff["version"]
    assert cff["version"].startswith(versao_ms + "."), (
        f"CITATION/.zenodo.json em {cff['version']}, manuscrito em {versao_ms}")


def test_data_igual_nos_tres():
    _, data_ms = _cabecalho_manuscrito()
    assert _cff()["date-released"] == _zenodo()["publication_date"] == data_ms


def test_licenca_igual():
    assert _cff()["license"] == _zenodo()["license"] == "MIT"


def test_autores_iguais_e_na_mesma_ordem():
    cff = [f"{a['family-names']}, {a['given-names']}" for a in _cff()["authors"]]
    zen = [c["name"] for c in _zenodo()["creators"]]
    assert cff and cff == zen
    afil_cff = [a.get("affiliation") for a in _cff()["authors"]]
    afil_zen = [c.get("affiliation") for c in _zenodo()["creators"]]
    assert afil_cff == afil_zen


def test_afiliacao_igual_em_todos_os_textos():
    """Os textos já divergiram; desde 25/12/2026 todos dizem pesquisador independente (CORRECOES.md)."""
    nome, pais = _zenodo()["creators"][0]["affiliation"].split(", ")
    for arquivo in ["REVIEW.md"] + sorted(p.relative_to(BASE).as_posix() for p in (BASE / "preprint").rglob("*.md")
                                          if "ORCID [" in p.read_text(encoding="utf-8")):
        assert f"{nome}, {pais}" in _ler(arquivo), arquivo
    assert nome == "Independent Researcher"
    for arquivo, trecho in (("README.md", nome), ("README.pt-BR.md", "pesquisador independente"),
                            ("README.es.md", "investigador independiente")):
        assert f"· {trecho} ·" in _ler(arquivo), arquivo


def test_orcid_igual_nos_dois():
    """Issue #16: o ORCID do autor aparece no CITATION.cff e no .zenodo.json."""
    cff = [a.get("orcid", "").replace("https://orcid.org/", "") for a in _cff()["authors"]]
    zen = [c.get("orcid", "") for c in _zenodo()["creators"]]
    assert cff == zen
    assert all(re.fullmatch(r"\d{4}-\d{4}-\d{4}-\d{3}[\dX]", o) for o in zen), zen


def test_zenodo_tipo_e_descricao_sem_alegacoes_retiradas():
    zen = _zenodo()
    assert zen["upload_type"] == "software"
    for retirada in ("exact replication", "Pure standard-library Python"):
        assert retirada not in zen["description"], retirada
        assert retirada not in _cff().get("abstract", ""), retirada


def test_doi_conceito_e_nao_o_da_v04():
    """O CITATION aponta o DOI-conceito (sempre a versão mais recente), não o
    DOI da v0.4 (23173672), cujo manuscrito tem a conclusão errada sobre STX6."""
    txt = _ler("CITATION.cff")
    assert "10.5281/zenodo.23173672" not in txt
    assert "10.5281/zenodo.22164909" in txt


def test_zenodo_descreve_a_versao_que_sai():
    """A descrição e a nota de correção do manuscrito falam da versão do CITATION.cff, não da anterior."""
    versao = _cff()["version"]
    assert _zenodo()["description"].startswith(f"<p>{versao} "), versao
    ms = _ler("preprint/manuscrito_preprint.md")
    assert f"**Correction notice ({versao}).**" in ms
    assert f"(release `{versao}`;" in ms


def test_contagem_de_conferencias_cegas():
    """READMEs, FINDINGS, REVIEW e o índice de verificacao/ dizem quantas conferências cegas já voltaram com resultado."""
    # pacote preparado e ainda não rodado tem resultados/ só com o .gitkeep: não conta
    n = sum(1 for p in (BASE / "verificacao").glob("[0-9][0-9]-*")
            if any(a.name != ".gitkeep" for a in (p / "resultados").glob("*")))
    en, pt, es = {8: ("eight", "oito", "ocho"), 9: ("nine", "nove", "nueve"), 10: ("ten", "dez", "diez")}[n]
    for arquivo, frase in (
        ("README.md", f"{en} analyses were re-implemented blind"),
        ("REVIEW.md", f"{en} analyses were re-implemented blind"),
        ("README.pt-BR.md", f"{pt} análises foram refeitas às cegas"),
        ("README.es.md", f"{es} análisis fueron rehechos a ciegas"),
        ("FINDINGS.md", f"{en.capitalize()} analyses were re-implemented blind"),
        ("verificacao/README.md", f"{en.capitalize()} analyses from this repository were re-done from scratch"),
    ):
        assert re.search(r"(?<![^\W_])(?<!-)" + re.escape(frase), _ler(arquivo)), f"{arquivo}: esperado '{frase}'"
