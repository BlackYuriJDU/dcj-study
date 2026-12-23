# -*- coding: utf-8 -*-
"""test_corpus_gates.py — os gates do corpus (Node) recusam o que devem recusar.

Cada teste copia o repositório para um diretório temporário e roda os .mjs
lá, de modo que nada no corpus real é alterado. Node é exigido (o CI já roda
`node corpus/validation/validate.mjs`); sem Node o teste falha, não pula.
"""
import json
import shutil
import subprocess
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
IGNORAR = shutil.ignore_patterns(".git", ".venv", "__pycache__", "*.tsv.gz",
                                 "*.part", ".pytest_cache")


def _copia(tmp_path):
    destino = tmp_path / "repo"
    shutil.copytree(BASE, destino, ignore=IGNORAR)
    return destino


def _node(repo, *args):
    return subprocess.run(["node", *args], cwd=repo, capture_output=True,
                          text=True, timeout=120)


def test_copia_limpa_valida():
    """Controle: a cópia sem alteração passa nos dois gates."""
    import tempfile
    with tempfile.TemporaryDirectory() as d:
        repo = _copia(Path(d))
        validation = _node(repo, "corpus/validation/validate.mjs")
        assert validation.returncode == 0, validation.stdout
        release = _node(repo, "corpus/validation/make_release.mjs", "--check")
        assert release.returncode == 0, release.stdout


def test_chave_privada_em_arquivo_sem_extensao_de_texto(tmp_path):
    """Issue #6 (validate.mjs:355): a busca por chave privada só olhava
    arquivos .md/.json/...; um .pem ou .key passava."""
    repo = _copia(tmp_path)
    (repo / "corpus" / "deploy.pem").write_text(
        "-----BEGIN OPENSSH PRIVATE KEY-----\nAAAA\n-----END OPENSSH PRIVATE KEY-----\n")
    r = _node(repo, "corpus/validation/validate.mjs")
    assert r.returncode == 1
    assert "private key in corpus/deploy.pem" in r.stdout


def test_aprovacao_cai_quando_o_conteudo_muda(tmp_path):
    """Issue #6 (make_release.mjs:87): regerar o manifesto com arquivos
    mudados preservava approved_by/approved_at, estendendo a aprovação a um
    conteúdo que ninguém aprovou."""
    repo = _copia(tmp_path)
    manifesto = repo / "corpus" / "releases" / "corpus-v0.1.json"
    m = json.loads(manifesto.read_text(encoding="utf-8"))
    m["approved_by"], m["approved_at"] = "revisor", "2026-12-01"
    manifesto.write_text(json.dumps(m, indent=2) + "\n", encoding="utf-8")
    # sem mudança de conteúdo, a aprovação fica
    assert _node(repo, "corpus/validation/make_release.mjs").returncode == 0
    m = json.loads(manifesto.read_text(encoding="utf-8"))
    assert m["approved_by"] == "revisor"
    # com mudança, cai
    alvo = repo / "corpus" / "numbers.json"
    alvo.write_text(alvo.read_text(encoding="utf-8") + "\n", encoding="utf-8")
    r = _node(repo, "corpus/validation/make_release.mjs")
    assert r.returncode == 0
    m = json.loads(manifesto.read_text(encoding="utf-8"))
    assert m["approved_by"] is None and m["approved_at"] is None
    assert "aprovação" in r.stdout


def _troca_numero(repo, numero, novo, na_evidencia):
    """Troca o valor em numbers.json, no finding e, se pedido, na evidência (o caminho de um erro coerente entre arquivos)."""
    p = repo / "corpus" / "numbers.json"
    d = json.loads(p.read_text(encoding="utf-8"))
    n = next(x for x in d["numbers"] if x["number_id"] == numero)
    velho, n["value"] = n["value"], novo
    p.write_text(json.dumps(d, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    for f in (repo / "corpus" / "findings").glob("*.md"):
        f.write_text(f.read_text(encoding="utf-8").replace(f"| `{numero}` | {velho} |", f"| `{numero}` | {novo} |"), encoding="utf-8")
    if na_evidencia:
        e = repo / "corpus" / "evidence" / "evidence.jsonl"
        linhas = [json.loads(l) for l in e.read_text(encoding="utf-8").splitlines()]
        for l in linhas:
            if l["evidence_id"] == n["evidence_id"]:
                l["value"] = l["value"].replace(velho, novo)
        e.write_text("\n".join(json.dumps(l, ensure_ascii=False) for l in linhas) + "\n", encoding="utf-8")


def test_numero_diferente_da_evidencia_ou_da_fonte_nao_passa(tmp_path):
    """Até 23/12/2026, trocar 98.1 por 12.3 em numbers.json e nos findings passava em `make corpus`."""
    numero = "dcj-gwas:finemap:STX6_posterior"
    a = _copia(tmp_path / "a")
    _troca_numero(a, numero, "12.3", na_evidencia=False)
    r = _node(a, "corpus/validation/validate.mjs")
    assert r.returncode == 1 and f"{numero}: value 12.3 not in evidence value" in r.stdout
    b = _copia(tmp_path / "b")
    _troca_numero(b, numero, "12.3", na_evidencia=True)
    r = _node(b, "corpus/validation/validate.mjs")
    assert r.returncode == 1 and f"{numero}: value 12.3 not at pipeline/reports/relatorio_finemap_loci.md" in r.stdout


def test_so_dois_numeros_sao_derivados():
    """`derived` dispensa a conferência com a linha da fonte: cada uso novo tem de ser visto por alguém."""
    linhas = (BASE / "corpus/evidence/evidence.jsonl").read_text(encoding="utf-8").splitlines()
    assert {d["evidence_id"] for d in map(json.loads, linhas) if d.get("derived")} == {
        "gse140069:cohort:n", "sangue-metilacao:mapa:sobreviventes_chip"}
