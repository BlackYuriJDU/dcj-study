"""Os dados do site (site/) acompanham a pesquisa: todo achado do FINDINGS.md tem texto
revisado em inglês e português, e os números desses textos vêm do FINDINGS.md."""

import importlib.util
import json
import re
import subprocess
import threading
from http.server import BaseHTTPRequestHandler, HTTPServer
from pathlib import Path

import pytest

BASE = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("gera_dados", BASE / "site" / "gera_dados.py")
G = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(G)

FINDINGS = (BASE / "FINDINGS.md").read_text(encoding="utf-8")
SOBRESCRITO = str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹⁻−", "0123456789--")


def _textos():
    return json.loads((BASE / "site" / "achados.json").read_text(encoding="utf-8"))


def _numeros(txt, lingua="en"):
    """Números de um texto, na mesma escrita: 2,009 (en) e 2.009 (pt) viram 2009; 0,98 vira 0.98."""
    txt = txt.translate(SOBRESCRITO)
    milhar = r"(?<=\d)\.(?=\d{3}\b)(?<!\b0\.)" if lingua == "pt" else r"(?<=\d),(?=\d{3}\b)"
    txt = re.sub(milhar, "", txt)
    if lingua == "pt":
        txt = txt.replace(",", ".")
    return re.findall(r"\d+(?:\.\d+)?", txt)


def test_todo_achado_tem_texto_revisado_nas_duas_linguas():
    erros = G.erros_dos_textos(_textos(), G.linhas_findings(FINDINGS))
    assert not erros, "\n".join(erros)


def test_nenhuma_linha_de_resultado_escapa_da_leitura():
    """Toda linha de tabela com tipo de resultado é lida, mesmo com | dentro da célula."""
    esperadas = [l for l in FINDINGS.splitlines()
                 if l.startswith("| ") and not l.startswith("| Result |")]
    assert [l["linha"] for l in G.linhas_findings(FINDINGS)] == esperadas


def test_achado_mudado_novo_ou_retirado_e_recusado():
    linhas = G.linhas_findings(FINDINGS)
    mudada = FINDINGS.replace("0.96 at p12 = 5×10⁻⁶", "0.95 at p12 = 5×10⁻⁶", 1)
    assert mudada != FINDINGS
    erros = G.erros_dos_textos(_textos(), G.linhas_findings(mudada))
    assert len(erros) == 1 and erros[0].startswith("stx6-brain: a linha do FINDINGS.md mudou")
    nova = linhas + [dict(linhas[0], resultado="A new result")]
    assert G.erros_dos_textos(_textos(), nova) == ["achado sem texto em site/achados.json: A new result"]
    assert len(G.erros_dos_textos(_textos(), linhas[1:])) == 1


def test_texto_sem_traducao_e_recusado():
    textos = _textos()
    textos["achados"][0]["pt"]["caveat"] = " "
    erros = G.erros_dos_textos(textos, G.linhas_findings(FINDINGS))
    assert erros == [f"{textos['achados'][0]['slug']}: falta pt.caveat"]


def test_numeros_dos_textos_vem_do_findings():
    """O campo `number` sai da própria linha; os outros campos, de algum lugar do FINDINGS.md."""
    linha = {l["resultado"]: set(_numeros(l["linha"])) for l in G.linhas_findings(FINDINGS)}
    tudo = set(_numeros(FINDINGS))
    fora = []
    for a in _textos()["achados"]:
        for campo in G.CAMPOS:
            base = linha[a["resultado"]] if campo == "number" else tudo
            fora += [(a["slug"], campo, n) for n in _numeros(a["en"][campo]) if n not in base]
    assert not fora, fora


def test_ingles_e_portugues_tem_os_mesmos_numeros():
    for a in _textos()["achados"]:
        for campo in G.CAMPOS:
            assert sorted(_numeros(a["en"][campo])) == sorted(_numeros(a["pt"][campo], "pt")), (a["slug"], campo)


def test_dados_gerados_batem_com_o_repositorio():
    d = G.gerar("0" * 40, "2026-12-29")
    cff = (BASE / "CITATION.cff").read_text(encoding="utf-8")
    assert f"version: {d['versao']}\n" in cff and f'date-released: "{d["data_da_versao"]}"' in cff
    assert f"NUCLEO_ESPERADO = {d['testes']}\n" in (BASE / "tests/test_docs_i18n.py").read_text(encoding="utf-8")
    assert len(d["achados"]) == len(G.linhas_findings(FINDINGS))
    g = d["stx6"]
    assert g["n"] == len(g["variants"]) == len((BASE / G.TSV).read_text().strip().split("\n")) - 1
    assert "hth-study" not in json.dumps(d)


def _git(repo, *args):
    return subprocess.run(["git", "-c", "user.name=t", "-c", "user.email=t@example.org", *args], cwd=repo,
                          text=True, capture_output=True, check=True).stdout.strip()


@pytest.fixture
def clone(tmp_path):
    origem, repo = tmp_path / "origem.git", tmp_path / "repo"
    subprocess.run(["git", "init", "-q", "--bare", str(origem)], check=True)
    subprocess.run(["git", "init", "-q", str(repo)], check=True)
    _git(repo, "remote", "add", "origin", str(origem))
    commits = []
    for i in range(2):
        _git(repo, "commit", "-q", "--allow-empty", "-m", str(i))
        commits.append(_git(repo, "rev-parse", "HEAD"))
    return repo, commits


def test_publicacao_nunca_troca_dados_novos_por_antigos(clone, tmp_path):
    repo, (antigo, novo) = clone

    def publica(commit):
        arq, saida = tmp_path / "site.json", tmp_path / "saida"
        arq.write_text(json.dumps({"commit": commit}), encoding="utf-8")
        saida.write_text("")
        subprocess.run(["sh", str(BASE / "site/publica_dados.sh"), commit, str(arq)], cwd=repo, check=True,
                       capture_output=True, env={"PATH": "/usr/local/bin:/usr/bin:/bin", "HOME": str(tmp_path),
                                                 "GITHUB_OUTPUT": str(saida)})
        no_ar = json.loads(_git(repo, "--git-dir", str(tmp_path / "origem.git"), "show", "site-dados:site.json"))
        return saida.read_text().strip(), no_ar["commit"]

    assert publica(antigo) == ("publicou=sim", antigo)
    assert publica(novo) == ("publicou=sim", novo)
    assert publica(antigo) == ("publicou=nao", novo)
    assert publica(novo) == ("publicou=sim", novo)  # repetir o mesmo commit remonta o site
    assert _git(repo, "--git-dir", str(tmp_path / "origem.git"), "ls-tree", "--name-only", "site-dados") == "site.json"


def test_conferencia_diaria_acusa_site_atrasado(tmp_path):
    """Site em dia passa; atrasado chama o hook e falha se nada mudar; sem o segredo, só avisa."""
    recebidos = []

    class Servidor(BaseHTTPRequestHandler):
        def do_GET(self):
            novo = self.path == "/dados" or (self.path == "/conserta" and recebidos)
            self.send_response(200)
            self.end_headers()
            self.wfile.write(json.dumps({"commit": "novo" if novo else "antigo"}).encode())

        def do_POST(self):
            recebidos.append(self.path)
            self.send_response(201)
            self.end_headers()

        def log_message(self, *args):
            pass

    srv = HTTPServer(("127.0.0.1", 0), Servidor)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    raiz = f"http://127.0.0.1:{srv.server_port}"

    def confere(site, **env):
        return subprocess.run(["sh", str(BASE / "site/confere_site.sh"), raiz + site, raiz + "/dados"],
                              capture_output=True, text=True,
                              env={"PATH": "/usr/local/bin:/usr/bin:/bin", "TENTATIVAS": "2", "ESPERA": "0", **env})

    try:
        assert confere("/dados", HOOK=raiz + "/hook").returncode == 0 and not recebidos
        sem = confere("/site")
        assert sem.returncode == 0 and "não configurado" in sem.stdout
        assert confere("/site", HOOK=raiz + "/hook").returncode == 1 and recebidos == ["/hook"]
        recebidos.clear()
        assert confere("/conserta", HOOK=raiz + "/hook").returncode == 0 and recebidos == ["/hook"]
    finally:
        srv.shutdown()
