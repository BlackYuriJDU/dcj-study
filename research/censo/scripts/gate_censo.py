#!/usr/bin/env python3
"""gate_censo.py — gate de PR do censo. Falha fechado.

Passos (todos obrigatórios; o primeiro que falhar encerra com código 1):
  1. pytest tests/ -q -rs, sem nenhum teste pulado;
  2. validadores do corpus (node corpus/validation/validate.mjs e
     make_release.mjs --check);
  3. research/censo/scripts/verifica_catalogo.py;
  4. git status limpo (nada por commitar, nada não rastreado fora do .gitignore);
  5. diff contra a base (merge-base com origin/main) só dentro da allowlist
     do perfil.

Perfis:
  --perfil fundacao   PR 0 (arquivos da fundação; ver ALLOW_FUNDACAO)
  --acc GSE124571     PR de dataset: só research/censo/<ACC>/ e
                      tests/test_censo_<ACC>.py
  --perfil consolidacao  arquivos da raiz do censo (sem scripts nem planos)
  --perfil sintese    PR 4: consolidação + SINTESE.md, docs públicos (FINDINGS, READMEs,
                      guias), CORRECOES.md e os scripts do catálogo e do gate

Uso: python3 -I research/censo/scripts/gate_censo.py --perfil fundacao
"""
import argparse
import fnmatch
import os
import re
import subprocess
import sys
from pathlib import Path

RAIZ = Path(__file__).resolve().parents[3]

ALLOW_FUNDACAO = [
    "research/censo/*",
    "tests/test_censo_catalogo.py",
    "tests/test_docs_i18n.py",          # contagem anunciada exclui test_censo_*
    ".claude/skills/censo-scdj/*",
    ".gitignore",                       # exceção para .claude/skills/
    "CLAUDE.md",
    # contagem de testes anunciada (nota "núcleo; censo à parte"), uma vez só
    "README.md", "README.pt-BR.md", "README.es.md",
    "docs/en/developers.md", "docs/pt-BR/desenvolvedores.md",
    "docs/es/desarrolladores.md",
]
ALLOW_CONSOLIDACAO = [
    "research/censo/CATALOGO.json", "research/censo/ATLAS_METADADOS.tsv",
    "research/censo/IMPACTO.md", "research/censo/ACHADOS_NAO_PRE_ESPECIFICADOS.md",
    "research/censo/TRIAGEM.md", "research/censo/BUSCA.md",
    "research/censo/README.md", "tests/test_censo_catalogo.py",
]
# PR 4 (síntese): o único PR do censo que toca docs fora de research/censo/<ACC>/
# (prompt mestre §5). Planos e diretórios de dataset continuam fora.
ALLOW_SINTESE = ALLOW_CONSOLIDACAO + [
    "research/censo/SINTESE.md", "research/censo/scripts/verifica_catalogo.py",
    "research/censo/scripts/gate_censo.py", "tests/test_censo_sintese.py",
    "CORRECOES.md", "FINDINGS.md", "README.md", "README.pt-BR.md", "README.es.md",
    "docs/en/developers.md", "docs/pt-BR/desenvolvedores.md", "docs/es/desarrolladores.md",
    "docs/en/scientists.md", "docs/pt-BR/cientistas.md", "docs/es/cientificos.md",
    "verificacao/README.md", "verificacao/06-censo-scjd/*",   # pacote da verificação cega (PR 5)
]
PROIBIDO = ["pipeline/*", "preprint/*", "corpus/*", "requirements.txt"]


def allowlist(perfil, acc):
    if acc:
        if not re.fullmatch(r"[A-Za-z0-9_.-]+", acc):
            raise SystemExit(f"acesso inválido: {acc!r}")
        return [f"research/censo/{acc}/*", f"tests/test_censo_{acc}.py"]
    return {"fundacao": ALLOW_FUNDACAO, "consolidacao": ALLOW_CONSOLIDACAO,
            "sintese": ALLOW_SINTESE}[perfil]


def fora_da_allowlist(arquivos, padroes):
    """Arquivos alterados que não casam com nenhum padrão, ou que caem em PROIBIDO."""
    ruins = []
    for a in arquivos:
        if any(fnmatch.fnmatch(a, p) for p in PROIBIDO):
            ruins.append(a)
        elif not any(fnmatch.fnmatch(a, p) for p in padroes):
            ruins.append(a)
    return ruins


def rodar(cmd, **kw):
    print("$", " ".join(cmd), flush=True)
    return subprocess.run(cmd, cwd=RAIZ, text=True, capture_output=True, **kw)


def python_exe():
    venv = RAIZ / ".venv" / "bin" / "python"
    return str(venv) if venv.exists() else sys.executable


def passo_pytest():
    r = rodar([python_exe(), "-m", "pytest", "tests/", "-q", "-rs"])
    cauda = "\n".join(r.stdout.splitlines()[-3:])
    print(cauda)
    skips = sum(1 for l in r.stdout.splitlines() if l.startswith("SKIPPED"))
    if r.returncode != 0:
        return f"pytest falhou (código {r.returncode})"
    if skips or re.search(r"\b\d+ skipped\b", r.stdout):
        return f"pytest pulou testes ({skips})"
    return None


def passo_corpus():
    for cmd in (["node", "corpus/validation/validate.mjs"],
                ["node", "corpus/validation/make_release.mjs", "--check"]):
        r = rodar(cmd)
        if r.returncode != 0:
            print(r.stdout[-1500:], r.stderr[-1500:])
            return f"{' '.join(cmd)} falhou"
    return None


def passo_catalogo():
    r = rodar([sys.executable, "-I", "research/censo/scripts/verifica_catalogo.py"])
    print(r.stdout.strip())
    return None if r.returncode == 0 else "verifica_catalogo.py falhou"


def passo_status():
    r = rodar(["git", "status", "--porcelain"])
    if r.stdout.strip():
        print(r.stdout)
        return "git status não está limpo"
    return None


def passo_diff(base, padroes):
    mb = rodar(["git", "merge-base", base, "HEAD"])
    if mb.returncode != 0:
        return f"sem merge-base com {base}"
    r = rodar(["git", "diff", "--name-only", mb.stdout.strip(), "HEAD"])
    arquivos = [l for l in r.stdout.splitlines() if l]
    print(f"{len(arquivos)} arquivo(s) no diff contra {base}")
    ruins = fora_da_allowlist(arquivos, padroes)
    if ruins:
        print("\n".join("  fora da allowlist: " + a for a in ruins))
        return f"{len(ruins)} arquivo(s) fora da allowlist"
    return None


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--perfil", choices=["fundacao", "consolidacao", "sintese"])
    g.add_argument("--acc")
    ap.add_argument("--base", default="origin/main")
    a = ap.parse_args(argv)
    if os.environ.get("PYTEST_CURRENT_TEST"):
        print("gate_censo.py não roda dentro do pytest (ele mesmo chama o pytest)")
        return 2
    padroes = allowlist(a.perfil, a.acc)
    passos = [("pytest sem skip", passo_pytest),
              ("validadores do corpus", passo_corpus),
              ("catálogo do censo", passo_catalogo),
              ("git status limpo", passo_status),
              ("diff só na allowlist", lambda: passo_diff(a.base, padroes))]
    for nome, f in passos:
        print(f"\n== {nome}")
        erro = f()
        if erro:
            print(f"GATE FALHOU em '{nome}': {erro}")
            return 1
        print("ok")
    print("\nGATE OK")
    return 0


if __name__ == "__main__":
    sys.exit(main())
