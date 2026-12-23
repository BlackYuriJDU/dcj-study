"""Atualiza a contagem de testes do núcleo em todos os lugares que a anunciam.

`tests/test_docs_i18n.py::test_contagem_de_testes_anunciada_e_real` exige que o
número de testes do núcleo (a suíte sem `tests/test_censo_*.py`) seja o mesmo em
`NUCLEO_ESPERADO` e em cada README e guia que o cita. Quem acrescenta ou remove
um teste precisava achar e editar esses lugares à mão; este script faz isso.

A regra continua a mesma: o número anunciado tem de ser o coletado pelo pytest.
O script só reescreve números nos mesmos padrões que o teste confere, e nunca
mexe em nada fora deles.

Uso:
    python3 -I pipeline/scripts/atualiza_contagem_testes.py           # grava
    python3 -I pipeline/scripts/atualiza_contagem_testes.py --check   # só confere; sai 1 se divergir
    make contagem                                                     # o mesmo que gravar

Depois de rodar, confira o `git diff`: a mudança esperada é só o número.
"""

import re
import subprocess
import sys
from pathlib import Path

BASE = Path(__file__).resolve().parents[2]
TESTE = BASE / "tests" / "test_docs_i18n.py"

# Os mesmos textos que `todos_os_textos()` em tests/test_docs_i18n.py.
TEXTOS = [
    "README.md", "README.pt-BR.md", "README.es.md",
    "docs/en/scientists.md", "docs/en/developers.md", "docs/en/guests.md",
    "docs/pt-BR/cientistas.md", "docs/pt-BR/desenvolvedores.md", "docs/pt-BR/convidados.md",
    "docs/es/cientificos.md", "docs/es/desarrolladores.md", "docs/es/invitados.md",
]

# Os mesmos padrões que o teste usa para ler a contagem anunciada.
PADRAO = re.compile(r"\b(\d{3})( (?:tests|testes|pruebas|checks|verificações|comprobaciones)\b)")
TABELA = re.compile(r"(\| (?:Tests|Testes|Pruebas) \| )(\d+)")
CONSTANTE = re.compile(r"^(NUCLEO_ESPERADO = )(\d+)$", re.M)
# Módulos do núcleo nos guias de desenvolvimento (test_contagem_modulos_pytest_nos_guias_dev).
MODULOS = re.compile(r"(\| `tests/` \| )(\d+)( (?:pytest modules|módulos de pytest), )")


def contar_nucleo():
    saida = subprocess.run(
        [sys.executable, "-m", "pytest", "--collect-only", "-q", "tests/",
         "--ignore-glob=tests/test_censo_*.py"],
        capture_output=True, text=True, cwd=BASE).stdout
    m = re.search(r"(\d+) tests? collected", saida)
    if not m or " error" in saida.splitlines()[-1]:
        sys.exit(f"não consegui ler a coleta do pytest (há erro de coleta?):\n{saida[-800:]}")
    return int(m.group(1))


def contar_modulos():
    return sum(not p.name.startswith("test_censo_") for p in (BASE / "tests").glob("test_*.py"))


def reescrever(txt, n):
    novo = PADRAO.sub(lambda m: f"{n}{m.group(2)}", txt)
    novo = MODULOS.sub(lambda m: f"{m.group(1)}{contar_modulos()}{m.group(3)}", novo)
    return TABELA.sub(lambda m: f"{m.group(1)}{n}", novo)


def main(argv):
    checar = "--check" in argv
    n = contar_nucleo()
    alvos = [(TESTE, lambda t: CONSTANTE.sub(lambda m: f"{m.group(1)}{n}", t))]
    alvos += [(BASE / rel, lambda t: reescrever(t, n)) for rel in TEXTOS]
    mudaria = []
    for caminho, funcao in alvos:
        antes = caminho.read_text(encoding="utf-8")
        depois = funcao(antes)
        if depois != antes:
            mudaria.append(caminho.relative_to(BASE).as_posix())
            if not checar:
                caminho.write_text(depois, encoding="utf-8")
    if checar:
        if mudaria:
            print(f"núcleo tem {n} testes; contagem desatualizada em: {', '.join(mudaria)}")
            print("rode `make contagem` e confira o git diff")
            return 1
        print(f"contagem em dia: {n} testes no núcleo")
        return 0
    print(f"núcleo: {n} testes; atualizados: {', '.join(mudaria) or 'nada (já estava em dia)'}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
