# -*- coding: utf-8 -*-
"""
test_docs_i18n.py — Os READMEs e os guias em três idiomas não podem divergir.

O repositório tem um README por idioma (en, pt-BR, es) e três guias por idioma
(cientistas, desenvolvedores, convidados). Tradução manual deriva com o tempo:
um número corrigido em inglês e esquecido em espanhol é o mesmo tipo de erro
que a auditoria de 2026-11 encontrou entre manuscrito e README. Este módulo
falha quando:

- falta um README ou um guia em algum idioma;
- um link relativo de qualquer README ou guia aponta para arquivo inexistente;
- um README ou guia não oferece os outros idiomas;
- um número central some de algum guia científico ou README (comparado depois
  de normalizar separador decimal e de milhar de cada idioma);
- a contagem de testes anunciada nos textos difere da contagem real coletada.
"""
import re
import subprocess
import sys
from pathlib import Path

import pytest

BASE = Path(__file__).resolve().parents[1]

READMES = {"en": "README.md", "pt-BR": "README.pt-BR.md", "es": "README.es.md"}
GUIAS = {
    "en": {"cientistas": "scientists.md", "devs": "developers.md", "convidados": "guests.md"},
    "pt-BR": {"cientistas": "cientistas.md", "devs": "desenvolvedores.md", "convidados": "convidados.md"},
    "es": {"cientistas": "cientificos.md", "devs": "desarrolladores.md", "convidados": "invitados.md"},
}

# Números centrais, já normalizados (ponto decimal, sem separador de milhar).
NUMEROS_README = ["6314492", "1.62", "6.18", "7.51", "1.0587", "0.0156",
                  "98.1", "2009", "0.98", "0.83", "441", "742"]
NUMEROS_CIENTISTAS = NUMEROS_README[:-4] + [
    "0.9796", "0.8277", "0.9600", "7.60", "9.74", "4110", "13569", "441", "742"]
NUMEROS_CONVIDADOS = ["2009", "0.98"]


def ler(rel):
    return (BASE / rel).read_text(encoding="utf-8")


def guia(lang, papel):
    return f"docs/{lang}/{GUIAS[lang][papel]}"


def todos_os_textos():
    rels = list(READMES.values())
    rels += [guia(l, p) for l in GUIAS for p in GUIAS[l]]
    return rels


def normalizar(txt, lang):
    """Converte números do idioma para a forma 1234567.89."""
    if lang == "pt-BR":
        txt = re.sub(r"(?<=\d)\.(?=\d{3}\b)", "", txt)   # 6.314.492 → 6314492
        txt = re.sub(r"(?<=\d),(?=\d)", ".", txt)         # 0,98 → 0.98
    else:
        txt = re.sub(r"(?<=\d),(?=\d{3}\b)", "", txt)    # 6,314,492 → 6314492
    return txt


def tem_numero(txt, n):
    return re.search(rf"(?<![\d.]){re.escape(n)}(?![\d])", txt) is not None


# ------------------------------------------------------------------ existência
@pytest.mark.parametrize("rel", todos_os_textos())
def test_arquivo_existe(rel):
    assert (BASE / rel).is_file(), f"{rel} ausente"


# ------------------------------------------------------------------ links
LINK = re.compile(r"\]\(([^)\s]+)\)")


@pytest.mark.parametrize("rel", todos_os_textos())
def test_links_relativos_resolvem(rel):
    origem = (BASE / rel).parent
    quebrados = []
    for alvo in LINK.findall(ler(rel)):
        if re.match(r"^[a-z]+:", alvo) or alvo.startswith("#"):
            continue
        caminho = alvo.split("#", 1)[0]
        if caminho and not (origem / caminho).exists():
            quebrados.append(alvo)
    assert not quebrados, f"{rel}: links quebrados {quebrados}"


@pytest.mark.parametrize("lang", list(READMES))
def test_readme_oferece_os_outros_idiomas(lang):
    txt = ler(READMES[lang])
    for outro, rel in READMES.items():
        if outro != lang:
            assert f"]({rel})" in txt, f"{READMES[lang]} não liga para {rel}"
    for papel in GUIAS[lang]:
        assert f"](docs/{lang}/{GUIAS[lang][papel]})" in txt, \
            f"{READMES[lang]} não liga para o guia {papel}"


@pytest.mark.parametrize("lang", list(GUIAS))
@pytest.mark.parametrize("papel", ["cientistas", "devs", "convidados"])
def test_guia_oferece_os_outros_idiomas(lang, papel):
    txt = ler(guia(lang, papel))
    for outro in GUIAS:
        if outro != lang:
            assert f"](../{outro}/{GUIAS[outro][papel]})" in txt, \
                f"{guia(lang, papel)} não liga para a versão {outro}"
    assert f"](../../{READMES[lang]})" in txt, \
        f"{guia(lang, papel)} não volta ao README do próprio idioma"


# ------------------------------------------------------------------ números
@pytest.mark.parametrize("lang", list(READMES))
def test_readme_tem_os_numeros_centrais(lang):
    txt = normalizar(ler(READMES[lang]), lang)
    faltam = [n for n in NUMEROS_README if not tem_numero(txt, n)]
    assert not faltam, f"{READMES[lang]}: faltam {faltam}"


@pytest.mark.parametrize("lang", list(GUIAS))
def test_guia_cientifico_tem_os_numeros_centrais(lang):
    txt = normalizar(ler(guia(lang, "cientistas")), lang)
    faltam = [n for n in NUMEROS_CIENTISTAS if not tem_numero(txt, n)]
    assert not faltam, f"{guia(lang, 'cientistas')}: faltam {faltam}"


@pytest.mark.parametrize("lang", list(GUIAS))
def test_guia_convidado_tem_os_numeros(lang):
    txt = normalizar(ler(guia(lang, "convidados")), lang)
    faltam = [n for n in NUMEROS_CONVIDADOS if not tem_numero(txt, n)]
    assert not faltam, f"{guia(lang, 'convidados')}: faltam {faltam}"


@pytest.mark.parametrize("lang", list(GUIAS))
def test_guias_nao_apresentam_colocalizacao_como_causa(lang):
    """A ressalva 'colocalização ≠ mediação/causa' existe nos três papéis."""
    marcas = {"en": ("not mediation", "does not mean STX6 *causes*"),
              "pt-BR": ("não é mediação", "quer dizer que o STX6 *causa*"),
              "es": ("no es mediación", "significa que STX6 *cause*")}
    sci, conv = marcas[lang]
    assert sci in ler(guia(lang, "cientistas")).lower()
    assert conv in ler(guia(lang, "convidados"))


@pytest.mark.parametrize("arquivo,numero", [("en/guests.md", "2,009"), ("es/invitados.md", "2,009"), ("pt-BR/convidados.md", "2.009")])
def test_guias_contam_amostras_e_nao_pessoas(arquivo, numero):
    """Os dois tecidos do GTEx têm doadores em comum: 2.009 são amostras, não pessoas."""
    texto = (BASE / "docs" / arquivo).read_text(encoding="utf-8")
    assert re.search(r"(about|unas|cerca de) " + re.escape(numero) + r" (brain samples|muestras|amostras)", texto)
    assert not re.search(re.escape(numero) + r" (people|personas|pessoas)", texto)


# ------------------------------------------------------------------ contagem
# Testes do núcleo (fora de tests/test_censo_*.py). Sobe junto com a contagem
# anunciada nos READMEs e guias; `make contagem` atualiza os dois juntos.
NUCLEO_ESPERADO = 512


def test_contagem_de_testes_anunciada_e_real():
    """'195 tests' escrito à mão já divergiu da suíte (CHANGELOG dizia 196).
    A contagem anunciada em cada texto tem de ser a coletada pelo pytest.
    Os testes do censo (tests/test_censo_*.py) ficam fora da contagem
    anunciada: cada PR de dataset do censo acrescenta o seu e só pode tocar
    research/censo/<ACC>/ e tests/test_censo_<ACC>.py (research/censo/PROTOCOLO.md
    §8). Eles rodam no CI do mesmo jeito, sem skip."""
    saida = subprocess.run(
        [sys.executable, "-m", "pytest", "--collect-only", "-q", "tests/",
         "--ignore-glob=tests/test_censo_*.py"],
        capture_output=True, text=True, cwd=BASE).stdout
    m = re.search(r"(\d+) tests? collected", saida)
    assert m, f"não consegui ler a coleta do pytest:\n{saida[-500:]}"
    real = m.group(1)

    # A exclusão do censo não pode afrouxar nada. Fica neste mesmo teste (e
    # não num teste novo) para não mudar a própria contagem do núcleo.
    nucleo = {l for l in saida.splitlines() if "::" in l}
    assert len(nucleo) == int(real) == NUCLEO_ESPERADO, \
        (f"núcleo: {len(nucleo)} node ids, '{real}' na coleta; esperado {NUCLEO_ESPERADO}. "
         "Se você acrescentou ou removeu testes de propósito, rode `make contagem` "
         "(atualiza este número, os READMEs e os guias) e confira o git diff. / "
         "If you added or removed tests on purpose, run `make contagem` and review the diff.")
    completo = {l for l in subprocess.run(
        [sys.executable, "-m", "pytest", "--collect-only", "-q", "tests/"],
        capture_output=True, text=True, cwd=BASE).stdout.splitlines() if "::" in l}
    assert nucleo <= completo, "o núcleo coletou algo fora da suíte completa"
    removidos = completo - nucleo
    fora_do_censo = sorted({n.split("::")[0] for n in removidos
                            if not re.fullmatch(r"tests/test_censo_[\w.-]+\.py",
                                                n.split("::")[0])})
    assert not fora_do_censo, f"a exclusão removeu testes fora do censo: {fora_do_censo}"
    assert removidos, "nenhum teste do censo foi coletado na suíte completa"
    assert len(todos_os_textos()) == len(READMES) + sum(len(v) for v in GUIAS.values()), \
        "a checagem de textos deixou de cobrir algum README ou guia"
    padrao = re.compile(r"\b(\d{3}) (tests|testes|pruebas|checks|verificações|comprobaciones)\b")
    tabela = re.compile(r"\| (?:Tests|Testes|Pruebas) \| (\d+)")
    for rel in todos_os_textos():
        txt = ler(rel)
        anunciados = [a for a, _ in padrao.findall(txt)] + tabela.findall(txt)
        for anunciado in anunciados:
            assert anunciado == real, \
                f"{rel} anuncia {anunciado} testes; a suíte tem {real}. Rode `make contagem`."


@pytest.mark.parametrize("lang", list(GUIAS))
def test_contagem_modulos_pytest_nos_guias_dev(lang):
    """Sem os test_censo_*.py: um PR de dataset do censo acrescenta um e não pode editar os guias (gate_censo.py)."""
    txt = ler(guia(lang, "devs"))
    m = re.search(r"\| `tests/` \| (\d+) (?:pytest modules|módulos de pytest), ", txt)
    assert m, f"contagem de módulos em {guia(lang, 'devs')} não encontrada"
    anunciado = int(m.group(1))
    real = sum(not p.name.startswith("test_censo_") for p in (BASE / "tests").glob("test_*.py"))
    assert anunciado == real, f"{guia(lang, 'devs')} anuncia {anunciado} módulos; real é {real}. Rode `make contagem`."
