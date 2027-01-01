"""Camada A — sintaxina-6 no líquor: trava o poder, a escala, a cegueira e o congelamento.

Nada aqui lê valor de desfecho. O que se protege é: (a) os números do plano são os
que o script imprime; (b) poder e MDE batem por rota independente (t não central do
scipy, e simulação onde o scipy não serve); (c) a conversão NPX -> DP é declarada
como **cota inferior**, e o veredito de equivalência é invariante ao fator
desconhecido; (d) a cegueira é testada por comportamento, com valor-sentinela, e não
por procurar string no fonte; (e) as 7 comparações têm o mesmo conjunto de ensaios,
conferido por selo e não por contagem; (f) o plano está congelado por sha256.
"""

import ast
import csv
import hashlib
import importlib.util
import json
import re
import shutil
import subprocess
import sys
import types
from math import sqrt
from pathlib import Path

import numpy as np
import openpyxl
import pytest
from scipy import optimize, stats

RAIZ = Path(__file__).resolve().parent.parent
A = RAIZ / "research" / "liquor_stx6"
PLANO = (A / "PRE_REGISTRO.md").read_text(encoding="utf-8")
CORRIDO = " ".join(PLANO.split())


def _modulo(nome):
    spec = importlib.util.spec_from_file_location(f"liquor_{nome}", A / "scripts" / f"{nome}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


PD = _modulo("poder")
ES = _modulo("estrutura")
EX = _modulo("exposicao")


@pytest.fixture(scope="module")
def poder(tmp_path_factory):
    """Gera o JSON num diretório temporário e confere o versionado SEM sobrescrevê-lo.

    A versão anterior rodava o script sobre `resultados/poder.json` antes de lê-lo,
    de modo que um artefato versionado errado se consertava sozinho ao rodar a suíte
    e ninguém via. Agora o arquivo do repositório é comparado, não reescrito.
    """
    fora = tmp_path_factory.mktemp("poder") / "poder.json"
    subprocess.run([sys.executable, "-I", str(A / "scripts" / "poder.py"), str(fora)], check=True)
    recem = json.loads(fora.read_text(encoding="utf-8"))
    versionado = json.loads((A / "resultados" / "poder.json").read_text(encoding="utf-8"))
    assert versionado == recem, "resultados/poder.json está desatualizado: rode o script"
    return versionado


@pytest.fixture(scope="module")
def estrutura():
    return json.loads((A / "resultados" / "estrutura.json").read_text(encoding="utf-8"))


def _br(v, casas):
    return f"{v:.{casas}f}".replace(".", ",")


def _poder_simulado(tc, gl, ncp, lados, n=200_000, semente=20270101):
    """Rota independente: simula T = (Z + ncp)/sqrt(V/gl) e conta a cauda.

    Não usa `nct` nem a integral do script — só normal e qui-quadrado.
    """
    r = np.random.default_rng(semente)
    tt = (r.standard_normal(n) + ncp) / np.sqrt(r.chisquare(gl, n) / gl)
    p = float((tt > tc).mean())
    if lados == 2:
        p += float((tt < -tc).mean())
    return p


# ---------------------------------------------------------------- congelamento

# Cada decimal da PROSA do plano (fora de tabela e de bloco de código), com a origem
# declarada. A varredura prova que existe origem calculável; isto prova que alguém
# escolheu a origem e a escreveu. Número novo na prosa quebra a suíte até entrar aqui.
# Os erros 50 e 51 foram exatamente isso — prosa que ninguém conferia. A origem vale para decimal
# com vírgula. Inteiro, data, versão e DOI não têm origem declarada aqui: são só inventariados
# (erro 103), o que pega número novo ou repetido, mas não diz se ele está certo.
#
# Erro 56 (E2): a origem era uma frase, e duas frases estavam trocadas entre si (o 1,49 e
# o 2,08 do mesmo IC90) sem que nada quebrasse. Agora o que é calculável traz a EXPRESSÃO,
# e é ela que é avaliada: a descrição não tem como divergir do número.
PROSA_CALCULADA = {
    "0,019": ("mde(0.05 / 797, 1) - normal(0.05 / 797, 1)", "quanto a normal subestima o MDE"),
    "0,027": ("-(1.5 - t_crit) * fator(0)", "ponta de baixo do IC90 de t_obs = 1,5, sem o sinal"),
    "0,445": ("mde(0.05, 1)", "o MDE primário, com R2g = 0"),
    "0,497": ("mde(0.05, 1, 0.20)", "o MDE primário com R2g = 0,20"),
    "0,562": ("(1.5 + t_crit) * fator(0)", "ponta de cima do IC90 de t_obs = 1,5"),
    "0,833": ("normal(0.05 / 797, 1)", "aproximação normal do MDE de Bonferroni unilateral"),
    "0,843": ("0.445 / fator(0) - t_crit", "onde a exclusão em DP começa a valer"),
    "0,852": ("mde(0.05 / 797, 1)", "MDE de Bonferroni unilateral"),
    "0,885": ("mde(0.05 / 797, 2)", "MDE de Bonferroni bilateral"),
    "1,49": ("-(-10 + t_crit) * fator(0)", "ponta de CIMA do IC90 de t_obs = -10, sem o sinal"),
    "1,654": ("t_crit", "onde o IC90 deixa de cobrir o zero"),
    "2,08": ("-(-10 - t_crit) * fator(0)", "ponta de BAIXO do IC90 de t_obs = -10, sem o sinal"),
    "2,4968": ("limiar", "a regra executável do TOST"),
    "2,50": ("limiar", "o mesmo limiar, arredondado na frase do §5"),
    "8,35": ("-(-10 + t_crit)", "o valor da regra de uma cauda em t_obs = -10, sem o sinal"),
}
# O que não se calcula aqui: escolha declarada, citação de artigo ou de outro braço.
PROSA_DECLARADA = {
    "0,05": "alfa primário declarado, e limiar de q nos critérios",
    "0,0759": "IC inferior do pQTL, citado de proteina_gal3st1/resultados/resumo.json",
    "0,1214": "efeito do pQTL, citado de proteina_gal3st1/resultados/resumo.json",
    "0,1668": "IC superior do pQTL, citado de proteina_gal3st1/resultados/resumo.json",
    "0,2": "tamanho de efeito da tabela de poder",
    "0,20": "valor ilustrativo de R2g, escolhido e declarado",
    "0,3": "tamanho de efeito da frase obrigatória do §6",
    "0,80": "PODER_ALVO: o poder-alvo declarado antes do dado",
    "0,9795": "PP.H4 do pQTL, citado de proteina_gal3st1/resultados/resumo.json",
    "1,1": "mediana publicada por Mammana 2025 (atraso início→punção no MM(V)1)",
    "1,5": "o t_obs do exemplo do §5, escolhido dentro da faixa 0,843 a 1,654",
    "8,0": "mediana publicada por Mammana 2025 (atraso início→punção no MV2K)",
}


def _valor_da_prosa(expressao):
    """Avalia uma expressão de PROSA_CALCULADA com as funções do próprio script."""
    gl = PD._gl(126, 42)
    return float(eval(expressao, {"__builtins__": {}}, {
        "t_crit": PD._t_critico(0.05, 1, gl), "limiar": PD.limiar_tost(0.05, 1, gl),
        "fator": lambda r2g: PD.fator(126, 42, r2g),
        "mde": lambda alfa, lados, r2g=0.0: PD.mde(126, 42, alfa, lados, r2g=r2g),
        "normal": lambda alfa, lados: float(
            stats.norm.isf(alfa / lados) + stats.norm.isf(0.20)) * PD.fator(126, 42),
    }))


def _prosa_do_plano():
    """O plano sem tabelas e sem blocos de código: onde o número não tem coluna."""
    bloco, fora = False, []
    for linha in (A / "PRE_REGISTRO.md").read_text(encoding="utf-8").split("\n"):
        if linha.strip().startswith("```"):
            bloco = not bloco
            continue
        if bloco or linha.strip().startswith("|"):
            continue
        fora.append(linha)
    return "\n".join(fora)


def test_todo_numero_da_prosa_tem_origem_declarada():
    """Número na prosa do plano só existe se alguém escreveu de onde ele vem.

    A varredura de `numeros_sem_origem.py` responde "existe origem calculável?". Esta
    responde "alguém escolheu qual?". As duas são necessárias: os erros 50 e 51 tinham
    origem calculável e ninguém tinha escolhido, então ninguém conferiu.
    """
    na_prosa = {m.group(0) for m in re.finditer(r"\d+,\d+", _prosa_do_plano())}
    assert not set(PROSA_CALCULADA) & set(PROSA_DECLARADA), "origem em duplicidade"
    ligados = set(PROSA_CALCULADA) | set(PROSA_DECLARADA)
    assert not na_prosa - ligados, (
        "número novo na prosa sem origem declarada: " + ", ".join(sorted(na_prosa - ligados)))
    assert not ligados - na_prosa, (
        "origem declarada para número que saiu do plano: " + ", ".join(sorted(ligados - na_prosa)))
    # Declaração vazia não é declaração.
    assert all(len(v) > 20 for v in PROSA_DECLARADA.values())
    # E o que é calculável é calculado, todos, pela expressão escrita ao lado.
    for num, (expressao, _) in PROSA_CALCULADA.items():
        valor = _valor_da_prosa(expressao)
        assert _br(valor, len(num.split(",")[1])) == num, (
            f"{num} não sai de {expressao!r}, que vale {valor:.5f}")


INVENTARIO = A / "dados" / "numeros_da_prosa.json"


def _numeros_da_prosa():
    """Quantas vezes cada número aparece na prosa, com o sinal e o % que o acompanham."""
    achados = re.findall(r"(?<![\w.,/])[+−-]?\d(?:[\w.,:/-]*\w)?%?", _prosa_do_plano())
    return {n: achados.count(n) for n in sorted(set(achados))}


def test_nenhum_numero_entra_na_prosa_sem_passar_pelo_inventario():
    """Erro 103: só o decimal com vírgula era conferido; "era 2" e "p = 0.04" entravam livres."""
    agora, aprovado = _numeros_da_prosa(), json.loads(INVENTARIO.read_text(encoding="utf-8"))
    mudou = {n: (aprovado.get(n, 0), agora.get(n, 0)) for n in {*agora, *aprovado}
             if aprovado.get(n, 0) != agora.get(n, 0)}
    assert not mudou, f"número da prosa fora do inventário (aprovado, agora): {mudou}"
    assert len(agora) > 60, "o inventário parou de ler os números"


def test_todo_ic90_escrito_bate_ponta_a_ponta_com_o_recalculado():
    """Cada IC90 entre colchetes, no plano e no script: as duas pontas, na ordem certa."""
    f0, tc = PD.fator(126, 42), PD._t_critico(0.05, 1, 164)
    for nome, texto, esperados in (
        ("PRE_REGISTRO.md", CORRIDO, {-10.0, -2.0, 1.5}),
        ("poder.py", (A / "scripts" / "poder.py").read_text(encoding="utf-8"), {-10.0}),
    ):
        pares = re.findall(r"\[([−-]?\d+,\d+); ([−-]?\d+,\d+)\]", " ".join(texto.split()))
        vistos = set()
        for baixo, alto in pares:
            casas = len(baixo.split(",")[1])
            dono = [t for t in esperados if (baixo.replace("−", "-"), alto.replace("−", "-"))
                    == (_br((t - tc) * f0, casas), _br((t + tc) * f0, casas))]
            assert dono, f"{nome}: o IC90 [{baixo}; {alto}] não é o de nenhum t_obs citado"
            vistos |= set(dono)
        assert vistos == esperados, f"{nome}: faltam os IC90 de {sorted(esperados - vistos)}"


def test_nenhum_numero_do_plano_fica_sem_origem_no_codigo():
    """A pergunta invertida: que número está publicado sem nada olhar para ele?

    Os guardas deste arquivo protegem os números que eu sabia que existiam. Foi esta
    varredura que achou o erro 51 — "subestima o MDE em mais de 0,02 DP", quando a
    diferença é 0,0191 — depois de onze rodadas de revisão não o acharem. Ela não diz
    que um número está certo, diz que existe origem calculável para ele; estar no lugar
    certo do texto é o que os guardas de associação cobrem.

    A segunda metade deste teste é a que importa: uma varredura que devolve zero porque
    está quebrada é pior que nenhuma, então ela tem de achar um número plantado.
    """
    import importlib.util

    spec = importlib.util.spec_from_file_location(
        "numeros_sem_origem", A / "scripts" / "numeros_sem_origem.py")
    NSO = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(NSO)

    texto = (A / "PRE_REGISTRO.md").read_text(encoding="utf-8")
    conhecidos = NSO.origens()
    achados, orfaos = NSO.varrer(texto, conhecidos)
    assert not orfaos, "números publicados sem origem no código: " + ", ".join(
        f"{o['numero']} (…{o['contexto'][:60]}…)" for o in orfaos)
    assert len(achados) > 40, "a varredura parou de achar os decimais do plano"

    # Isenção é declarada, não silenciosa: cada uma traz o motivo por escrito.
    assert NSO.ISENTOS and all(len(v) > 15 for v in NSO.ISENTOS.values())

    # E ela tem de morder. Três formas: positivo, negativo e percentual.
    for plantado in ("o MDE é 7,777 DP", "o IC vai a −6,661 DP", "o poder é 3,339%"):
        _, pegos = NSO.varrer(texto + "\n" + plantado, conhecidos)
        assert any(p["numero"].lstrip("+-\u2212") in plantado for p in pegos), (
            f"a varredura não pegou o número plantado: {plantado!r}"
        )

    # Nem aceitar um número mais preciso que a origem (erro 57, E6), nem reprovar o igual.
    for escrito, orfao in (("0,4454 DP", True), ("0,4450 DP", False), ("0,445 DP", False),
                           ("0,45 DP", False), ("−0,4454 DP", True), ("0,4446 DP", True)):
        assert bool(NSO.varrer(escrito, {0.445})[1]) is orfao, escrito

    # O artefato publicado tem de bater com o que a varredura diz agora.
    registro = json.loads(
        (A / "resultados" / "numeros_sem_origem.json").read_text(encoding="utf-8"))
    assert registro["sem_origem"] == []
    assert registro["decimais_no_plano"] == len(achados)
    assert registro["isentos_declarados"] == NSO.ISENTOS


def _citacao_do_pqtl():
    """Beta, intervalo e PP.H4 do pQTL, lidos dos campos NOMEADOS do outro braço."""
    resumo = json.loads((A.parent / "proteina_gal3st1" / "resultados" / "resumo.json")
                        .read_text(encoding="utf-8"))["liquor_STX6"]
    lider = resumo["lider_scjd"]
    baixo, alto = lider["ic95"]
    return lider["beta_proteina_por_alelo_de_risco"], baixo, alto, resumo["pp"]["H4"]


def _confere_citacao_do_pqtl(texto, citacao):
    beta, baixo, alto, h4 = citacao
    assert 0 < baixo < beta < alto, "o intervalo do artefato não contém o próprio ponto"
    frase = (f"+{_br(beta, 4)} DP por alelo (IC +{_br(baixo, 4)} a +{_br(alto, 4)}), "
             f"PP.H4 {_br(h4, 4)}")
    assert frase in texto, f"o plano não traz a citação como o outro braço a publica: {frase!r}"
    # E nenhum dos quatro aparece uma segunda vez, solto, com outro papel.
    for valor in (beta, baixo, alto, h4):
        assert texto.count(_br(valor, 4)) == 1, f"{_br(valor, 4)} aparece fora da citação"
    assert f"(+{_br(beta, 3)} DP)" in texto, "a tabela do §2 cita o mesmo efeito, arredondado"


def test_a_citacao_do_braco_de_proteina_bate_com_o_artefato_daquele_braco():
    """Número citado de outro braço é cópia: se lá mudar, aqui tem de quebrar.

    Erro 58 (E7): a versão anterior só perguntava se as quatro strings existiam, e um
    intervalo invertido contém as mesmas quatro. Agora cada valor vem do campo que o
    nomeia e a frase inteira é casada, na ordem; as trocas ficam plantadas abaixo.
    """
    citacao = _citacao_do_pqtl()
    _confere_citacao_do_pqtl(CORRIDO, citacao)
    beta, baixo, alto, h4 = (_br(v, 4) for v in citacao)
    for de, para in ((f"+{baixo} a +{alto}", f"+{alto} a +{baixo}"),      # intervalo invertido
                     (f"+{beta} DP", f"+{alto} DP"),                      # ponto pelo limite
                     (f"PP.H4 {h4}", f"PP.H4 {beta}"),                    # campo trocado
                     (f"+{beta} DP", f"−{beta} DP")):                     # sinal trocado
        assert de in CORRIDO, de
        with pytest.raises(AssertionError):
            _confere_citacao_do_pqtl(CORRIDO.replace(de, para), citacao)


def test_o_plano_esta_congelado_por_sha256():
    """Plano antes do dado: o selo é o que prova, e ele tem de bater."""
    congelamento = (A / "CONGELAMENTO.md").read_text(encoding="utf-8")
    achado = re.search(r"sha256\s+([0-9a-f]{64})\s+PRE_REGISTRO\.md", congelamento)
    assert achado, "o CONGELAMENTO.md tem de trazer o sha256 do plano"
    real = hashlib.sha256((A / "PRE_REGISTRO.md").read_bytes()).hexdigest()
    assert achado.group(1) == real, "o plano mudou depois de congelado: isso vai para EMENDAS.md"


# "Nenhuma célula … foi lida" e parentes: a afirmação que era falsa (erro 54).
NEGA_A_EXPOSICAO = re.compile(
    r"nenhum(?:a)?\s+(?:valor|dado|célula)\s+de\s+(?:desfecho|log2FC)[^.]{0,60}\blid[oa]\b"
    r"|antes de (?:ler )?qualquer (?:valor|dado) de desfecho"
    r"|cegueira\W{1,6}intacta|continua ceg[oa]\b|nenhum \W?\.xlsx\W? de desfecho"
    r"|não li\W{1,6}nenhuma célula", re.I)
COPIAS_DA_CEGUEIRA = EX.COPIAS


def _sem_citacoes(texto):
    """Tira o que está entre aspas: é como os textos relatam a frase que era falsa."""
    return re.sub(r'"[^"]{0,200}"', " ", " ".join(texto.replace("*", "").split()))


def test_a_exposicao_parcial_esta_declarada_em_todas_as_copias():
    """Doze células de desfecho foram vistas antes da 1ª redação, e o plano negava.

    Duas metades: a declaração exata está no §2 (o que, quando, quais proteínas), sem
    transcrever valor nenhum; e nenhuma cópia volta a afirmar cegueira total.
    """
    sec2 = " ".join(PLANO.split("## 2. ")[1].split("\n## 3. ")[0].split())
    for pedaco in ("12 células de desfecho", "4E-BP1, 5'-NT e AARSD1", "`CJD vs CTRL`",
                   "06:02 UTC", "exposição parcial declarada", "era falso"):
        assert pedaco in sec2, f"o §2 não declara a exposição: falta {pedaco!r}"
    # Erro 95: "o log2FC cai" passava pela lista de verbos de direção. O parágrafo é comparado
    # inteiro com o texto aprovado: nada entra nele sem alguém aprovar.
    exposicao = EX.paragrafo_do_acidente(PLANO)
    aprovadas = json.loads(EX.APROVADAS.read_text(encoding="utf-8"))
    assert exposicao == aprovadas["paragrafo_do_acidente"], "o parágrafo do acidente mudou: releia e aprove"
    # Erro 83: e o próprio texto aprovado não pode trazer algarismo fora desta lista.
    for fixo in ("12 células de desfecho", "31/12/2026", "06:02 UTC", "MOESM4", "4E-BP1, 5'-NT e AARSD1",
                 "01/01/2027", "(erro 54 do", "percentil 90", "30% com q < 0,05", "log2FC",
                 "sintaxina-16", "sintaxina-6", "ENO2", "nas outras 6 comparações"):
        assert fixo in exposicao, f"a declaração perdeu {fixo!r}"
        exposicao = exposicao.replace(fixo, " ")
    sobra = re.search(r"\d", exposicao)
    assert sobra is None, f"o §2 transcreveu um valor: …{exposicao[max(0, sobra.start() - 40):][:60]!r}"
    for arquivo in COPIAS_DA_CEGUEIRA:
        texto = (RAIZ / arquivo).read_text(encoding="utf-8")
        achado = NEGA_A_EXPOSICAO.search(_sem_citacoes(texto))
        assert achado is None, f"{arquivo} volta a negar a exposição: {achado.group(0)!r}"
        # Erro 72: não negar não basta; cada cópia tem de afirmar.
        assert "12 células de" in " ".join(texto.replace("*", "").split()), (
            f"{arquivo} deixou de declarar as 12 células")
        # Erro 91: a lista das 80 candidatas é a outra exposição, e faltava em duas cópias.
        # Num trecho só: soltas, as mesmas palavras já estavam em outra tabela da ARTE_PREVIA.
        assert re.search(r"80 proteínas[^|]{0,200}sintaxina-6 não está[^|]{0,120}derivada dos resultados",
                         " ".join(texto.replace("*", "").split())), f"{arquivo} não declara a lista do MOESM7"
        # Erro 87: "nenhum valor dela" não diz de quem, e lê-se como "da tabela".
        assert "nenhum valor dela foi lido" not in _sem_citacoes(texto).lower(), arquivo
    # O cabeçalho do CONGELAMENTO é o que se lê primeiro: a declaração tem de estar nele.
    selo = " ".join((A / "CONGELAMENTO.md").read_text(encoding="utf-8").split())
    assert ("e **depois** de 12 células de desfecho de três outras proteínas (4E-BP1, 5'-NT e "
            "AARSD1, em `CJD vs CTRL`) terem sido impressas por acidente") in selo
    # Erro 79: a outra exposição sumia deste resumo, que chamava o resto de "estrutura".
    assert ("as colunas de identificação das 80 proteínas candidatas do MOESM7, e com elas que a "
            "sintaxina-6 **não está** nessa lista") in selo
    assert "prova só a sequência do que foi **versionado**" in selo
    assert "prova que o plano é anterior" not in selo
    # Erro 98: toda lista de palavras deixa passar uma ("nenhuma célula foi extraída"). A garantia
    # fechada é o selo de cada cópia; os testes acima só dizem melhor o que está errado.
    atual = EX.retrato()
    assert set(atual["sha256"]) == {*COPIAS_DA_CEGUEIRA, "CHANGELOG.md"} and len(COPIAS_DA_CEGUEIRA) == 5
    assert "Nenhum valor dela foi lido" in " ".join(atual["frases"]["CHANGELOG.md"])
    assert aprovadas == atual, ("releia contra o §2 do plano e rode scripts/exposicao.py --aprova:\n"
                                + "\n".join(EX.mudancas(aprovadas, atual)))


def test_todo_comando_escrito_roda_da_raiz():
    """Erro 104: a ESCADA mandava rodar `liquor_stx6/scripts/…`, que não existe a partir da raiz."""
    vistos = 0
    for arquivo in (*COPIAS_DA_CEGUEIRA, "research/liquor_stx6/REVISAO.md"):
        texto = " ".join((RAIZ / arquivo).read_text(encoding="utf-8").split())
        for caminho in re.findall(r"(?:-I )([\w./-]+\.py)|([\w./-]+\.py)(?= --)", texto):
            vistos += 1
            assert (RAIZ / "".join(caminho)).is_file(), f"{arquivo} manda rodar {''.join(caminho)}, que não existe"
    assert vistos >= 2, "o teste parou de achar os comandos"


def test_a_escada_repete_o_selo_e_nao_traz_medida_sem_codigo():
    """A ESCADA resume o plano: o sha256 é o vigente, e o §4 só tem conclusão qualitativa.

    Erro 76 (E5): o §4 trazia uma tabela medida por scripts que nunca foram versionados.
    """
    escada = (RAIZ / "research" / "programa" / "ESCADA.md").read_text(encoding="utf-8")
    real = hashlib.sha256((A / "PRE_REGISTRO.md").read_bytes()).hexdigest()
    sec2 = escada.split("## 2. ")[1].split("\n## 3. ")[0]
    assert re.findall(r"\b[0-9a-f]{64}\b", sec2) == [real], "o §2 não cita o sha256 vigente"
    sec4 = escada.split("## 4. ")[1].split("\n## 5. ")[0]
    assert "A recalcular no início do PR E" in sec4
    sem_referencia = re.sub(r"erro \d+", " ", sec4)
    assert not re.search(r"\d", sem_referencia.replace("sCJD", "")), "o §4 voltou a ter número sem código"


def test_os_grupos_sao_os_publicados(poder):
    """126 casos e 42 controles: é daqui que sai todo o resto."""
    assert poder["grupos"] == {"MM(V)1": 42, "VV2": 42, "MV2K": 42, "CTRL": 42}
    assert poder["casos"] == 126
    # 797 é contagem de ENSAIOS, não de proteínas: a NPPB tem dois ensaios, então as
    # proteínas distintas são 796. O universo de testes do Bonferroni é 797 porque são
    # 797 testes. Congelar 797 como "proteínas" errava a unidade em uma proteína.
    assert poder["ensaios_no_painel"] == 797 and poder["comparacoes_na_tabela"] == 7
    assert poder["proteinas_distintas_no_painel"] == 796
    assert poder["alfa_primario_unilateral"] == 0.05
    assert "126 casos" in CORRIDO and "42 controles" in CORRIDO


# ------------------------------------------------------------- poder e escala

def test_o_mde_bate_com_a_t_nao_central_do_scipy(poder):
    """Segunda rota: o MDE do script contra `scipy.stats.nct`, linha a linha.

    O script usa a representação integral porque o `nct` do scipy devolve NaN na
    cauda inferior com não-centralidade alta (o termo bilateral do caso
    Bonferroni). Onde o `nct` é finito, ele é a conferência.
    """
    for L in poder["linhas"]:
        gl, f = L["graus_de_liberdade"], sqrt(1 / L["n1"] + 1 / L["n2"])
        assert L["fator_se_sobre_s_sem_ajuste"] == pytest.approx(f, abs=5e-7)
        # Unilateral: o nct é finito nos dois lados da conta.
        tc = float(stats.t.isf(0.05, gl))
        alvo = float(stats.nct.sf(tc, gl, L["mde_unilateral_0_05"] / f))
        assert alvo == pytest.approx(0.80, abs=2e-3), L["comparacao"]
        # E o limiar invariante é o MDE medido em não-centralidade, não em DP.
        assert L["limiar_tost_unilateral_0_05"] == pytest.approx(
            L["mde_unilateral_0_05"] / f, abs=2e-3), L["comparacao"]
        # Bilateral a 0,05: idem.
        tc2 = float(stats.t.isf(0.025, gl))
        alvo2 = float(stats.nct.sf(tc2, gl, L["mde_bilateral_0_05"] / f))
        assert alvo2 == pytest.approx(0.80, abs=3e-3), L["comparacao"]
        assert L["margem_de_equivalencia"] == L["mde_unilateral_0_05"], L["comparacao"]
    primario = [L for L in poder["linhas"] if "primário" in L["comparacao"]]
    assert len(primario) == 1, "um desfecho primário, não dois"
    assert (primario[0]["n1"], primario[0]["n2"]) == (126, 42)
    assert primario[0]["graus_de_liberdade"] == 126 + 42 - 1 - 3
    # E os números do plano são exatamente os que o script imprimiu.
    # Erro 61: conferir que cada número existe em algum lugar aceitava as colunas do
    # Bonferroni trocadas numa linha. Agora a linha inteira da tabela tem de casar.
    subtipo = [L for L in poder["linhas"] if L["n1"] == 42 and L["n2"] == 42]
    assert len(subtipo) == 6
    for rotulo, L, enfase in (("**sCJD vs CTRL (primário)**", primario[0], "**"),
                              ("cada subtipo vs CTRL", subtipo[0], ""),
                              ("subtipo vs subtipo", subtipo[-1], "")):
        linha = (f"| {rotulo} | {L['n1']} + {L['n2']} | {L['graus_de_liberdade']} | "
                 f"{enfase}{_br(L['mde_unilateral_0_05'], 3)} DP{enfase} | "
                 f"{_br(L['mde_bonferroni_797_unilateral'], 3)} DP | "
                 f"{_br(L['mde_bonferroni_797_bilateral'], 3)} DP |")
        assert linha in PLANO, f"a linha do §6 não bate com o recalculado: {linha!r}"


def test_o_mde_de_bonferroni_bate_por_simulacao(poder):
    """Onde o `nct` devolve NaN, a rota independente é simular o próprio t."""
    for L in poder["linhas"]:
        gl, f = L["graus_de_liberdade"], sqrt(1 / L["n1"] + 1 / L["n2"])
        tc = float(stats.t.isf(0.05 / 797 / 2, gl))
        assert np.isnan(stats.nct.cdf(-tc, gl, L["mde_bonferroni_797_bilateral"] / f)), (
            "se o scipy passou a calcular esta cauda, simplifique o script")
        simulado = _poder_simulado(tc, gl, L["mde_bonferroni_797_bilateral"] / f, 2)
        assert simulado == pytest.approx(0.80, abs=6e-3), L["comparacao"]


def test_o_poder_bate_por_simulacao_e_o_texto_cita_o_numero_impresso(poder):
    """O poder por tamanho de efeito, recalculado por simulação, e a frase que ele obriga."""
    gl, f = 164, sqrt(1 / 126 + 1 / 42)
    tc = float(stats.t.isf(0.05, gl))
    for d_txt, valor in poder["poder_no_primario_se_o_efeito_for"].items():
        assert _poder_simulado(tc, gl, float(d_txt) / f, 1) == pytest.approx(valor, abs=5e-3), d_txt
        # Erro 62: a simulação tem erro de milésimos, e trocar a t pela normal na conta
        # do poder cabia nele. O `nct` é finito aqui e fecha na precisão publicada.
        assert float(stats.nct.sf(tc, gl, float(d_txt) / f)) == pytest.approx(valor, abs=5.1e-4), d_txt
        # Procurar o percentual solto não liga nada: "30%" já aparece no §8 e no §10 por
        # outro motivo, então trocar entre si os percentuais de 0,2 e 0,6 DP passava.
        # O par tem de aparecer JUNTO, efeito e percentual na mesma frase.
        par = f"{_br(float(d_txt), 1)} DP → **{round(valor * 100)}%**"
        assert par in CORRIDO, f"o plano não liga {d_txt} DP ao seu poder: falta {par!r}"
    # A frase do relatório tem de citar o percentual impresso, não um adjetivo.
    # A primeira versão dizia "menos da metade das vezes" para 0,3 DP, com 51,3%
    # impresso duas linhas acima: contradição dentro do próprio documento.
    p03 = poder["poder_no_primario_se_o_efeito_for"]["0.3"]
    assert p03 > 0.50, "se o poder caiu abaixo de 0,50, reveja a frase do §6"
    assert "menos da metade" not in CORRIDO, "a frase contradizia o número impresso"
    assert f"cerca de metade das vezes ({round(p03 * 100)}%)" in CORRIDO
    assert "não exclui" in CORRIDO


def test_os_quantis_sao_da_t_e_nao_da_normal(poder):
    """A aproximação normal subestima o MDE; o teste impede a volta dela."""
    gl, f = 164, sqrt(1 / 126 + 1 / 42)
    for chave, alfa, lados in (("mde_unilateral_0_05", 0.05, 1),
                               ("mde_bonferroni_797_bilateral", 0.05 / 797, 2),
                               ("mde_bonferroni_797_unilateral", 0.05 / 797, 1)):
        normal = (stats.norm.isf(alfa / lados) + stats.norm.isf(0.20)) * f
        do_script = [L for L in poder["linhas"] if "primário" in L["comparacao"]][0][chave]
        assert do_script > normal, f"{chave}: a t tem de dar mais que a normal"
    # Na cauda de Bonferroni a diferença é material, não decorativa.
    normal_bonf = (stats.norm.isf(0.05 / 797 / 2) + stats.norm.isf(0.20)) * f
    do_script = [L for L in poder["linhas"] if "primário" in L["comparacao"]][0]["mde_bonferroni_797_bilateral"]
    assert do_script - normal_bonf > 0.02
    assert poder["distribuicao"].startswith("t e t não central")


def test_a_conversao_de_npx_para_dp_e_cota_inferior(poder):
    """|d| = t^-1(1-P/2) * sqrt((1/n1+1/n2)/(1-R2g)), com R2g não publicado."""
    conv = poder["conversao_npx_para_desvio_padrao"]
    assert conv["e_cota_inferior"] is True
    f = sqrt(1 / 126 + 1 / 42)
    for p_txt, d in conv["exemplos_de_p_no_primario"].items():
        esperado = float(stats.t.isf(float(p_txt) / 2, 164)) * f
        assert d == pytest.approx(esperado, abs=5e-4), p_txt
        # Idem: procurar 0,352 e 0,464 soltos aceita os dois rótulos TROCADOS, porque
        # ambos continuam presentes. O par P→DP tem de vir junto.
        pt = ("0,00001" if float(p_txt) < 1e-4 else
              _br(float(p_txt), len(p_txt.split(".")[1])))
        par = f"| p = {pt} | {_br(d, 3)} DP |"
        assert par in CORRIDO, f"o plano não liga P a DP: falta {par!r}"
    # Cota mesmo: qualquer R2g > 0 aumenta o |d| compatível com o mesmo P.
    base = PD.d_de_p(0.01, 126, 42)
    for r2g in (0.05, 0.10, 0.20):
        assert PD.d_de_p(0.01, 126, 42, r2g) > base
        assert PD.inflacao(r2g) > 1
    assert PD.inflacao(0.0) == 1.0
    with pytest.raises(ValueError):
        PD.inflacao(1.0)
    # E o plano declara a fórmula certa e o que o s é.
    assert "1 - R2g" in CORRIDO or "1 − R²" in CORRIDO
    assert "desvio-padrão residual do modelo ajustado" in CORRIDO
    assert "cota inferior" in CORRIDO


def test_o_veredito_positivo_exige_as_tres_condicoes_do_plano(poder):
    """§10 exige p, percentil e controle positivo. O código exigia só o p.

    Com `t_obs = 3`, controle passando e percentil 55, a função devolvia
    "efeito na direcao prevista" enquanto a tabela congelada manda
    "indeterminado". O código prometia mais que o plano.
    """
    n1, n2 = 126, 42
    assert PD.veredito(3.0, n1, n2, controle_positivo=True) == "indeterminado", (
        "sem percentil, o estado positivo não pode ser devolvido"
    )
    assert PD.veredito(3.0, n1, n2, percentil=55, controle_positivo=True) == "indeterminado"
    # Controle positivo reprovado é a PARADA do §8, que precede a tabela inteira.
    for t_obs in (3.0, 0.0, -2.0, -10.0):
        assert PD.veredito(t_obs, n1, n2, percentil=95,
                           controle_positivo=False) == "parado pelo controle positivo", t_obs
    assert "parado pelo controle positivo" in poder["equivalencia"]["estados_do_veredito"]
    assert PD.veredito(3.0, n1, n2, percentil=90, controle_positivo=True) == "efeito na direcao prevista"
    assert PD.veredito(3.0, n1, n2, percentil=95, controle_positivo=True) == "efeito na direcao prevista"
    # Erro 65: o corte só era testado em 55 e 90, e a ausência de controle só sem percentil.
    for percentil in (80, 89, 89.99):
        assert PD.veredito(3.0, n1, n2, percentil=percentil,
                           controle_positivo=True) == "indeterminado", percentil
    # Erro 106: o controle reprovado chega como `np.False_`, e sem controle conferido não se lê nada.
    for t_obs in (3.0, 0.0, -2.0):
        for reprovado in (np.bool_(False), (np.array([1.0, -1.0]) > 0).all()):
            assert PD.veredito(t_obs, n1, n2, percentil=95,
                               controle_positivo=reprovado) == "parado pelo controle positivo", t_obs
        assert PD.veredito(t_obs, n1, n2, percentil=95, controle_positivo=np.bool_(True)) == PD.veredito(
            t_obs, n1, n2, percentil=95, controle_positivo=True)
        for ausente in (None, 0, 1, "sim"):
            with pytest.raises(TypeError):
                PD.veredito(t_obs, n1, n2, percentil=95, controle_positivo=ausente)
    # Os outros estados não dependem dessas condições.
    assert PD.veredito(-2.0, n1, n2, controle_positivo=True) == "efeito na direcao contraria"
    assert PD.veredito(0.0, n1, n2, controle_positivo=True) == "limite estreito"


def test_a_direcao_contraria_nao_afirma_efeito_fora_da_margem(poder):
    """TOST que não passa é ausência de demonstração, não demonstração de ausência.

    O §10 dizia que a direção contrária põe o efeito "fora da margem". Com
    `t_obs = -2` o IC90 é [-0,651; -0,062] DP, que ainda CRUZA a margem: o estado
    diz que equivalência não foi demonstrada, e nada além disso.
    """
    n1, n2 = 126, 42
    gl = PD._gl(n1, n2)
    tc = PD._t_critico(PD.ALFA_PRIMARIO, 1, gl)
    f = PD.fator(n1, n2, 0.0)
    baixo, alto = (-2.0 - tc) * f, (-2.0 + tc) * f
    assert baixo < -0.445 < alto, "o IC90 deste caso tem de cruzar a margem"
    assert PD.veredito(-2.0, n1, n2, controle_positivo=True) == "efeito na direcao contraria"
    assert "equivalência não demonstrada" in CORRIDO
    # A ênfase do markdown separava o "não" da frase ("isto *não* diz que..."), e foi
    # por isso que a 1ª versão deste guarda largou o "não" e passou a aceitar tanto a
    # negação quanto a afirmação. A correção é tirar a ênfase antes de casar, não
    # afrouxar a asserção.
    sem_enfase = CORRIDO.replace("*", "").replace("_", "")
    negacao = "não diz que o efeito está fora da margem"
    assert negacao in sem_enfase, "o §10 tem de NEGAR que o efeito esteja fora da margem"
    assert "diz que o efeito está fora da margem" not in sem_enfase.replace(negacao, " "), (
        "o §10 afirma o que deveria negar"
    )
    assert "ausência de demonstração, não demonstração de ausência" in CORRIDO


def test_a_aritmetica_escrita_no_plano_fecha_em_dois_passos():
    """O teste calculava 797+31 e o texto escrevia 770+31, que dá 801.

    A mesma divergência de cópia de sempre, agora entre um teste certo e a prosa
    ao lado dele. O plano tem de trazer os dois passos separados.
    """
    assert "770 linhas de painel único + 27 linhas multi-painel =" in CORRIDO
    assert "797 linhas + 31 fatias extras = 828 ensaios" in CORRIDO
    # O erro 24 foi em PROSA — "770 ensaios de painel único mais 31 fatias extras dá os
    # 828" — e não contém a string "770 + 31". Proibir só a forma simbólica deixava
    # passar exatamente o jeito como o erro aconteceu. Agora qualquer 770 fora do passo
    # correto reprova, simbólico ou verbal.
    # A âncora parava no "=", então trocar o resultado por "999 linhas" passava.
    assert "770 linhas de painel único + 27 linhas multi-painel = 797 linhas" in CORRIDO, (
        "a primeira soma tem de trazer o resultado, não só as parcelas"
    )
    restante = CORRIDO.replace(
        "770 linhas de painel único + 27 linhas multi-painel = 797 linhas", " ")
    restante = restante.replace('"770 + 31"', " ")
    assert "770" not in restante, (
        "o plano traz um 770 fora do passo declarado: a soma de dois passos é a única "
        "forma permitida, porque 770 + 31 = 801 e não 828"
    )


def test_nenhuma_copia_atribui_causa_a_falha_do_controle_positivo():
    """A atribuição saiu de um lugar e ficou no outro. De novo."""
    for errada in ("o que está errado é a minha extração ou o sinal do beta",
                   "está errado é a minha extração"):
        assert errada not in CORRIDO, f"o plano voltou a presumir a causa: {errada}"
    assert "sem presumir a causa" in CORRIDO
    assert ("**nada mais é interpretado** — e o critério, sozinho, não diz por quê: segue-se o "
            "procedimento de investigação") in CORRIDO
    # Erros 69, 97 e 101: procurar o conectivo ("porque", "deve-se a", "explica") deixa sempre um de
    # fora. Fecha-se pelo objeto: só estas três frases, todas do plano, falam da extração ou do sinal.
    aprovadas = (
        "falha sem que extração, sinal ou biologia estejam errados, porque q e percentil também dependem de poder",
        "até investigar extração, sinal do beta, detectabilidade e poder — nesta ordem, e sem presumir a causa",
        "(extração, sinal do beta, detectabilidade, poder), sem presumir a causa")
    for arquivo in COPIAS_DA_CEGUEIRA:
        texto = " ".join((RAIZ / arquivo).read_text(encoding="utf-8").split())
        if arquivo.endswith("PRE_REGISTRO.md"):
            for frase in aprovadas:
                assert texto.count(frase) == 1, frase
                texto = texto.replace(frase, " ")
        fora = re.search(r".{0,60}(?:\bextraç(?:ão|ões)\b|\bsinal do beta\b).{0,60}", texto, re.I)
        assert fora is None, f"{arquivo} fala da extração ou do sinal fora das frases aprovadas: {fora.group(0)!r}"


def test_a_margem_fixa_exclui_nos_dois_lados(poder):
    """A correção da cauda única não tinha alcançado esta função.

    `equivalencia_a_margem_fixa` foi escrita no mesmo commit que corrigiu
    `equivalencia_invariante`, e repetiu o erro: `cota` é distância com sinal, não
    módulo, então `t_obs = -10` devolvia "indeterminada" para um IC90 de
    [-2,08; -1,49] DP, fora da margem por qualquer R2g.
    """
    n1, n2 = 126, 42
    for t_obs in (-10.0, -3.0, -2.0):
        assert PD.equivalencia_a_margem_fixa(t_obs, n1, n2, 0.445) == "excluida", t_obs
    # Simetria com o lado positivo, que já funcionava.
    for t_obs in (0.0, 0.5, 2.0, 10.0):
        assert (PD.equivalencia_a_margem_fixa(t_obs, n1, n2, 0.445)
                == PD.equivalencia_a_margem_fixa(-t_obs, n1, n2, 0.445)), t_obs
    assert PD.equivalencia_a_margem_fixa(0.0, n1, n2, 0.445) == "indeterminada"


def test_as_decisoes_mudam_exatamente_na_fronteira():
    """Erro 107: os testes só olhavam longe da fronteira, e cinco contas erradas passavam.

    `t` bilateral no veredito, IC95 ou IC80 na margem fixa e inflação ao quadrado em `d_de_p` não
    mudam nada em t_obs = ±2, ±3 e ±10. Aqui os cortes vêm do scipy, não do script.
    """
    n1, n2, gl = 126, 42, 164
    tc, f0 = float(stats.t.isf(0.05, gl)), sqrt(1 / n1 + 1 / n2)
    previsto, contrario = "efeito na direcao prevista", "efeito na direcao contraria"
    for t_obs, estado in ((tc + 1e-3, previsto), (tc - 1e-3, "indeterminado"),
                          (-tc - 1e-3, contrario), (-tc + 1e-3, "indeterminado")):
        assert PD.veredito(t_obs, n1, n2, percentil=95, controle_positivo=True) == estado, t_obs
    corte = 0.445 / f0 - tc
    for t_obs, estado in ((corte + 1e-3, "excluida"), (corte - 1e-3, "indeterminada")):
        for sinal in (1, -1):
            assert PD.equivalencia_a_margem_fixa(sinal * t_obs, n1, n2, 0.445) == estado, sinal * t_obs
    for p in (0.5, 0.05, 0.01, 1e-5):
        for r2g in (0.0, 0.05, 0.10, 0.20, 0.50):
            esperado = float(stats.t.isf(p / 2, gl)) * f0 / sqrt(1 - r2g)
            assert PD.d_de_p(p, n1, n2, r2g) == pytest.approx(esperado, rel=1e-9), (p, r2g)


# ------------------------------------------------ a regra do TOST, lida como expressão
#
# Erro 55 (E1): o guarda anterior apagava parênteses e casava texto, e com isso
# `abs(t_obs + t_crit) < limiar` (errada) e `abs(t_obs) + t_crit < limiar` (certa)
# viravam a mesma string. Aqui nenhuma grafia é comparada com grafia: cada comparação
# escrita no código ou na prosa vira árvore (`ast`), é AVALIADA numa grade de `t_obs` que
# inclui a fronteira, e o que se compara é a tabela-verdade. Duas grafias equivalentes
# passam; uma regra diferente reprova, escrita como for.

_TC, _LIM, _F = 1, 3, 2                       # t_crit, limiar e fator, em inteiros exatos
_GRADE = [k / 2 for k in range(-16, 17)]      # contém ±2, a fronteira, e valores além dela
_LIMIAR_EM_NUMERO = {2.4968, 2.5}
_MARGEM_EM_NUMERO = {0.445}
# As únicas chamadas com argumento que uma regra pode trazer: o fator do melhor caso e o limiar do
# primário, unilateral. Qualquer outro argumento é outro desenho, e levanta.
_CHAMADAS_APROVADAS = {"fator(0)": "F", "limiar_tost(alfa,1,gl,poder)": "LIM"}
# O que pode encostar numa fórmula sem mudar a conta: letra, pontuação e marca de tabela.
_VIZINHO = set(".,;:!?()[]{}'\"“”—–§¦⟹_#\\")


def _tabela(regra):
    return tuple(bool(regra(t)) for t in _GRADE)


REGRA_TOST = _tabela(lambda t: abs(t) + _TC < _LIM)
CAUDA_ALTA = _tabela(lambda t: t + _TC < _LIM)
CAUDA_BAIXA = _tabela(lambda t: t - _TC > -_LIM)
EXCLUI_ALTA = _tabela(lambda t: t + _TC >= _LIM)
EXCLUI_BAIXA = _tabela(lambda t: t - _TC <= -_LIM)
DIRECAO_PREVISTA = _tabela(lambda t: t > _TC)
DIRECAO_CONTRARIA = _tabela(lambda t: -t > _TC)


class _Canonico(ast.NodeTransformer):
    """Nomes do script e números publicados viram T, TC, LIM, F. Outro nome levanta."""

    NOMES = {"t_obs": "T", "tc": "TC", "t_crit": "TC", "t_critico": "TC", "lim": "LIM",
             "limiar": "LIM", "limiar_tost": "LIM", "fator": "F", "f0": "F", "f": "F",
             "margem": "MARGEM", "margem_dp": "MARGEM"}

    def visit_Name(self, no):
        if no.id not in self.NOMES:
            raise ValueError(f"nome desconhecido na regra: {no.id}")
        return ast.Name(self.NOMES[no.id], ast.Load())

    def visit_Call(self, no):
        nome = getattr(no.func, "id", None)
        # Erro 100: os argumentos eram jogados fora, e `limiar_tost(0,05, 2, 164)` virava o limiar.
        if ast.unparse(no).replace(" ", "") in _CHAMADAS_APROVADAS:
            return ast.Name(_CHAMADAS_APROVADAS[ast.unparse(no).replace(" ", "")], ast.Load())
        if nome != "abs" or len(no.args) != 1:
            raise ValueError(f"chamada desconhecida na regra: {nome}")
        return ast.Call(ast.Name("abs", ast.Load()), [self.visit(no.args[0])], [])

    def visit_Constant(self, no):
        if no.value in _LIMIAR_EM_NUMERO:
            return ast.Name("LIM", ast.Load())
        if no.value in _MARGEM_EM_NUMERO:
            return ast.Name("MARGEM", ast.Load())
        raise ValueError(f"número que não é o limiar nem a margem: {no.value}")


def _tabela_da_arvore(no):
    """Tabela-verdade de uma expressão. Nome, chamada ou número estranho levanta."""
    limpo = _Canonico().visit(ast.parse(ast.unparse(no), mode="eval").body)
    codigo = compile(ast.fix_missing_locations(ast.Expression(limpo)), "<regra>", "eval")
    fixo = {"__builtins__": {}, "abs": abs, "TC": _TC, "LIM": _LIM, "F": _F, "MARGEM": _LIM * _F}
    return _tabela(lambda t: eval(codigo, fixo | {"T": t}))


_PECA = re.compile(
    r"\s*(t_obs|t_crit(?:ico)?|limiar(?:_tost)?|margem(?:_dp)?|fator|lim|tc|abs|"
    r"\d+\.\d+|\d+|<=|>=|[<>()+*-])(?![\w])|\s*([<>()+*-])")
_COMPARA = {"<", ">", "<=", ">="}
# As únicas comparações vizinhas de `t_obs` que não o trazem: o exemplo numérico do §5 e a decisão
# em DP do script, que `test_a_margem_fixa_exclui_nos_dois_lados` confere pelo comportamento.
_SEM_T_OBS = ("-8.35 < 2.50", "fora = superior >= margem_dp or inferior <= -margem_dp")


def _para_ascii(texto):
    """Markdown e tipografia viram a grafia do Python, sem apagar nenhum limite de módulo."""
    linhas = []
    for linha in texto.replace("\\|", "¦").split("\n"):
        # Em linha de tabela o pipe sem barra separa células; fora dela, é módulo.
        linhas.append(linha.replace("|", " § " if linha.strip().startswith("|") else "¦"))
    texto = "\n".join(linhas).replace("`", " ").replace("**", " ").replace("‖", "¦")
    # Barra dupla colada na fórmula é módulo; solta entre espaços é o "ou" (erro 89).
    texto = re.sub(r"¦¦(?=\S)|(?<=\S)¦¦", "¦", texto)
    for de, para in (("≤", "<="), ("≥", ">="), ("⩽", "<="), ("⩾", ">="), ("&lt;", "<"), ("&gt;", ">"),
                     ("−", "-"), ("·", "*"), ("×", "*"), ("⋅", "*")):
        texto = texto.replace(de, para)
    texto = re.sub(r"¦([^¦\n]{1,60})¦", r"abs(\1)", texto)
    texto = re.sub(r"(\d),(\d)", r"\1.\2", texto)
    for chamada in _CHAMADAS_APROVADAS:
        nome, dentro = chamada[:-1].split("(")
        texto = re.sub(rf"\b{nome}\s*\(\s*" + r"\s*,\s*".join(map(re.escape, dentro.split(","))) + r"\s*\)",
                       nome, texto)
    return texto


def _confere_sobras(antes, depois, texto_antes, texto_depois, trecho):
    """Erro 100: o que fica de fora da fórmula lida não pode ser parte da conta.

    `… < limiar / 2` era lida como `… < limiar`, e `… < limiar(0,05, 2)` também.
    """
    # Algarismo à esquerda só sobra quando é fim de palavra ("IC90"): número solto já é peça.
    vizinhos = (re.sub(r"\d$", "", texto_antes.rstrip()[-1:]), texto_depois.lstrip()[:1])
    if (set(antes + depois) - {"(", ")"} or (depois[:1] == ["("] and not trecho[-1][0].isdigit())
            or any(v and not (v.isalpha() or v in _VIZINHO) for v in vizinhos)):
        raise ValueError(f"fórmula do TOST lida só em parte: {antes} {trecho} {depois} entre {vizinhos}")


def _comparacoes_em_texto(texto):
    """Toda comparação com `t_obs` e `t_crit` escrita num texto, como tabela-verdade.

    Cada item traz também o texto que vem entre ela e a comparação anterior: é ali que mora
    o "ou" ou o "e" que liga uma cauda à outra.

    Falha fechada: `t_obs` ou `t_crit` ao lado de um sinal de comparação que não vire
    expressão conhecida levanta, em vez de ser ignorado.
    """
    texto = _para_ascii(texto)
    achadas, lidos, feito, anterior = [], [], 0, 0
    for m in re.finditer(r"t_obs|t_crit", texto):
        if m.start() < feito:
            continue
        # Recua até o começo da sequência de peças de fórmula que contém esta ocorrência.
        ini = m.start()
        for k in range(m.start(), max(-1, m.start() - 80), -1):
            if k and texto[k - 1].isalnum() and texto[k].isalnum():
                continue                        # o 90 de "IC90" não é peça da fórmula
            pos, vivo = k, True
            while vivo and pos < m.start():
                peca = _PECA.match(texto, pos)
                vivo = peca is not None and peca.end() > pos
                pos = peca.end() if vivo else pos
            if vivo and pos >= m.start() and _PECA.match(texto, k):
                ini = k
        fim, pecas = ini, []
        while (peca := _PECA.match(texto, fim)) is not None:
            pecas.append(peca.group(0).strip())
            fim = peca.end()
        feito = max(fim, m.end())
        lidos.append((ini, fim))
        if not _COMPARA & set(pecas):
            continue
        # Erro 89: a comparação sem `t_crit` (`|t_obs| < 2,4968`) ou com `t_obs` escrito de outro
        # jeito (`|t| + t_crit < …`) era pulada em silêncio. Agora é lida, ou levanta.
        if "t_obs" not in pecas or "¦" in (texto[:ini].rstrip(" ")[-1:], texto[fim:].lstrip(" ")[:1]):
            raise ValueError(f"fórmula do TOST pela metade: {texto[max(0, ini - 20):fim + 5]!r}")
        # Sobra de pontuação nas pontas ("… ≥ 0,445 (a ponta…") sai por tentativa.
        tentativas = [(a, b) for a in range(len(pecas)) for b in range(len(pecas), a, -1)]
        for a, b in sorted(tentativas, key=lambda ab: ab[0] - ab[1]):
            trecho = pecas[a:b]
            if not ({"t_obs"} <= set(trecho) and _COMPARA & set(trecho)):
                continue
            try:
                no = ast.parse(" ".join(trecho), mode="eval").body
            except SyntaxError:
                continue
            if isinstance(no, ast.Compare):
                _confere_sobras(pecas[:a], pecas[b:], texto[:ini], texto[fim:], trecho)
                achadas.append((_tabela_da_arvore(no), " ".join(trecho), texto[anterior:ini]))
                anterior = fim
                break
        else:
            raise ValueError(f"comparação com t_obs e t_crit ilegível: {' '.join(pecas)!r}")
    # Erro 94: um operador fora do vocabulário (`×`, a vírgula de `max(t_obs, 0)`) quebrava a
    # leitura antes do sinal, e a comparação era pulada. Agora a conta é fechada pelo outro lado:
    # todo `<` ou `>` a até 60 caracteres de `t_obs` ou `t_crit` tem de ter sido lido acima.
    conhecidos = [f.span() for frase in _SEM_T_OBS for f in re.finditer(re.escape(frase), texto)]
    for m in re.finditer(r"[<>]", texto):
        if any(a <= m.start() < b for a, b in lidos + conhecidos):
            continue
        perto = texto[max(0, m.start() - 60):m.start() + 61]
        if re.search(r"t_obs|t_crit", perto):
            raise ValueError(f"comparação perto de t_obs ou t_crit que o varredor não leu: {perto!r}")
    return achadas


def _confere_regras(nome, texto, exige_regra=True):
    """Só a regra certa, ou uma cauda acompanhada da outra, pode estar escrita."""
    tabelas = _comparacoes_em_texto(texto)
    permitidas = {REGRA_TOST, CAUDA_ALTA, CAUDA_BAIXA, EXCLUI_ALTA, EXCLUI_BAIXA,
                  DIRECAO_PREVISTA, DIRECAO_CONTRARIA}
    for tabela, grafia, _ in tabelas:
        assert tabela in permitidas, f"{nome} ensina uma regra que não é o TOST: {grafia!r}"
    conta = [t for t, _, _ in tabelas].count
    assert conta(CAUDA_ALTA) == conta(CAUDA_BAIXA), f"{nome} dá uma cauda do TOST sem a outra"
    assert conta(EXCLUI_ALTA) == conta(EXCLUI_BAIXA), (
        f"{nome} dá a exclusão em DP só por uma cauda: t_obs = −10 ficaria 'não excluído'")
    # Erro 78: as duas caudas presentes não bastam, importa como se ligam. Equivalência é
    # conjunção (um "ou" aceitaria t_obs = −10); exclusão é disjunção (um "e" nunca excluiria).
    seguidas = zip(tabelas, tabelas[1:])
    pares = [({a[0], b[0]}, re.search(r"\b(?:ou|or)\b|\|\||¦¦", b[2], re.I)) for a, b in seguidas]
    for par, ou in pares:
        if par == {CAUDA_ALTA, CAUDA_BAIXA}:
            assert ou is None, f"{nome} liga as caudas do TOST por 'ou'"
        if par == {EXCLUI_ALTA, EXCLUI_BAIXA}:
            assert ou, f"{nome} não liga as caudas da exclusão por 'ou'"
    for alta, baixa in ((CAUDA_ALTA, CAUDA_BAIXA), (EXCLUI_ALTA, EXCLUI_BAIXA)):
        assert sum(p == {alta, baixa} for p, _ in pares) >= conta(alta), (
            f"{nome} separa as duas caudas: não dá para ler como se ligam")
    assert not exige_regra or conta(REGRA_TOST) >= 1, f"{nome} não traz a regra certa"


def _decisoes_do_tost(fonte):
    """As comparações com o limiar, por função, no código do script."""
    decisoes = {}
    for funcao in ast.parse(fonte).body:
        if not isinstance(funcao, ast.FunctionDef):
            continue
        for no in ast.walk(funcao):
            if isinstance(no, ast.Compare) and any(
                    isinstance(x, ast.Name) and x.id in {"lim", "limiar", "limiar_tost"}
                    for x in ast.walk(no)):
                decisoes.setdefault(funcao.name, []).append(no)
    return decisoes


def _confere_decisoes(fonte):
    decisoes = _decisoes_do_tost(fonte)
    assert set(decisoes) == {"equivalencia_invariante", "veredito"}, sorted(decisoes)
    for nome, nos in decisoes.items():
        assert len(nos) == 1, f"{nome} compara com o limiar {len(nos)} vezes"
        assert _tabela_da_arvore(nos[0]) == REGRA_TOST, (
            f"{nome} decide por outra regra: {ast.unparse(nos[0])}")


def _confere_comportamento(PD_):
    """A decisão contra o TOST do statsmodels, em amostras com o `t_obs` pedido.

    Rota independente: `ttost_ind` recebe dados e limites, não conhece `|t| + t_crit`.
    Amostras de 124 e 42 dão os mesmos 164 graus de liberdade do modelo do primário, e
    o limiar vem da t não central do scipy, não da integral do script.
    """
    weightstats = pytest.importorskip("statsmodels.stats.weightstats")
    gl = 164
    tc = float(stats.t.isf(0.05, gl))
    limiar = float(optimize.brentq(lambda k: stats.nct.sf(tc, gl, k) - 0.80, 1, 5, xtol=1e-12))
    r = np.random.default_rng(20270101)
    a, b = r.normal(size=124), r.normal(size=42)
    a, b = a - a.mean(), b - b.mean()
    ep = sqrt((a @ a + b @ b) / gl) * sqrt(1 / 124 + 1 / 42)
    borda = limiar - tc
    casos = [0.0, 0.3, borda - 1e-3, borda + 1e-3, 1.2, tc, limiar, 2 * tc, 10.0]
    for t_obs in casos + [-t for t in casos]:
        p = weightstats.ttost_ind(a + t_obs * ep, b, -limiar * ep, limiar * ep)[0]
        assert PD_.equivalencia_invariante(t_obs, 126, 42) == (p < 0.05), (
            f"t_obs = {t_obs:.4f}: o statsmodels dá p = {p:.4f} e o script discorda")
        # `veredito` tem a sua própria comparação: tem de dizer o mesmo.
        assert (PD_.veredito(t_obs, 126, 42, controle_positivo=True) == "limite estreito") == (p < 0.05), t_obs


def _confere_fronteira(PD_, monkeypatch):
    """Na igualdade exata não há equivalência: `<`, não `<=`."""
    tc = PD_._t_critico(0.05, 1, 164)
    monkeypatch.setattr(PD_, "limiar_tost", lambda *a, **k: 1.0 + tc)
    for t_obs in (1.0, -1.0):
        assert not PD_.equivalencia_invariante(t_obs, 126, 42), "igualdade não é equivalência"
        assert PD_.veredito(t_obs, 126, 42, controle_positivo=True) != "limite estreito"


def test_a_decisao_do_tost_e_a_regra_certa_pela_arvore_e_pelo_comportamento(monkeypatch):
    """As duas decisões do script: pela árvore sintática, pelo statsmodels e na fronteira."""
    _confere_decisoes((A / "scripts" / "poder.py").read_text(encoding="utf-8"))
    _confere_comportamento(PD)
    _confere_fronteira(PD, monkeypatch)


REGRAS_ERRADAS = ("abs(t_obs + tc) < {L}", "t_obs + tc < {L}", "abs(t_obs) - tc < {L}",
                  "abs(t_obs) + tc > {L}", "abs(t_obs) + tc <= {L}", "(t_obs + tc) < {L}",
                  "abs(t_obs - tc) < {L}", "tc + t_obs < {L}", "{L} > t_obs + tc")
REGRAS_EQUIVALENTES = ("(abs(t_obs) + tc) < {L}", "{L} > abs(t_obs) + tc", "tc + abs(t_obs) < {L}")


def _poder_com(regra):
    """`poder.py` com a decisão trocada nas duas funções, como texto e como módulo."""
    fonte = (A / "scripts" / "poder.py").read_text(encoding="utf-8")
    for L in ("limiar_tost(alfa, 1, gl, poder)", "lim"):
        certa = f"abs(t_obs) + tc < {L}"
        assert fonte.count(certa + (":" if L == "lim" else ")")) == 1, certa
        fonte = fonte.replace(certa, regra.format(L=L))
    mod = types.ModuleType("poder_mutado")
    mod.__file__ = str(A / "scripts" / "poder.py")
    exec(compile(fonte, "poder_mutado.py", "exec"), mod.__dict__)
    return fonte, mod


@pytest.mark.parametrize("regra", REGRAS_ERRADAS)
def test_toda_regra_errada_do_tost_reprova(regra, monkeypatch):
    """Cada mutação cai na árvore E na execução; na prosa, cai na leitura da fórmula."""
    fonte, mod = _poder_com(regra)
    with pytest.raises(AssertionError):
        _confere_decisoes(fonte)
    with pytest.raises(AssertionError):
        _confere_comportamento(mod)
        _confere_fronteira(mod, monkeypatch)
    for L in ("limiar", "2,4968"):
        prosa = regra.format(L=L).replace("tc", "t_crit")
        for grafia in (prosa, re.sub(r"abs\(([^)]*)\)", r"|\1|", prosa),
                       "| x | `" + re.sub(r"abs\(([^)]*)\)", r"\\|\1\\|", prosa) + "`: y |"):
            with pytest.raises(AssertionError):
                _confere_regras("mutação", f"a regra é `{grafia}` e pronto", exige_regra=False)


@pytest.mark.parametrize("grafia", [
    "|t_obs| < 2,4968", "abs(t_obs) < limiar", "t_obs < 2,4968", "2,4968 > |t_obs|",
    "||t_obs + t_crit|| < 2,4968", "‖t_obs + t_crit‖ < limiar", "|t| + t_crit < 2,4968",
    "t + t_crit < limiar", "max(t_obs, 0) + t_crit < limiar",
    # Erro 94: as que ainda escapavam, por um operador que o varredor não conhece.
    "(t_obs + t_crit) × fator(0) < 0,445", "max(t_obs, 0) < 2,4968", "t_obs² < 6,23",
    "(t_obs + t_crit) ∗ fator(0) < 0,445", "t_obs / 1 < 2,4968", "2,4968 > max(t_obs, 0)",
    # Erro 100: lidas como a regra certa, porque o que sobrava da fórmula era jogado fora.
    "|t_obs| + t_crit < limiar_tost(0,05, 2, 164)", "|t_obs| + t_crit < limiar(0,05, 2)",
    "|t_obs| + t_crit < limiar / 2", "|t_obs| + t_crit < 2,4968 ÷ 2", "|t_obs| + t_crit < limiar % 2",
    "|t_obs| + t_crit < limiar * (1", "2 / |t_obs| + t_crit < limiar", "√|t_obs| + t_crit < limiar",
    "(t_obs + t_crit) · fator(0,20) ≥ +0,445 OU (t_obs − t_crit) · fator(0,20) ≤ −0,445"])
def test_regra_do_tost_incompleta_ou_em_outra_grafia_reprova(grafia):
    """Erros 89, 94 e 100: todas passavam ao lado da regra certa, porque o varredor as pulava."""
    certa = "`|t_obs| + t_crit < 2,4968`"
    longe = "palavras que só afastam uma fórmula da outra, " * 2
    _confere_regras("controle", f"a regra é {certa} e pronto")
    with pytest.raises((AssertionError, ValueError)):
        _confere_regras("mutação", f"a regra é {certa}; {longe} `{grafia}` basta.")


@pytest.mark.parametrize("regra", REGRAS_EQUIVALENTES)
def test_toda_grafia_equivalente_do_tost_passa(regra, monkeypatch):
    """Parênteses, ordem e lado trocados não mudam a regra, e não podem reprovar."""
    fonte, mod = _poder_com(regra)
    _confere_decisoes(fonte)
    _confere_comportamento(mod)
    _confere_fronteira(mod, monkeypatch)
    _confere_regras("equivalente", regra.format(L="limiar").replace("tc", "t_crit"))


def test_nenhuma_copia_ensina_o_tost_sem_valor_absoluto(poder):
    """A regra está escrita em quatro lugares; em nenhum pode estar errada.

    O `poder.json` trazia `regra_executavel` com `abs(...)` e, no campo ao lado,
    `por_que_invariante` ensinando a versão de uma cauda. Cinco versões deste teste
    casaram grafias por expressão regular, e cada uma fechou um furo abrindo outro.
    """
    for nome, texto, exige in (
        ("poder.json", "\n".join(_folhas(poder)), True),
        ("PRE_REGISTRO.md", PLANO, True),
        ("poder.py", (A / "scripts" / "poder.py").read_text(encoding="utf-8"), True),
        ("CONGELAMENTO.md", (A / "CONGELAMENTO.md").read_text(encoding="utf-8"), False),
    ):
        _confere_regras(nome, texto, exige)
    # E as formas do plano foram mesmo lidas, não puladas.
    lidas = {t for t, _, _ in _comparacoes_em_texto(PLANO)}
    assert lidas == {REGRA_TOST, CAUDA_ALTA, CAUDA_BAIXA, EXCLUI_ALTA, EXCLUI_BAIXA,
                     DIRECAO_CONTRARIA}


def _folhas(o):
    """Os textos de um JSON, um por linha: cada campo é uma cópia independente."""
    if isinstance(o, dict):
        return [x for v in o.values() for x in _folhas(v)]
    if isinstance(o, list):
        return [x for v in o for x in _folhas(v)]
    return [str(o)]


def test_os_exemplos_numericos_da_prosa_sao_recalculados():
    """Os exemplos escritos em frase (−8,35, o IC90 de t_obs = 1,5, a diferença 0,019)."""
    # A faixa em que excluir equivalência convive com um IC90 que cobre o zero, na ordem.
    t_crit = PD._t_critico(0.05, 1, 164)
    faixa = (_br(0.445 / PD.fator(126, 42) - t_crit, 3), _br(t_crit, 3))
    assert f"em todo `t_obs` entre {faixa[0]} e {faixa[1]}" in CORRIDO, faixa
    # A varredura de todo decimal da prosa contra o código achou três buracos. Primeiro:
    # "subestima o MDE em mais de 0,02 DP" — a diferença real é 0,0191, que é MENOS de 0,02.
    from scipy import stats as _st
    normal = (_st.norm.isf(0.05 / PD.ENSAIOS) + _st.norm.isf(0.20)) * PD.fator(126, 42)
    exato = PD.mde(126, 42, 0.05 / PD.ENSAIOS, 1)
    assert (f"subestima o MDE em {_br(exato - normal, 3)} DP no unilateral "
            f"({_br(normal, 3)} contra {_br(exato, 3)})") in CORRIDO, (
        f"a diferença normal×t é {exato - normal:.4f}, não o que o plano diz"
    )

    # Segundo: o `−8,35` do §10 vinha de cabeça.
    tc_10 = PD._t_critico(0.05, 1, PD._gl(126, 42))
    menos = chr(8722)   # o plano usa o sinal tipográfico, não o hífen do _br
    esperado = (f"`t_obs = {menos}10` dá `{_br(-10 + tc_10, 2).replace('-', menos)} < "
                f"{_br(PD.limiar_tost(0.05, 1, PD._gl(126, 42)), 2)}`")
    assert esperado in CORRIDO, f"o plano não traz o recalculado: {esperado!r}"

    # O exemplo em prosa do §5 não era calculado por código, e eu publiquei um IC90 que
    # não cobria o zero dizendo que cobria. Agora o par é recalculado e casado no texto.
    t_ex = 1.5
    f0 = PD.fator(126, 42)
    tc_ex = PD._t_critico(0.05, 1, PD._gl(126, 42))
    inf_ex, sup_ex = (t_ex - tc_ex) * f0, (t_ex + tc_ex) * f0
    assert sup_ex >= 0.445 > inf_ex and inf_ex < 0, "o exemplo deixou de ilustrar o caso"
    assert (f"`t_obs = {_br(t_ex, 1)}` o IC90 é\n[{_br(inf_ex, 3).replace('-', chr(8722))}; "
            f"{_br(sup_ex, 3)}] DP") in (A / "PRE_REGISTRO.md").read_text(encoding="utf-8"), (
        f"o plano não traz o IC90 recalculado de t_obs = {t_ex}: "
        f"[{_br(inf_ex, 3)}; {_br(sup_ex, 3)}]"
    )


def test_as_duas_copias_concordam_sobre_o_artefato(poder, estrutura):
    """CONGELAMENTO e §2 descreviam `estrutura.json` de formas incompatíveis.

    Um dizia que as colunas de identificação dos 797 estão no artefato, o outro
    que não estão. Uma das duas é necessariamente falsa, e as duas estão seladas.
    A verdade é conferível: basta olhar o artefato.
    """
    congelamento = " ".join((A / "CONGELAMENTO.md").read_text(encoding="utf-8").split())
    tem_a_lista = any(
        isinstance(a.get("identificadores"), list) and len(a.get("identificadores", [])) > 100
        for a in estrutura["anexos"]
    )
    assert not tem_a_lista, "se a lista passar a estar no artefato, as duas cópias mudam juntas"
    for copia, nome in ((congelamento, "CONGELAMENTO.md"), (CORRIDO, "PRE_REGISTRO.md")):
        limpa = copia.replace("*", "")
        assert "não está no artefato" in limpa, (
            f"{nome} tem de dizer que a lista dos 797 não está no artefato")
        # Erro 59: bastava UMA das frases certas, e a errada podia conviver com ela.
        assert not re.search(r"(?<!não )está no artefato", limpa), (
            f"{nome} diz também que a lista está no artefato")


def test_o_plano_nao_declara_o_proprio_numero_de_redacao():
    """A causa-raiz de três dos oito achados, travada.

    O plano dizia "Esta é a segunda redação" enquanto o CONGELAMENTO tabelava
    quatro. O portão do sha256 não pega: o sha muda de qualquer jeito. A correção
    estrutural é o plano não guardar cópia desse número — só o CONGELAMENTO.
    """
    # Enumerar ordinais à mão deixava a porta aberta no número vigente: a lista ia
    # da primeira à quinta, e o plano já está na sétima. Agora a proibição é por
    # forma, não por lista, e não envelhece com a contagem.
    # Uma construção só ("Esta é a X redação") deixava passar "redação atual: a oitava",
    # "na sétima redação este § mudou" e "Segunda redação, congelada em…". As injeções
    # tinham usado a mesma construção, então o guarda nunca foi furado em outra forma —
    # contra a própria regra da 6ª redação. Um padrão largo só de forma foi a 1ª
    # tentativa e proibia junto os relatos legítimos do que redações anteriores diziam,
    # que é como os erros corrigidos ficam registrados. Listar verbos de relato à mão
    # foi a 2ª e tinha o mesmo vício de sempre:
    # "a regra da 3ª redação, aceitaria…" é relato legítimo com um verbo fora da lista.
    # A regra certa é DERIVADA do CONGELAMENTO, e por isso não envelhece: o plano não
    # pode nomear o ordinal que o CONGELAMENTO declara vigente, nem se identificar como
    # uma redação, nem dizer que uma redação é a congelada. Relatar o que uma redação
    # ANTERIOR fez continua livre, que é como os erros corrigidos ficam registrados.
    congelado = (A / "CONGELAMENTO.md").read_text(encoding="utf-8")
    # `\\w+` só pegava ordinal de uma palavra: "décima primeira" quebrava a guarda.
    vigente = re.search(r"Esta é a ([\w]+(?: [\w]+)?) redação", congelado, re.I)
    assert vigente, "o CONGELAMENTO tem de declarar qual redação é a vigente"
    atual = vigente.group(1)
    assert not re.search(rf"{atual}\s+redação", CORRIDO, re.I), (
        f"o plano nomeia a redação vigente ('{atual}'); esse número fica só no CONGELAMENTO"
    )
    assert not re.search(r"redação\s+(?:atual|vigente)", CORRIDO, re.I), (
        "o plano declarou a redação atual; isso fica só no CONGELAMENTO"
    )
    assert not re.search(r"est[ae]\s+(?:é\s+a\s+)?\w*\s*redação", CORRIDO, re.I), (
        "o plano se identificou como uma redação; isso fica só no CONGELAMENTO"
    )
    assert not re.search(
        r"(?:primeira|segunda|terceira|quarta|quinta|sexta|sétima|oitava|nona|décima|"
        r"\d+ª?)\s+redação,?\s+congelad", CORRIDO, re.I
    ), "o plano declarou qual redação está congelada; isso fica só no CONGELAMENTO"
    # Erro 60: "a 13ª redação" e "redação 13" escapavam, porque só o ordinal por extenso
    # era derivado do CONGELAMENTO. O número sai da contagem de linhas da tabela, e o
    # ordinal por extenso tem de concordar com ela.
    numeros = [int(n) for n in re.findall(r"(?m)^\| (\d+)ª \|", congelado)]
    assert numeros == list(range(1, len(numeros) + 1)), "a tabela de redações tem buraco"
    n = numeros[-1]
    unidades = ["", "primeira", "segunda", "terceira", "quarta", "quinta", "sexta",
                "sétima", "oitava", "nona"]
    dezenas = ["", "décima", "vigésima", "trigésima"]
    assert atual == f"{dezenas[n // 10]} {unidades[n % 10]}".strip(), (
        f"o CONGELAMENTO se diz a '{atual}' redação e tabela {n}")
    assert not re.search(rf"\b{n}\s*[ªa]\s+redação|redação\s+(?:n[.º°]*\s*)?{n}\b", CORRIDO, re.I), (
        "o plano nomeia a redação vigente em algarismo; esse número fica só no CONGELAMENTO")
    assert "CONGELAMENTO.md" in CORRIDO, "o plano tem de apontar para onde o número mora"
    congelamento = " ".join((A / "CONGELAMENTO.md").read_text(encoding="utf-8").split())
    assert "redação" in congelamento


def test_a_aritmetica_dos_828_ensaios_fecha(estrutura):
    """Reprodução independente dos métodos: 828 fatias, 27 repetidas, 797 linhas.

    O plano afirmava as duas coisas em seções vizinhas ("27 proteínas repetidas" e
    "a NPPB é a única com dois ensaios") como se fossem sobre o mesmo objeto. São
    sobre objetos diferentes, e a conta prova: as proteínas cujo campo de painel
    lista mais de um painel são exatamente 27, as fatias extras que elas geram são
    31, e 797 + 31 = 828 — o número dos métodos, reproduzido da tabela.
    """
    painel = [a for a in estrutura["anexos"] if a["chave"] == "anexo3_painel"][0]
    por_painel = painel["ensaios_por_painel"]
    unicos = {k: v for k, v in por_painel.items() if "," not in k}
    multiplos = {k: v for k, v in por_painel.items() if "," in k}

    assert len(unicos) == 9, "são 9 painéis Target 96, como dizem os métodos"
    repetidas = sum(multiplos.values())
    assert repetidas == 27, f"as proteínas em mais de um painel têm de ser 27, deu {repetidas}"
    fatias_extras = sum(v * (k.count(",")) for k, v in multiplos.items())
    assert fatias_extras == 31, fatias_extras
    total_linhas = sum(por_painel.values())
    assert total_linhas == 797, total_linhas
    assert total_linhas + fatias_extras == 828, "a aritmética dos métodos tem de fechar"
    # E a NPPB, que é sobre linhas e não sobre painéis, continua sendo a única.
    assert painel["genes_com_mais_de_um_ensaio"] == {"NPPB": 2}


def test_a_regra_de_equivalencia_tem_as_duas_caudas(poder):
    """O TOST são duas condições. Só a superior aceita efeito oposto como nulo.

    Este é o erro mais grave dos oito, porque a hipótese primária é direcional:
    uma QUEDA grande da sintaxina-6 é o desfecho contrário interessante, e a regra
    congelada até a 3ª redação a teria reportado como "nulo forte".
    """
    n1, n2 = 126, 42
    gl = PD._gl(n1, n2)
    tc = PD._t_critico(PD.ALFA_PRIMARIO, 1, gl)
    lim = PD.limiar_tost(PD.ALFA_PRIMARIO, 1, gl)
    f = PD.fator(n1, n2, 0.0)

    for t_obs in (-2.0, -3.0, -10.0):
        # A regra antiga, só com a cauda superior, aprovaria.
        assert t_obs + tc < lim, "o contraexemplo exige que a regra antiga aprovasse"
        # A regra correta recusa, e o IC90 de d confirma que tem de recusar.
        assert not PD.equivalencia_invariante(t_obs, n1, n2)
        baixo, alto = (t_obs - tc) * f, (t_obs + tc) * f
        assert not (baixo > -0.445 and alto < 0.445), (
            f"o IC90 [{baixo:.3f}; {alto:.3f}] não cabe na margem, logo não é equivalência"
        )

    # Simetria: a regra tem de tratar +t e -t igual.
    for t_obs in (0.0, 0.3, 0.8, 1.2, 2.0, 5.0):
        assert (PD.equivalencia_invariante(t_obs, n1, n2)
                == PD.equivalencia_invariante(-t_obs, n1, n2)), t_obs

    # E tem de continuar aprovando o caso genuinamente nulo.
    assert PD.equivalencia_invariante(0.0, n1, n2)
    assert poder["equivalencia"]["regra_executavel"] == "abs(t_obs) + t_crit < limiar_tost"


def test_o_veredito_tem_quatro_estados_e_separa_a_direcao_contraria(poder):
    """Três estados subdeclaram a queda. O quarto existe por isso."""
    n1, n2 = 126, 42
    # O estado positivo exige as três condições do §10; os outros não dependem delas.
    assert PD.veredito(3.0, n1, n2, percentil=95,
                       controle_positivo=True) == "efeito na direcao prevista"
    esperado = {
        3.0: "indeterminado",   # significante, mas sem percentil declarado
        1.2: "indeterminado",
        0.0: "limite estreito",
        -0.8: "limite estreito",
        -2.0: "efeito na direcao contraria",
        -10.0: "efeito na direcao contraria",
    }
    for t_obs, estado in esperado.items():
        assert PD.veredito(t_obs, n1, n2, controle_positivo=True) == estado, t_obs
    # O JSON declara os quatro; o dicionário acima só exercita três, porque o
    # positivo precisa das condições do §10, conferidas logo acima.
    assert set(poder["equivalencia"]["estados_do_veredito"]) == (
        set(esperado.values()) | {"efeito na direcao prevista",
                                  "parado pelo controle positivo"})
    # Quatro estados de leitura, mais a parada do §8 que precede todos eles.
    assert len(poder["equivalencia"]["estados_do_veredito"]) == 5
    assert poder["equivalencia"]["estados_do_veredito"][0] == "parado pelo controle positivo"
    # O plano tem de trazer os quatro, e a proibição de escrever 0,445 no estreito.
    for estado in ("efeito na direção prevista", "limite estreito",
                   "efeito na direção contrária", "indeterminado"):
        assert estado in CORRIDO, estado


def test_a_margem_invariante_nao_e_a_margem_fixa_em_dp(poder):
    """A regra invariante e a margem fixa em DP não são a mesma regra.

    O erro que este teste fecha: declarar Δ = 0,445 DP e ao mesmo tempo afirmar
    que o TOST é invariante. As duas coisas só coincidem em `R2g = 0`. Para
    `R2g > 0` a margem que cancela é maior, e passar no teste invariante deixa de
    demonstrar "efeito abaixo de 0,445 DP".
    """
    n1, n2 = 126, 42
    fixa = PD.margem_de_equivalencia(n1, n2, r2g=0.0)
    for r2g in (0.05, 0.10, 0.20, 0.40):
        escalada = PD.margem_de_equivalencia(n1, n2, r2g=r2g)
        assert escalada > fixa, "a margem que cancela tem de crescer com R2g"
    # A 0,20 a regra invariante é mais de 10% mais permissiva que a margem fixa.
    assert PD.margem_de_equivalencia(n1, n2, r2g=0.20) / fixa > 1.10

    # Um t_obs que passa na regra invariante mas NÃO demonstra 0,445 DP se R2g>0.
    gl = PD._gl(n1, n2)
    tc = PD._t_critico(PD.ALFA_PRIMARIO, 1, gl)
    t_obs = PD.limiar_tost(PD.ALFA_PRIMARIO, 1, gl) - tc - 0.01
    assert PD.equivalencia_invariante(t_obs, n1, n2), "este t_obs passa na regra executável"
    assert (t_obs + tc) * PD.fator(n1, n2, 0.20) > fixa, (
        "e ainda assim o IC em DP estoura 0,445 quando R2g = 0,20"
    )

    # O plano tem de declarar isso, e não o contrário.
    assert "NAO que e menor que 0,445 DP" in poder["equivalencia"]["o_que_um_passa_autoriza"]
    assert poder["equivalencia"]["margem_fixa_em_dp_e_executavel"] is False


def test_o_veredito_em_dp_so_exclui_nunca_demonstra(poder):
    """Com `R2g` desconhecido, a margem fixa em DP só pode ser refutada.

    `fator(R2g) >= fator(0)`, então a cota `(t_obs+t_crit)*fator(0)` é o MENOR
    valor possível do IC em DP. Se ela já estoura a margem, a exclusão vale para
    qualquer `R2g`; se não estoura, nada se conclui. Nunca devolve "equivalente".
    """
    n1, n2 = 126, 42
    vistos = set()
    for t_obs in (0.0, 0.5, 0.8326, 1.5, 3.0, 10.0):
        v = PD.equivalencia_a_margem_fixa(t_obs, n1, n2, 0.445)
        assert v in {"excluida", "indeterminada"}
        vistos.add(v)
    assert vistos == {"excluida", "indeterminada"}, "os dois estados têm de ocorrer"
    # Monotonia: uma vez excluída, t maior continua excluída.
    assert PD.equivalencia_a_margem_fixa(10.0, n1, n2, 0.445) == "excluida"
    assert PD.equivalencia_a_margem_fixa(0.0, n1, n2, 0.445) == "indeterminada"


def test_o_fator_ajustado_bate_com_a_matriz_de_desenho(poder):
    """Segunda rota da correção central: `fator` contra `[(XtX)^-1]gg` de um OLS real.

    A fórmula `sqrt((1/n1+1/n2)/(1-R2g))` não é uma aproximação: é a identidade
    exata para o erro-padrão do coeficiente de grupo num modelo com covariáveis.
    Este teste monta um desenho 126/42 com idade e sexo, calcula `R2g` regredindo
    o indicador de grupo sobre as covariáveis, e confere que o fator do script é
    a entrada da diagonal de `(XtX)^-1` — que é o que o OLS do repositório usa.

    Também fixa a ordem de grandeza: um desnível de 4 anos de idade entre casos e
    controles dá R2g da ordem de 0,03 e inflação da ordem de 1,5%, não de 100%.
    """
    sm = pytest.importorskip("statsmodels.api")
    n1, n2 = 126, 42
    r = np.random.default_rng(20270101)
    grupo = np.r_[np.ones(n1), np.zeros(n2)]
    sexo = r.integers(0, 2, n1 + n2).astype(float)
    for desnivel in (0.0, 4.0, 15.0):
        idade = r.normal(68, 10, n1 + n2) + desnivel * grupo
        covs = sm.add_constant(np.c_[idade, sexo])
        r2g = float(sm.OLS(grupo, covs).fit().rsquared)
        X = sm.add_constant(np.c_[grupo, idade, sexo])
        real = float(np.linalg.inv(X.T @ X)[1, 1] ** 0.5)
        assert PD.fator(n1, n2, r2g) == pytest.approx(real, rel=1e-10), desnivel
        if desnivel == 4.0:
            assert r2g < 0.10, "um desnível de 4 anos não produz R2g grande"
            assert PD.inflacao(r2g) < 1.05, "nem inflação de 100%, como uma revisão sugeriu"
    # Sem desnível nenhum a inflação some, e o fator volta a ser o do contraste simples.
    assert PD.fator(n1, n2, 0.0) == pytest.approx(PD.fator_sem_ajuste(n1, n2), rel=1e-12)


def test_o_veredito_de_equivalencia_e_invariante_ao_fator_desconhecido(poder):
    """O que salva o braço: efeito e margem carregam o mesmo fator, e ele cancela."""
    gl, alfa = 164, 0.05
    tc = float(stats.t.isf(alfa, gl))
    limiar = PD.limiar_tost(alfa, 1, gl)
    # Erro 64: a versão anterior multiplicava e dividia pelo mesmo fator dentro do próprio
    # teste, e por isso passava com qualquer margem. Agora o IC90 e a margem são os do
    # script, em DP, para cada R2g, e o veredito em DP tem de ser sempre o invariante.
    vistos = set()
    for r2g in (0.0, 0.05, 0.10, 0.20, 0.40, 0.60):
        fator, margem = PD.fator(126, 42, r2g), PD.margem_de_equivalencia(126, 42, r2g)
        for t_obs in (-10.0, -1.2, -0.85, -0.83, 0.0, 0.83, 0.85, 1.2, 10.0):
            dentro = -margem < (t_obs - tc) * fator and (t_obs + tc) * fator < margem
            assert dentro == PD.equivalencia_invariante(t_obs, 126, 42), (r2g, t_obs)
            vistos.add(dentro)
    assert vistos == {True, False}, "a grade tem de conter os dois vereditos"
    assert poder["equivalencia"]["limiar_invariante"] == pytest.approx(limiar, abs=5e-4)
    assert "cancela" in poder["equivalencia"]["por_que_invariante"]
    assert "cancela" in CORRIDO


def test_a_equivalencia_tem_margem_declarada(poder):
    """Sem TOST com Delta declarado, a expressão 'nulo forte' fica proibida."""
    eq = poder["equivalencia"]
    primario = [L for L in poder["linhas"] if "primário" in L["comparacao"]][0]
    assert eq["delta_declarado"] == primario["mde_unilateral_0_05"]
    assert "TOST" in eq["procedimento"] and "IC90" in eq["procedimento"]
    assert "nulo forte" in eq["regra"]
    assert "TOST" in CORRIDO and "IC90" in CORRIDO
    assert '"nulo forte" não pode aparecer no relatório' in CORRIDO


def test_a_inflacao_desconhecida_esta_declarada_no_plano(poder):
    """O fator não é publicado: isso entra no plano, não numa nota de rodapé futura."""
    inf = poder["fator_de_inflacao_desconhecido"]
    assert inf["publicado"] is False
    for r, valor in inf["ilustracao"].items():
        assert valor == pytest.approx((1 - float(r)) ** -0.5, abs=5e-4)
        assert _br(valor, 3) in CORRIDO or float(r) == 0.0
    for r, valor in inf["mde_primario_sob_esses_r2g"].items():
        assert valor == pytest.approx(
            PD.mde(126, 42, 0.05, 1, r2g=float(r)), abs=5e-4)
        # A coluna de inflação era conferida no texto e a de MDE não: a tabela pública
        # podia trazer 0,900 DP para R2g = 0,20 e a suíte passava.
        # Presença não liga nada: trocar 0,469 e 0,497 entre as linhas de R2g = 0,10 e
        # 0,20 deixava as duas presentes e a suíte verde. A linha inteira tem de casar.
        rot = _br(float(r), 2)   # a tabela escreve 0,05 / 0,10 / 0,20
        linha = f"| {rot} | {_br(inf['ilustracao'][r], 3)} | {_br(valor, 3)} DP |"
        if float(r) == 0.0:
            linha = f"| 0 (grupo ortogonal a idade e sexo) | 1,000 | {_br(valor, 3)} DP |"
        assert linha in CORRIDO, f"a linha de R2g={r} não bate com o recalculado: {linha!r}"
    # E o poder sob R2g, que vai na direção OPOSTA à cota inferior do MDE.
    for d, linha in inf["poder_sob_esses_r2g"].items():
        for r, valor in linha.items():
            assert valor == pytest.approx(
                PD.poder_para(126, 42, float(d), 0.05, 1, r2g=float(r)), abs=5e-4)
        assert linha["0.2"] < linha["0.0"], f"o poder tem de CAIR com R2g, em {d} DP"
    # Erro 63: só o 71,9% era conferido no texto, e as outras linhas podiam trocar o poder
    # entre si. A linha inteira, e a frase do JSON, que tinha os números à mão.
    tab = inf["poder_sob_esses_r2g"]
    for d in ("0.3", "0.4", "0.445"):
        pct = [f"{PD.poder_para(126, 42, float(d), 0.05, 1, r2g=r) * 100:.1f}".replace(".", ",")
               for r in (0.0, 0.20)]
        linha = f"| {d.replace('.', ',')} DP | {pct[0]}% | **{pct[1]}%** |"
        assert linha in PLANO, f"a linha do poder sob R2g não bate: {linha!r}"
    frase = inf["atencao_o_poder_vai_na_direcao_oposta"]
    assert re.findall(r"0,\d{3}(?! DP)", frase) == [
        _br(tab[d][r], 3) for d, r in (("0.3", "0.0"), ("0.3", "0.2"), ("0.4", "0.0"),
                                       ("0.4", "0.2"), ("0.445", "0.2"))], frase
    assert inf["poder_sob_esses_r2g"]["0.445"]["0.2"] < 0.80, (
        "com R2g = 0,20 o desenho não vê 0,445 DP a 80%, e isso tem de estar declarado"
    )
    assert "cota SUPERIOR" in inf["atencao_o_poder_vai_na_direcao_oposta"]
    assert "71,9%" in CORRIDO and "cota SUPERIOR" in CORRIDO, (
        "o plano tem de declarar que a tabela de poder é cota superior, com o número"
    )
    assert inf["mde_primario_sob_esses_r2g"]["0.1"] > inf["mde_primario_sob_esses_r2g"]["0.0"]
    assert "R2g" in CORRIDO or "R²" in CORRIDO


# --------------------------------------------------------------- desfecho e plano

def test_um_desfecho_primario_com_direcao_e_alfa_declarados():
    """Uma proteína, uma comparação, uma direção, um alfa: declarados antes do dado."""
    assert "## 4. Desfecho primário: um só" in PLANO
    assert "O43752" in CORRIDO and "Cell Regulation" in CORRIDO
    assert "unilateral, α = 0,05" in CORRIDO
    assert "**maior nos doentes**" in CORRIDO
    assert "não é uma previsão independente" in CORRIDO
    assert "age, sex, and diagnostic group as covariates" in CORRIDO
    # Conferir que a palavra existe não protege nada: um plano que AFIRMASSE
    # "confirma causalidade e valida um biomarcador diagnóstico" passaria igual.
    # Então cada palavra proibida tem de aparecer junto de uma negação, e nenhuma
    # das afirmações correspondentes pode aparecer em lugar nenhum.
    negacoes = {
        "causalidade": ("não é causalidade", "nada de causalidade", "não prova causalidade"),
        "biomarcador": ("não é biomarcador", "não valida biomarcador", "nada de biomarcador"),
        "diagnóstico": ("não é diagnóstico", "nada de diagnóstico", "não é uso diagnóstico"),
    }
    for proibido, formas in negacoes.items():
        assert proibido in CORRIDO, f"o plano tem de falar de {proibido} para negá-lo"
        assert any(f in CORRIDO for f in formas), (
            f"o plano cita '{proibido}' sem negar: uma destas formas tem de aparecer: {formas}"
        )
    # Antes de procurar afirmações, TIRAR as negações aceitas do texto. Sem isto o
    # teste se contradizia: "não prova causalidade" é uma das formas que a mensagem
    # acima recomenda, e contém "prova causalidade", que a lista abaixo proíbe —
    # então um plano corretamente negado deixava o CI vermelho, e a correção que o
    # teste ensinava era reescrever a negação, não o conteúdo. Mesmo conflito entre
    # "não é uso diagnóstico" e "uso diagnóstico".
    # Erro 67: "demonstra causalidade" passava; a lista tinha três verbos.
    afirmacoes = (*(f"{verbo} causalidade" for verbo in (
                      "confirma", "prova", "estabelece", "demonstra", "comprova", "mostra",
                      "indica", "sugere", "implica", "sustenta", "evidencia")),
                  "valida um biomarcador", "é um biomarcador", "uso diagnóstico",
                  "serve para diagnóstico", "valor diagnóstico")

    def sem_negar(texto):
        """Tira de `texto` cada afirmação proibida quando vier negada.

        A 1ª versão listava as negações à mão e cobria 2 das 8 afirmações: negar
        com "não confirma causalidade" reprovava um plano correto, porque
        "confirma causalidade" está dentro da negação. Agora a retirada é por
        forma — "não" seguido de até duas palavras e a afirmação — e vale para as
        oito sem depender de lista.
        """
        # "não apenas prova causalidade" AFIRMA causalidade, e mais forte que a forma
        # proibida; a janela de duas palavras engolia a frase inteira. Estas duas
        # construções são afirmativas e nunca são retiradas.
        # 2ª tentativa. A 1ª olhava só a palavra logo depois do "não", então
        # "não TEM apenas valor diagnóstico" — com verbo no meio — voltava a ser engolida.
        # Agora "apenas", "só" e "somente" bloqueiam a retirada onde quer que caiam na janela.
        AFIRMATIVAS = r"apenas|só|somente"
        for a in afirmacoes:
            texto = re.sub(
                rf"não\s+(?:(?!(?:{AFIRMATIVAS})\b)\w+\s+){{0,2}}{re.escape(a)}", " ", texto
            )
        for formas in negacoes.values():
            for f in formas:
                texto = texto.replace(f, " ")
        return texto

    sem_negacoes = sem_negar(CORRIDO)
    for afirmacao in afirmacoes:
        assert afirmacao not in sem_negacoes, f"o plano não pode afirmar: {afirmacao}"
    # E a retirada não pode virar porta dos fundos. Conferido para as OITO, não
    # para duas: a negação passa, a afirmação nua continua reprovando.
    for nua in afirmacoes:
        assert nua not in sem_negar(CORRIDO + f" não {nua}"), (
            f"negar '{nua}' ainda reprova um plano correto"
        )
        assert nua in sem_negar(CORRIDO + f" {nua}"), (
            f"a retirada de negações engoliu a afirmação nua: {nua}"
        )
        # Injetar noutra forma, que é a regra: "não apenas X" afirma X.
        for reforco in ("não apenas", "não só", "não somente",
                        "não tem apenas", "não é só", "não traz somente"):
            assert nua in sem_negar(CORRIDO + f" {reforco} {nua}, como a quantifica"), (
                f"'{reforco} {nua}' afirma e passou pela retirada de negações"
            )


# As frases que DECIDEM alguma coisa na execução: desfecho, teste, margem, parada, ordem.
# Erro 71: os guardas procuravam palavras soltas delas, e uma cláusula podia dizer o
# contrário com as mesmas palavras. Aqui cada uma é exigida inteira, ênfase à parte.
CLAUSULAS_DE_DECISAO = (
    "Proteína: sintaxina-6 (`STX6`, UniProt O43752, painel Cell Regulation).",
    "Comparação: `CJD vs CTRL` — 126 contra 42.",
    "Estimativa: o beta ajustado, que o rodapé do próprio anexo declara:",
    "O log2FC bruto entra como secundário, nunca como primário.",
    "Teste: unilateral, α = 0,05, sem correção pelas 797,",
    "Direção prevista: maior nos doentes.",
    "todo valor em desvios-padrão calculado aqui é uma cota inferior de `|d|`, não uma igualdade",
    "0,445 DP se `R2g = 0`, e mais que isso se `R2g > 0` (0,497 DP a `R2g = 0,20`).",
    "TOST, dois testes unilaterais a 0,05, equivalente a checar se o IC90 inteiro cabe em (−Δ, +Δ).",
    'autoriza "o efeito é menor que o que este desenho detecta a 80% de poder". '
    'Não autoriza "o efeito é menor que 0,445 DP"',
    'sem este teste, a expressão "nulo forte" não pode aparecer no relatório.',
    "Controle positivo — se falhar, o braço para e vira nota.",
    "Se a sintaxina-6 subir e a 16 não, isso é especificidade; se as duas subirem junto, "
    "é efeito de compartimento ou de painel",
    "um p empírico: a fração dos 797 com beta ≥ beta(STX6).",
    "Se mais de 30% dos 797 saírem com q < 0,05, o primário passa a ser lido só pelo percentil",
    "Só então ler a tabela, e nesta ordem: primeiro os três controles positivos, depois a "
    "distribuição dos 797, depois a sintaxina-16, e por último a linha da sintaxina-6.",
    "Qualquer desvio deste plano vai para `EMENDAS.md`, datado",
)


def test_os_dois_limiares_nao_se_confundem():
    """Erro 85: 2,4968 é o do TOST invariante; 2,4976 é o da margem fixa publicada, 0,445 DP."""
    invariante = PD.limiar_tost(0.05, 1, 164)
    fixo = 0.445 / PD.fator(126, 42)
    assert (_br(invariante, 4), _br(fixo, 4), _br(fixo - invariante, 4)) == ("2,4968", "2,4976", "0,0008")
    assert _br(PD.mde(126, 42, 0.05, 1), 4) == "0,4449"
    correcoes = " ".join((RAIZ / "CORRECOES.md").read_text(encoding="utf-8").replace("\n>", " ").split())
    assert ("2,4968 é o do TOST invariante; o da exclusão contra a margem fixa publicada, 0,445 DP, "
            "é 2,4976. Diferem em 0,0008 porque 0,445 é 0,4449 arredondado") in correcoes


def test_as_clausulas_de_decisao_do_plano_estao_inteiras():
    """O que o PR de execução vai obedecer tem de estar escrito como foi decidido."""
    limpo = " ".join(re.sub(r"(?m)^>\s?", "", PLANO).replace("*", "").split()).lower()
    for clausula in CLAUSULAS_DE_DECISAO:
        assert limpo.count(clausula.lower()) == 1, f"cláusula alterada ou repetida: {clausula!r}"


def test_os_controles_estao_declarados_antes(estrutura):
    """PC, NC e calibração do painel: todos nomeados no plano e presentes no painel."""
    painel = [a for a in estrutura["anexos"] if a["chave"] == "anexo3_painel"][0]
    meta = painel["metadado_de_plataforma"]
    # Erro 68: o UniProt de cada um só precisava existir no texto, e dois trocados entre si
    # passavam; o critério "as três" também. A linha é casada inteira, com o painel.
    for pc, nome in (("NEFL", "neurofilamento leve"), ("MAPT", "tau"),
                     ("ENO2", "enolase gama, a NSE")):
        assert pc in meta, f"controle positivo {pc} tem de estar no painel"
        linha = f"| {pc} ({nome}) | {meta[pc]['uniprot']} | {meta[pc]['painel']} |"
        assert linha in PLANO, f"a linha do controle positivo não bate com o anexo: {linha!r}"
    assert ("Critério: as três com beta > 0 e **q < 0,05**, e as três no **decil superior** "
            "dos 797 betas") in CORRIDO
    assert meta["STX16"]["painel"] == meta["STX6"]["painel"] == "Cell Regulation"
    assert "STX16" in CORRIDO and "O14662" in CORRIDO
    for pedaco in ("percentil", "p empírico", "decil superior", "30% dos 797"):
        assert pedaco in CORRIDO, pedaco
    assert "Hierarquia de interpretação" in CORRIDO


def test_o_veredito_tem_tres_estados_e_uma_regra_de_parada():
    """Os quatro estados do veredito — e o que mata a ideia.

    Eram três até a 4ª redação. O quarto, "efeito na direção contrária", entrou
    junto com a correção da cauda inferior do TOST: sem ele uma queda grande cairia
    em "indeterminado", que a subdeclara. O nome do teste fica como está para não
    quebrar o rastro do plano congelado; a cobertura dos quatro estados, com os
    valores de `t_obs` que levam a cada um, está em
    `test_o_veredito_tem_quatro_estados_e_separa_a_direcao_contraria`.
    """
    for estado in ("efeito na direção prevista", "limite estreito",
                   "efeito na direção contrária", "indeterminado"):
        assert f"**{estado}**" in CORRIDO, estado
    # Erro 66: as condições do §10 não eram conferidas, só os nomes dos estados.
    assert ("p unilateral < 0,05 **e** percentil ≥ 90 entre os 797 **e** controle positivo "
            "passou") in CORRIDO
    assert "mais de 30% do painel com q < 0,05" in CORRIDO
    assert "O que mata a ideia:" in CORRIDO
    assert "controle positivo falhando" in CORRIDO
    assert "por último** a linha da sintaxina-6" in CORRIDO
    assert "EMENDAS.md" in CORRIDO


# ------------------------------------------------------------------- o INV e a cegueira

def test_o_inv_confere_a_estrutura_dos_anexos(estrutura):
    """O que o INV achou: 797 ensaios (796 proteínas) nas 7 comparações, nada filtrado."""
    anexos = {a["chave"]: a for a in estrutura["anexos"]}
    assert set(anexos) == {"anexo3_painel", "anexo4_diferencial", "anexo7_anotacao"}

    painel = anexos["anexo3_painel"]
    assert painel["linhas_de_dado"] == painel["identificadores_distintos"] == 797
    assert painel["genes_com_mais_de_um_ensaio"] == {"NPPB": 2}, "a réplica de painel não é da STX6"
    assert painel["metadado_de_plataforma"]["STX6"] == {
        "uniprot": "O43752", "gene": "STX6", "painel": "Cell Regulation"}

    dif = anexos["anexo4_diferencial"]
    assert dif["comparacoes"] == 7
    assert set(dif["linhas_por_comparacao"].values()) == {797}
    assert dif["linhas_de_dado"] == 797 * 7 == 5579
    assert len(dif["linhas_de_rodape"]) == 3
    assert any("age, sex, and diagnostic group" in r for r in dif["linhas_de_rodape"])
    assert "797 × 7 = 5.579" in CORRIDO

    assert anexos["anexo7_anotacao"]["alvo_presente"] is False
    assert "não** está nela" in CORRIDO


def test_o_conjunto_de_ensaios_e_conferido_por_selo_e_nao_por_contagem(estrutura):
    """Contar 797 por comparação não exclui uma troca de ensaio; o selo exclui.

    Se 'CJD vs CTRL' trouxesse 797 linhas com a STX6 ausente e outro ensaio
    duplicado, a contagem continuaria 797 e o conjunto global também. O selo da
    lista ordenada de identificadores, por comparação, pega a troca.
    """
    dif = [a for a in estrutura["anexos"] if a["chave"] == "anexo4_diferencial"][0]
    painel = [a for a in estrutura["anexos"] if a["chave"] == "anexo3_painel"][0]
    selos = dif["selo_do_conjunto_por_comparacao"]
    assert len(selos) == 7
    assert len(set(selos.values())) == 1, "as comparações não têm o mesmo conjunto de ensaios"
    assert dif["todas_as_comparacoes_tem_o_mesmo_conjunto"] is True
    assert estrutura["painel_e_diferencial_tem_o_mesmo_conjunto"] is True
    assert set(selos.values()) == {painel["selo_do_conjunto"]}
    assert all(len(s) == 64 for s in selos.values())


def test_uma_troca_de_ensaio_muda_o_selo():
    """O selo só serve se for sensível à troca que a contagem deixa passar."""
    base = ["A", "B", "C", "D"]
    trocado = ["A", "B", "C", "C"]          # um ausente, um duplicado, mesma contagem
    assert len(base) == len(trocado)
    assert ES._selo(base) != ES._selo(trocado)
    assert ES._selo(base) == ES._selo(reversed(base)), "o selo é da lista ordenada"
    # Erro 70: um selo de CONJUNTO passava neste teste. Só a duplicata pura o distingue.
    assert ES._selo(base) != ES._selo(base + ["A"]), "ensaio duplicado tem de mudar o selo"


def test_anexo_ausente_nao_vira_confirmacao():
    """Erro 84: sem os dois anexos, `None == None` gravava que os conjuntos coincidem."""
    p, d = ({"chave": c, "selo_do_conjunto": "a"} for c in ("anexo3_painel", "anexo4_diferencial"))
    assert ES._painel_e_diferencial([p, d]) is True
    assert ES._painel_e_diferencial([p, d | {"selo_do_conjunto": "b"}]) is False
    for incompleto in ([], [p], [d]):
        with pytest.raises(SystemExit, match="INV incompleto"):
            ES._painel_e_diferencial(incompleto)


def _planilha_sentinela(destino):
    """Anexo de mentira com a MESMA forma do anexo 4 e sentinelas nas colunas de valor."""
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.append(["Supplementary Table 3. Differential expression analysis results"])
    ws.append(["Olink Protein ID", "UniProt", "Gene", "Group Comparison",
               "Log2_Fold_Change (NPX)", "Beta_Coefficienta", "P-value", "Q-valueb"])
    for ident in ("STX6", "STX16", "NEFL"):
        for comp in ("CJD vs CTRL", "VV2 vs CTRL"):
            ws.append([ident, "O43752", ident, comp,
                       "SENTINELA-LOG2", "SENTINELA-BETA", "SENTINELA-P", "SENTINELA-Q"])
    ws.append(["a Beta coefficients from the linear model including age, sex, and "
               "diagnostic group as covariates are shown", "", "", "", "", "", "", ""])
    wb.save(destino)
    return destino


def test_nenhum_valor_de_desfecho_sai_na_estrutura(tmp_path, capsys):
    """Teste comportamental: sentinela nas quatro colunas de valor não pode vazar.

    A versão anterior deste teste só procurava a string 'RECUSADAS' no fonte, o
    que não detectaria um `print` de desfecho. Este roda a rotina sobre uma
    planilha com a mesma forma e exige que o sentinela não apareça em lugar nenhum.
    """
    alvo = _planilha_sentinela(tmp_path / "falso.xlsx")
    saida = ES.estrutura(alvo, "sentinela")
    texto = json.dumps(saida, ensure_ascii=False)
    assert "SENTINELA" not in texto, "um valor de desfecho vazou para a saída"
    # O JSON devolvido não é a única saída: um `print(r[4])` antes da projeção
    # exporia o valor sem reprovar nada. A 1ª versão deste teste só olhava o JSON,
    # e um `print` injetado passava verde. Agora o console conta como vazamento.
    console = capsys.readouterr()
    assert "SENTINELA" not in console.out, "um valor de desfecho foi impresso na saída padrão"
    assert "SENTINELA" not in console.err, "um valor de desfecho foi impresso no erro padrão"
    # A estrutura em si continua sendo lida.
    assert saida["linhas_de_dado"] == 6 and saida["comparacoes"] == 2
    assert saida["linhas_por_comparacao"] == {"CJD vs CTRL": 3, "VV2 vs CTRL": 3}
    assert saida["colunas_de_valor_presentes_e_nao_lidas"] == sorted(ES.RECUSADAS)
    # E nenhuma coluna de valor foi projetada.
    assert not set(saida["colunas_projetadas"]) & ES.RECUSADAS
    assert len(saida["linhas_de_rodape"]) == 1


def test_primeira_coluna_de_desfecho_levanta(tmp_path):
    """Erro 90: a 1ª coluna era projetada como identificador sem passar pela lista."""
    for nome in ("P-value", "Beta_Coefficienta", "coluna nova"):
        wb = openpyxl.Workbook()
        for linha in ([nome, "UniProt", "Gene"], ["SENTINELA", "O43752", "STX6"]):
            wb.active.append(linha)
        wb.save(tmp_path / "falso.xlsx")
        with pytest.raises(ES.CegueiraViolada, match="primeira coluna"):
            ES.estrutura(tmp_path / "falso.xlsx", "falso")


def test_anexo_trocado_interrompe_mesmo_sem_asserts(tmp_path):
    """Erro 90: o sha256 era conferido por `assert`, que `python -O` apaga.

    Roda o script de verdade, com `-O`, numa cópia e sobre planilhas válidas de mentira:
    só o sha256 pode barrá-las, e nenhum artefato pode ser gravado.
    """
    braco = tmp_path / "braco"
    (braco / "scripts").mkdir(parents=True)
    (braco / "dados").mkdir()
    shutil.copy(A / "scripts" / "estrutura.py", braco / "scripts")
    shutil.copy(A / "dados" / "FONTES.tsv", braco / "dados")
    for moesm in ("MOESM3", "MOESM4", "MOESM7"):
        _planilha_sentinela(tmp_path / f"40478_2025_2168_{moesm}_ESM.xlsx")
    r = subprocess.run([sys.executable, "-O", "-I", str(braco / "scripts" / "estrutura.py"), str(tmp_path)],
                       capture_output=True, text=True)
    assert r.returncode != 0 and "sha256 não confere" in r.stderr, r.stdout + r.stderr
    assert not (braco / "resultados").exists(), "gravou estrutura de um anexo trocado"


def test_pedir_uma_coluna_de_desfecho_levanta():
    """A lista de recusa tem de ser um guarda, não um comentário."""
    linha = ES.Linha([("gene", "STX6"), ("uniprot", "O43752")])
    assert linha["gene"] == "STX6"
    for pedido in ("p-value", "Beta_Coefficienta", "Q-valueb", "Log2_Fold_Change (NPX)"):
        with pytest.raises(ES.CegueiraViolada):
            linha[pedido]
    with pytest.raises(KeyError):
        linha["coluna_que_nao_e_desfecho"]
    # E o plano não promete mais do que isto.
    assert "nada impede alguém de editar" in CORRIDO


def test_as_fontes_tem_sha256_e_nada_grande_versionado():
    """Cada anexo é identificado por sha256 de todos os bytes, não por URL."""
    with open(A / "dados" / "FONTES.tsv", encoding="utf-8") as f:
        fontes = list(csv.DictReader(f, delimiter="\t"))
    assert len(fontes) == 3
    for fonte in fontes:
        assert len(fonte["sha256"]) == 64 and int(fonte["bytes"]) > 0
        assert fonte["url"].startswith("https://static-content.springer.com/")
        assert "10.1186%2Fs40478-025-02168-9" in fonte["url"]
        # Erro 73: chave, arquivo, URL e sha256 não eram ligados entre si, e o sha256 de um
        # anexo podia estar na linha de outro. MOESM4 é a tabela de desfecho.
        moesm = {"anexo3_painel": "MOESM3", "anexo4_diferencial": "MOESM4",
                 "anexo7_anotacao": "MOESM7"}[fonte["chave"]]
        assert fonte["arquivo_publicado"] == f"40478_2025_2168_{moesm}_ESM.xlsx"
        assert fonte["url"].endswith("/" + fonte["arquivo_publicado"])
        linha = [x for x in PLANO.split("\n") if x.startswith(f"| {moesm} — ")]
        assert len(linha) == 1 and f"`{fonte['sha256'][:8]}…`" in linha[0], fonte["chave"]
    assert not list((A / "dados").glob("*.xlsx")), "os anexos não são versionados: só o selo"


def test_os_confundidores_declarados_entram_no_plano():
    """Atraso punção-início, limite de detecção, KNN: declarados antes, não depois."""
    for pedaco in ("1,1 mês no MM(V)1 contra 8,0 no MV2K", "KNN (k = 3)",
                   "49 das 92", "invalida leitura causal"):
        assert pedaco in CORRIDO, pedaco


def _confere_tabela_de_mutacoes(mu, linhas, antes, md):
    assert linhas == mu.linhas_da_lista([True] * len(mu.MUTACOES)), (
        "mutacoes.json não corresponde à lista, ou tem guarda que não reprova")
    assert md == mu.tabela(linhas, antes), "rode scripts/mutacoes.py --grava"
    nomes = set(re.findall(r"(?m)^def (test_\w+)", Path(__file__).read_text(encoding="utf-8")))
    assert {m[0] for m in mu.MUTACOES} == nomes - {mu.DA_TABELA}, "há guarda sem mutação"
    for _, arquivo, de, _ in mu.MUTACOES:
        if de is not None:
            texto = (RAIZ / arquivo).read_text(encoding="utf-8")
            assert texto.count(de) == 1, f"mutação caduca em {arquivo}: {de!r}"


def test_a_tabela_de_mutacoes_esta_em_dia():
    """Todo guarda deste arquivo tem um erro plantado que o faz reprovar, e a tabela diz isso."""
    mu = _modulo("mutacoes")
    linhas, antes = (json.loads((A / "resultados" / n).read_text(encoding="utf-8"))
                     for n in ("mutacoes.json", "mutacoes_antes.json"))
    md = (A / "MUTACOES.md").read_text(encoding="utf-8")
    _confere_tabela_de_mutacoes(mu, linhas, antes, md)
    # Este guarda não pode estar na própria tabela; as mutações dele ficam aqui.
    furada = [dict(m) for m in linhas]
    furada[3]["reprovou"] = False
    trocada = [dict(m) for m in antes]                     # erro 80: posição não é identidade
    a = next(i for i, m in enumerate(trocada) if m["reprovava"] is False)
    b = next(i for i, m in enumerate(trocada) if m["reprovava"] is True)
    trocada[a]["reprovava"], trocada[b]["reprovava"] = True, False
    assert mu.tabela(linhas, antes[::-1]) == md, "a ordem do arquivo não pode importar"
    for caso in ((furada, antes, md), (linhas[1:], antes, md), (linhas, trocada, md),
                 (linhas, antes[1:], md),
                 (linhas, antes, md.replace("**passava**", "reprovava", 1))):
        with pytest.raises(AssertionError):
            _confere_tabela_de_mutacoes(mu, *caso)
