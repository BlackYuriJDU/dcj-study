#!/usr/bin/env python3
"""Confere a ESTRUTURA dos anexos sem ler nenhum valor de desfecho (o INV da Camada A).

Esta é a rotina que gerou `estrutura.json` **antes** de o plano ser congelado. Não foi
a primeira a abrir os anexos: um rascunho nunca versionado imprimiu 12 células de
desfecho de três outras proteínas, e isso está declarado no §2 do plano.

O que a primeira versão prometia e não cumpria, achado por revisão antes do merge
e registrado em `CORRECOES.md`: ela lia a planilha inteira para uma lista de
listas — log2FC, beta, P e Q inclusive — e usava `RECUSADAS` só para *relatar*
quais colunas de desfecho existiam. Nada falhava se alguém imprimisse uma delas.
A cegueira era disciplina, exatamente o que o texto negava.

O que esta versão garante, e é só isto: depois do cabeçalho, **nenhuma célula de
coluna recusada é projetada para estrutura nenhuma**. Cada linha de dado vira uma
`Linha`, que contém apenas as colunas de identificação; pedir uma coluna recusada
pelo nome levanta `CegueiraViolada`. Então não há como imprimir, somar ou gravar
um desfecho sem acrescentar uma leitura nova — o que apareceria no diff.

O que ela NÃO garante, e fica dito: nada impede alguém de editar este arquivo. A
garantia é sobre o que os dados deste script contêm, não sobre o futuro dele.

As linhas acima do cabeçalho (título da tabela) são lidas inteiras, porque é como
se acha o cabeçalho; nenhuma delas tem valor de desfecho.

Uso: .venv/bin/python -I research/liquor_stx6/scripts/estrutura.py /pasta/com/os/anexos
Grava `../resultados/estrutura.json`.
"""

import csv
import hashlib
import json
import re
import sys
from collections import Counter
from pathlib import Path

import openpyxl

AQUI = Path(__file__).resolve().parent
FONTES = AQUI.parent / "dados" / "FONTES.tsv"
SAIDA = AQUI.parent / "resultados" / "estrutura.json"

# Colunas que esta rotina NÃO pode tocar enquanto a camada estiver cega.
RECUSADAS = {"log2_fold_change (npx)", "beta_coefficienta", "p-value", "q-valueb"}
IDENTIFICACAO = {"olink protein id", "uniprot", "gene", "panel", "group comparison",
                 "extended olink protein name", "protein", "extended name"}


class CegueiraViolada(RuntimeError):
    """Alguém pediu uma coluna de desfecho enquanto a camada está cega."""


class Linha(dict):
    """Linha de dado com SÓ as colunas permitidas. Pedir outra levanta."""

    __slots__ = ()

    def __missing__(self, chave):
        if str(chave).lower() in RECUSADAS:
            raise CegueiraViolada(
                f"coluna de desfecho pedida com a camada cega: {chave!r}. "
                "Ler isto exige mudar o plano congelado e registrar em EMENDAS.md.")
        raise KeyError(chave)


def t(v):
    return "" if v is None else str(v).strip()


def _selo(identificadores):
    """sha256 da lista ORDENADA de identificadores: só identificação, cego.

    É lista e não conjunto de propósito: a troca de um ensaio ausente por outro
    duplicado, que mantém a contagem em 797, muda os dois; um ensaio só duplicado
    muda a lista e não mudaria o conjunto.
    """
    return hashlib.sha256("\n".join(sorted(identificadores)).encode("utf-8")).hexdigest()


def estrutura(caminho, chave):
    wb = openpyxl.load_workbook(caminho, read_only=True, data_only=True)
    ws = wb[wb.sheetnames[0]]
    abas = list(wb.sheetnames)
    fluxo = ws.iter_rows(values_only=True)

    # 1) Acha o cabeçalho. Só as linhas até ele são lidas inteiras (título da tabela).
    acima, cab = [], None
    for r in fluxo:
        linha = [t(c) for c in r]
        if sum(1 for c in linha if c) >= 3:
            cab = linha
            break
        acima.append(linha)
    if cab is None:
        raise SystemExit(f"cabeçalho não encontrado em {caminho}")

    col = {nome.lower(): i for i, nome in enumerate(cab) if nome}
    proibidas = sorted(set(col) & RECUSADAS)
    # 2) Daqui em diante, só estes índices são projetados. Os outros nunca são lidos.
    permitidas = {nome: i for nome, i in col.items() if nome in IDENTIFICACAO}
    # A 1ª coluna vira identificador: ela também passa pela lista, sem exceção de posição.
    nome_id = cab[0].lower()
    if nome_id not in IDENTIFICACAO:
        raise CegueiraViolada(f"a primeira coluna não é de identificação: {cab[0]!r}")
    nome_grupo = "group comparison" if "group comparison" in permitidas else None

    # 3) Varre o corpo projetando cada linha para as colunas permitidas.
    dados, rodape = [], []
    for r in fluxo:
        ident = t(r[0])
        if not ident:
            continue
        linha = Linha((nome, t(r[i])) for nome, i in permitidas.items())
        if nome_grupo is not None and not linha[nome_grupo]:
            rodape.append(ident)
        else:
            dados.append(linha)
    wb.close()

    identificadores = [linha[nome_id] for linha in dados]
    saida = {
        "chave": chave, "arquivo": Path(caminho).name, "abas": abas,
        "titulo_publicado": acima[0][0] if acima and acima[0] else cab[0],
        "linhas_na_planilha": len(acima) + 1 + len(dados) + len(rodape),
        "colunas": len(cab),
        "cabecalho": [c for c in cab if c],
        "colunas_de_valor_presentes_e_nao_lidas": proibidas,
        "colunas_projetadas": sorted(permitidas),
        "linhas_de_rodape": rodape,
        "linhas_de_dado": len(dados),
        "identificadores_distintos": len(set(identificadores)),
        "selo_do_conjunto": _selo(identificadores),
    }
    if nome_grupo is not None:
        por_comparacao = {}
        for linha in dados:
            por_comparacao.setdefault(linha[nome_grupo], []).append(linha[nome_id])
        saida["linhas_por_comparacao"] = {g: len(v) for g, v in por_comparacao.items()}
        saida["selo_do_conjunto_por_comparacao"] = {g: _selo(v) for g, v in por_comparacao.items()}
        saida["comparacoes"] = len(por_comparacao)
        selos = set(saida["selo_do_conjunto_por_comparacao"].values())
        saida["todas_as_comparacoes_tem_o_mesmo_conjunto"] = len(selos) == 1
        # Se todas têm o mesmo conjunto, o selo da comparação é o do anexo do painel.
        saida["selo_do_conjunto"] = selos.pop() if len(selos) == 1 else saida["selo_do_conjunto"]
    if "panel" in permitidas:
        saida["ensaios_por_painel"] = dict(sorted(
            Counter(linha["panel"] for linha in dados).items()))
        saida["genes_com_mais_de_um_ensaio"] = {
            g: n for g, n in Counter(
                linha["gene"] for linha in dados if linha["gene"]).items() if n > 1}
        # Metadado de plataforma do alvo e dos controles: nenhuma destas colunas é desfecho.
        alvos = ("STX6", "STX16", "NEFL", "MAPT", "ENO2")
        saida["metadado_de_plataforma"] = {
            linha[nome_id]: {"uniprot": linha["uniprot"], "gene": linha["gene"],
                             "painel": linha["panel"]}
            for linha in dados if linha[nome_id].upper() in alvos}
    else:
        saida["alvo_presente"] = any(
            re.fullmatch(r"STX6", i, re.I) or i.upper().startswith("STX6")
            for i in identificadores)
    return saida


def _painel_e_diferencial(anexos):
    """Os dois anexos têm o mesmo conjunto de ensaios? Anexo ausente levanta, não confirma.

    Com `.get()` nos dois lados, faltar ambos comparava None com None e gravava `true`.
    """
    selos = {a["chave"]: a["selo_do_conjunto"] for a in anexos}
    faltam = {"anexo3_painel", "anexo4_diferencial"} - set(selos)
    if faltam:
        raise SystemExit(f"INV incompleto: falta {sorted(faltam)} em FONTES.tsv")
    return selos["anexo3_painel"] == selos["anexo4_diferencial"]


def main(pasta):
    pasta = Path(pasta)
    with open(FONTES, encoding="utf-8") as f:
        fontes = list(csv.DictReader(f, delimiter="\t"))
    resultado = {
        "regra": ("depois do cabeçalho, só as colunas de identificação são projetadas; pedir "
                  "uma coluna de RECUSADAS pelo nome levanta CegueiraViolada, então nenhum "
                  "desfecho pode ser impresso ou gravado sem uma leitura nova no diff"),
        "o_que_isto_nao_garante": "nada impede alguém de editar este script",
        "colunas_recusadas": sorted(RECUSADAS), "anexos": [],
    }
    for fonte in fontes:
        caminho = pasta / fonte["arquivo_publicado"]
        bruto = caminho.read_bytes()
        # `raise`, e não `assert`: com `python -O` o assert some e o anexo trocado passaria.
        if hashlib.sha256(bruto).hexdigest() != fonte["sha256"]:
            raise SystemExit(f"sha256 não confere: {caminho.name}")
        resultado["anexos"].append(estrutura(caminho, fonte["chave"]))
    resultado["painel_e_diferencial_tem_o_mesmo_conjunto"] = _painel_e_diferencial(resultado["anexos"])
    SAIDA.parent.mkdir(parents=True, exist_ok=True)
    SAIDA.write_text(json.dumps(resultado, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    for a in resultado["anexos"]:
        print(f"{a['chave']:20s} {a['linhas_de_dado']:>5d} linhas de dado, "
              f"{a['identificadores_distintos']:>4d} identificadores distintos"
              f"{', ' + str(a['comparacoes']) + ' comparações' if 'comparacoes' in a else ''}"
              f"  selo {a['selo_do_conjunto'][:12]}")
        if a["colunas_de_valor_presentes_e_nao_lidas"]:
            print(f"  colunas de valor presentes e NÃO projetadas: "
                  f"{a['colunas_de_valor_presentes_e_nao_lidas']}")
        if "todas_as_comparacoes_tem_o_mesmo_conjunto" in a:
            print(f"  as {a['comparacoes']} comparações têm o mesmo conjunto de ensaios: "
                  f"{a['todas_as_comparacoes_tem_o_mesmo_conjunto']}")
    print("painel e diferencial têm o mesmo conjunto:",
          resultado["painel_e_diferencial_tem_o_mesmo_conjunto"])


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    main(sys.argv[1])
