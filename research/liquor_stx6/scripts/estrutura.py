#!/usr/bin/env python3
"""Confere a ESTRUTURA dos anexos sem ler nenhum valor de desfecho (o INV da Camada A).

Esta é a rotina que rodou **antes** de o plano ser congelado. Por construção ela só
pode imprimir: nomes de aba, dimensões, a linha de cabeçalho, as linhas de rodapé,
contagens, e as colunas de identificação (ID do ensaio, UniProt, gene, painel) —
nunca log2FC, beta, P nem Q. A regra está no código, não na disciplina: as colunas
de valor entram numa lista de recusa e o script falha se alguém tentar imprimi-las.

Uso: python3 -I research/liquor_stx6/scripts/estrutura.py /pasta/com/os/anexos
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


def t(v):
    return "" if v is None else str(v).strip()


def _cabecalho(linhas):
    for linha in linhas[:6]:
        if sum(1 for c in linha if c) >= 3:
            return linha
    return linhas[0]


def estrutura(caminho, chave):
    wb = openpyxl.load_workbook(caminho, read_only=True, data_only=True)
    ws = wb[wb.sheetnames[0]]
    linhas = [[t(c) for c in r] for r in ws.iter_rows(values_only=True)]
    abas = list(wb.sheetnames)
    wb.close()

    cab = _cabecalho(linhas)
    col = {nome.lower(): i for i, nome in enumerate(cab) if nome}
    proibidas = sorted(set(col) & RECUSADAS)
    titulo = linhas[0][0]
    corpo = [r for r in linhas[linhas.index(cab) + 1:] if any(r)]

    # Rodapé: linha sem identificador de ensaio em nenhuma coluna de identificação.
    i_grupo = col.get("group comparison")
    rodape = [r[0] for r in corpo if i_grupo is not None and not r[i_grupo] and r[0]]
    dados = [r for r in corpo if r[0] and r not in [c for c in corpo if c[0] in rodape]]

    saida = {
        "chave": chave, "arquivo": Path(caminho).name, "abas": abas,
        "titulo_publicado": titulo,
        "linhas_na_planilha": len(linhas), "colunas": len(cab),
        "cabecalho": [c for c in cab if c],
        "colunas_de_valor_presentes_e_nao_lidas": proibidas,
        "linhas_de_rodape": rodape,
        "linhas_de_dado": len(dados),
        "identificadores_distintos": len({r[0] for r in dados}),
    }
    if i_grupo is not None:
        contas = Counter(r[i_grupo] for r in dados if r[i_grupo])
        saida["linhas_por_comparacao"] = dict(contas)
        saida["comparacoes"] = len(contas)
    if "panel" in col:
        painel = {r[0]: r[col["panel"]] for r in dados}
        saida["ensaios_por_painel"] = dict(sorted(Counter(painel.values()).items()))
        saida["genes_com_mais_de_um_ensaio"] = {
            g: n for g, n in Counter(r[col["gene"]] for r in dados if r[col["gene"]]).items() if n > 1
        }
        # Metadado de plataforma do alvo e dos controles: nenhuma destas colunas é desfecho.
        alvos = ("STX6", "STX16", "NEFL", "MAPT", "ENO2")
        saida["metadado_de_plataforma"] = {
            r[0]: {"uniprot": r[col["uniprot"]], "gene": r[col["gene"]], "painel": r[col["panel"]]}
            for r in dados if r[0].upper() in alvos
        }
    else:
        saida["alvo_presente"] = any(
            re.fullmatch(r"STX6", r[0], re.I) or r[0].upper().startswith("STX6") for r in dados)
    return saida


def main(pasta):
    pasta = Path(pasta)
    with open(FONTES, encoding="utf-8") as f:
        fontes = list(csv.DictReader(f, delimiter="\t"))
    resultado = {"regra": ("este script lê só estrutura e colunas de identificação; as colunas de "
                           "valor (log2FC, beta, P, Q) entram em RECUSADAS e nunca são impressas"),
                 "colunas_recusadas": sorted(RECUSADAS), "anexos": []}
    for fonte in fontes:
        caminho = pasta / fonte["arquivo_publicado"]
        bruto = caminho.read_bytes()
        assert hashlib.sha256(bruto).hexdigest() == fonte["sha256"], caminho
        resultado["anexos"].append(estrutura(caminho, fonte["chave"]))
    SAIDA.parent.mkdir(exist_ok=True)
    SAIDA.write_text(json.dumps(resultado, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    for a in resultado["anexos"]:
        print(f"{a['chave']:20s} {a['linhas_de_dado']:>5d} linhas de dado, "
              f"{a['identificadores_distintos']:>4d} identificadores distintos"
              f"{', ' + str(a['comparacoes']) + ' comparações' if 'comparacoes' in a else ''}")
        if a["colunas_de_valor_presentes_e_nao_lidas"]:
            print(f"  colunas de valor presentes e NÃO lidas: {a['colunas_de_valor_presentes_e_nao_lidas']}")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    main(sys.argv[1])
