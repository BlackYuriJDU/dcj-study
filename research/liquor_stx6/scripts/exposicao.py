#!/usr/bin/env python3
"""O que as cópias do plano dizem sobre cegueira e leitura de dado, aprovado e selado.

Doze redações negaram uma exposição que existiu (erro 54 do `CORRECOES.md`), e cada guarda que
procurava frase proibida deixou passar outra redação dela (erros 72, 83, 87, 91, 95 e 98). Por isso
a garantia é um selo: o sha256 de cada cópia no momento em que alguém a releu. Qualquer mudança
quebra o selo; do `CHANGELOG.md`, só as entradas que falam deste dado (erro 102). As frases do assunto ficam ao lado só para mostrar o que mudou.

O selo prova que o texto é o que foi aprovado, não que quem aprovou leu com atenção.

Uso, na raiz do repositório:
    python3 -I research/liquor_stx6/scripts/exposicao.py            # mostra o que mudou
    python3 -I research/liquor_stx6/scripts/exposicao.py --aprova   # depois de reler contra o §2
"""

import hashlib
import json
import re
import sys
from pathlib import Path

RAIZ = Path(__file__).resolve().parents[3]
APROVADAS = Path(__file__).resolve().parents[1] / "dados" / "frases_de_exposicao.json"
COPIAS = (
    "research/liquor_stx6/PRE_REGISTRO.md", "research/liquor_stx6/CONGELAMENTO.md",
    "research/programa/ARTE_PREVIA.md", "research/programa/PROGRAMA.md",
    "research/programa/ESCADA.md",
)
_TEMA = re.compile(
    r"\b(?:ceg(?:[oa]s?|ueira)|intact\w+|li|ler|lê\w*|leu|lid[oa]s?|leitura|vi|viu|vist[oa]s?|abr\w+|"
    r"abert[oa]s?|olh\w+|impress[oa]s?|conhec\w+|examin\w+|inspecion\w+|extra[ií]\w+|consult\w+)\b", re.I)


# O CHANGELOG é do repositório inteiro e muda em todo PR: selam-se só as entradas que falam deste dado.
# Uma entrada que não use nenhum destes nomes fica de fora, e isso é um limite declarado.
REGISTRO = "CHANGELOG.md"
_DESTE_DADO = re.compile(
    r"Camada A|liquor_stx6|Mammana|Bentivenga|MOESM|\.xlsx|\banexos?\b|desfecho|\bceg(?:[oa]s?|ueira)\b.*sintaxina",
    re.I | re.S)


def _trecho_selado(caminho, conteudo):
    """O que o selo cobre: a cópia inteira, ou só as entradas deste dado no CHANGELOG."""
    if caminho != REGISTRO:
        return conteudo
    entradas = re.split(r"\n\s*\n|\n(?=- |#)", conteudo.decode("utf-8"))
    return "\n\n".join(e.strip() for e in entradas if _DESTE_DADO.search(e)).encode("utf-8")


def frases(texto):
    """As frases de um texto que tocam no assunto, normalizadas e sem ênfase."""
    partes = re.split(r"(?<=[.:;?!])\s+|\n\s*\n|\n(?=[|#>-])|\|", texto.replace("*", ""))
    return [f for f in (" ".join(p.split()) for p in partes) if _TEMA.search(f)]


def paragrafo_do_acidente(plano):
    """O parágrafo do §2 que declara as 12 células, inteiro."""
    sec2 = " ".join(plano.split("## 2. ")[1].split("\n## 3. ")[0].split())
    return sec2.split("**Li por acidente")[1].split("**O que o código garante")[0].strip()


def retrato(raiz=RAIZ):
    """O estado atual das cópias, na mesma forma do arquivo aprovado."""
    textos = {c: _trecho_selado(c, (raiz / c).read_bytes()) for c in (*COPIAS, REGISTRO)}
    return {
        "o_que_e": "Gerado por scripts/exposicao.py --aprova, depois de alguém reler as cópias contra o "
                   "§2 do PRE_REGISTRO.md.",
        "sha256": {c: hashlib.sha256(b).hexdigest() for c, b in textos.items()},
        "paragrafo_do_acidente": paragrafo_do_acidente(textos[COPIAS[0]].decode("utf-8")),
        "frases": {c: frases(b.decode("utf-8")) for c, b in textos.items()},
    }


def mudancas(aprovado, atual):
    """Uma linha por cópia que não é mais a aprovada, com as frases do assunto que mudaram."""
    saida = []
    for c in atual["sha256"]:
        if aprovado.get("sha256", {}).get(c) != atual["sha256"][c]:
            tem, tinha = atual["frases"][c], aprovado.get("frases", {}).get(c, [])
            saida.append(f"{c} mudou desde a última releitura. Frases novas: "
                         f"{[f for f in tem if f not in tinha]}; sumiram: {[f for f in tinha if f not in tem]}")
    return saida


if __name__ == "__main__":
    agora = retrato()
    antes = json.loads(APROVADAS.read_text(encoding="utf-8")) if APROVADAS.exists() else {
        "sha256": {}, "frases": {}}
    print("\n".join(mudancas(antes, agora)) or "nada mudou desde a última releitura")
    if sys.argv[1:] == ["--aprova"]:
        APROVADAS.write_text(json.dumps(agora, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
