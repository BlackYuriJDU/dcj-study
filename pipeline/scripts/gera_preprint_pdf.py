#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
gera_preprint_pdf.py — Markdown → PDF limpo para submissão (medRxiv/bioRxiv).

Por que existe: o PDF de 2026-08-30 levou caixas ■ para expoentes/superscritos
(⁻ ⁴ ⁵...) e subscritos (₂ ₃ ₄) — fora do Latin-1 das fontes base do PDF.
Este script troca esses glifos ANTES de renderizar por texto comum, que o
ReportLab sobe ou desce de linha (10⁻¹⁵, H₂, π_i viram <super> e <sub>).
Greekglyphs (λ β ρ × → ≈ ≥ √ ∝ ↑ ↓ — –) passam intactos: o ReportLab os
mapeia à fonte Symbol, que os contém (verificado na extração do PDF).

Entrada:  preprint/manuscrito_preprint.md
Saídas:   preprint/manuscrito_preprint.pdf (canonical)
Outro manuscrito: gera_preprint_pdf.py ENTRADA.md SAIDA.pdf
(ex.: preprint/stx6_mieloide/manuscript.md → manuscript.pdf; alvo make pdf-stx6)
Com --linhas depois dos caminhos, numera as linhas do texto, como o PCI pede
(alvo make pdf-sulfatideo).
"""
import re
import unicodedata
from pathlib import Path

from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import cm
from reportlab.platypus import (Image, KeepTogether, Paragraph,
                                SimpleDocTemplate, Spacer, Table, TableStyle)
from reportlab.lib.utils import ImageReader

BASE = Path(__file__).resolve().parents[2]
SRC = BASE / "preprint" / "manuscrito_preprint.md"
DST = BASE / "preprint" / "manuscrito_preprint.pdf"

SUP = dict(zip("⁻⁺⁰¹²³⁴⁵⁶⁷⁸⁹", "-+0123456789"))
SUB = dict(zip("₀₁₂₃₄₅₆₇₈₉", "0123456789"))
SUB_LETRAS = {"ᵢ": "_i", "ᵣ": "_r", "ᵤ": "_u", "ₑ": "_e", "ₒ": "_o",
              "ₓ": "_x", "ₐ": "_a", "ₕ": "_h", "ₖ": "_k", "ₗ": "_l",
              "ₘ": "_m", "ₙ": "_n", "ₚ": "_p", "ₛ": "_s", "ₜ": "_t",
              "ⱼ": "_j"}


def sanear(texto: str) -> str:
    # \x03…\x04 e \x05…\x06 viram <super> e <sub> em inline(), depois do escape
    texto = re.sub(r"([⁻⁺⁰¹²³⁴⁵⁶⁷⁸⁹]+)",
                   lambda m: "\x03" + "".join(SUP[c] for c in m.group(1)) + "\x04", texto)
    texto = re.sub(r"([₀-₉ᵢᵣᵤₑₒₓₐₕₖₗₘₙₚₛₜⱼ]+)",
                   lambda m: "\x05" + "".join(SUB_LETRAS.get(c, SUB.get(c, "")).lstrip("_")
                                              for c in m.group(1)) + "\x06",
                   texto)
    # Latin Extended (ex.: Areškevičiūtė → Areskeviciute): fora do Latin-1 =
    # caixa no PDF; NFKD remove diacríticos com segurança.
    return "".join(
        ("".join(b for b in unicodedata.normalize("NFKD", c) if ord(b) < 128)
         if 0x100 <= ord(c) <= 0x24F else c)
        for c in texto)


estilos = getSampleStyleSheet()
H1 = ParagraphStyle("h1", parent=estilos["Heading1"], fontSize=15, spaceAfter=8, keepWithNext=1)
H2 = ParagraphStyle("h2", parent=estilos["Heading2"], fontSize=13,
                    spaceBefore=12, spaceAfter=6, keepWithNext=1)
H3 = ParagraphStyle("h3", parent=estilos["Heading3"], fontSize=11.5,
                    spaceBefore=8, spaceAfter=4, keepWithNext=1)
BODY = ParagraphStyle("body", parent=estilos["BodyText"], fontSize=9.5,
                      leading=13, alignment=4)
MONO = ParagraphStyle("mono", parent=estilos["Code"], fontSize=7.5, leftIndent=0,
                      leading=9.5)
# Bloco de citação do Markdown ("> ..."): usado na nota de correção da v0.5.
NOTA = ParagraphStyle("nota", parent=BODY, leftIndent=10, rightIndent=6,
                      backColor=colors.whitesmoke, borderPadding=3)


class Numerado(Paragraph):
    """Parágrafo que escreve na margem o número de cada linha, contado no documento inteiro."""
    ligado = False
    linha = 0

    def draw(self):
        super().draw()
        if not Numerado.ligado:
            return
        self.canv.saveState()
        self.canv.setFont("Helvetica", 6.5)
        self.canv.setFillColor(colors.grey)
        for i in range(len(self.blPara.lines)):
            Numerado.linha += 1
            self.canv.drawRightString(-8, self.height - self.style.fontSize - i * self.style.leading,
                                      str(Numerado.linha))
        self.canv.restoreState()


LEGENDA = ParagraphStyle("legenda", parent=BODY, fontSize=8.5, leading=11)
# Figura no Markdown: uma linha "![legenda](caminho relativo ao manuscrito)",
# o mesmo que um leitor de Markdown resolve.
FIGURA = re.compile(r"^!\[(.+)\]\((.+)\)$")
LARGURA_UTIL = A4[0] - 4 * cm


def figura(legenda: str, caminho: str):
    """Imagem na largura útil da página, com a proporção original, e a
    legenda logo abaixo; as duas ficam juntas na mesma página."""
    arq = (SRC.parent / caminho).resolve()
    if not arq.is_file():
        raise FileNotFoundError(f"figura citada no manuscrito não existe: {caminho}")
    w, h = ImageReader(str(arq)).getSize()
    img = Image(str(arq), width=LARGURA_UTIL, height=LARGURA_UTIL * h / w)
    return KeepTogether([img, Spacer(1, 3),
                         Numerado(inline(legenda), LEGENDA), Spacer(1, 8)])


def inline(t: str) -> str:
    # links primeiro, guardados à parte e antes de sanear(): ênfase, código e
    # a troca de caracteres não mexem no destino.
    # Destino com um nível de parênteses equilibrados: https://x.org/a_(b)
    links = []

    def guarda(m):
        links.append(m.group(2).replace("&", "&amp;").replace("<", "&lt;")
                     .replace(">", "&gt;").replace("'", "&#39;"))
        return f"\x00{len(links) - 1}\x01{m.group(1)}\x02"
    t = re.sub(r"\[([^\]]+)\]\((https?://(?:[^()\s]|\([^()\s]*\))+)\)", guarda, t)
    t = sanear(t)
    t = t.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
    t = re.sub(r"\*\*(.+?)\*\*", r"<b>\1</b>", t)
    t = re.sub(r"\*(.+?)\*", r"<i>\1</i>", t)
    t = re.sub(r"`(.+?)`", r"<font face='Courier'>\1</font>", t)
    t = re.sub(r"\x03(.*?)\x04", r"<super size='70%'>\1</super>", t)
    t = re.sub(r"\x05(.*?)\x06", r"<sub size='70%' rise='2'>\1</sub>", t)
    t = re.sub(r"\x00(\d+)\x01(.*?)\x02",
               lambda m: f"<link href='{links[int(m.group(1))]}' color='blue'>{m.group(2)}</link>", t)
    return t


def para_tabela(linhas):
    brutas = [[c.strip() for c in l.split("|")[1:-1]]
              for l in linhas if l.strip("|").strip()]
    brutas = [c for c in brutas if c and not all(re.match(r"^:?-+:?$", x) for x in c)]
    if not brutas:
        return None
    cel = [[Paragraph(inline(x), MONO) for x in c] for c in brutas]
    ncol = len(cel[0])
    # largura de cada coluna proporcional ao texto dela (a maior palavra ou
    # até 24 caracteres), para não quebrar palavras no meio em colunas estreitas
    def peso(i):
        textos = [re.sub(r"[*`]", "", c[i]) for c in brutas if i < len(c)]
        maior_palavra = max(len(w) for x in textos for w in (x.split() or [""]))
        return max(maior_palavra, min(24, max(len(x) for x in textos)), 4)
    pesos = [peso(i) for i in range(ncol)]
    util = A4[0] - 4 * cm
    t = Table(cel, colWidths=[util * w / sum(pesos) for w in pesos])
    t.setStyle(TableStyle([
        ("GRID", (0, 0), (-1, -1), 0.25, colors.lightgrey),
        ("VALIGN", (0, 0), (-1, -1), "TOP"),
        ("BACKGROUND", (0, 0), (-1, 0), colors.whitesmoke),
    ]))
    return t


def main():
    m = re.search(r"Preprint draft (v[0-9.]+)", SRC.read_text(encoding="utf-8"))
    versao = m.group(1) if m else ""
    titulo = f"dcj-study preprint {versao}".strip()
    if SRC.name != "manuscrito_preprint.md":  # outro manuscrito: título do '# '
        h1 = next((l[2:] for l in SRC.read_text(encoding="utf-8").splitlines()
                   if l.startswith("# ")), titulo)
        titulo = h1.replace("*", "")
    doc = SimpleDocTemplate(str(DST), pagesize=A4,
                            leftMargin=2 * cm, rightMargin=2 * cm,
                            topMargin=2 * cm, bottomMargin=2 * cm,
                            title=titulo, author="Arthur Araújo da Silva")
    story, pbuf, tabbuf = [], [], []
    estado = {"nota": False}

    def flush_para():
        if pbuf:
            texto = " ".join(pbuf).strip()
            if texto:
                story.append(Numerado(inline(texto),
                                      NOTA if estado["nota"] else BODY))
                story.append(Spacer(1, 4))
            pbuf.clear()

    def flush_tab():
        if tabbuf:
            t = para_tabela(tabbuf)
            if t:
                story.append(t)
                story.append(Spacer(1, 6))
            tabbuf.clear()

    for raw in SRC.read_text(encoding="utf-8").splitlines():
        l = raw.rstrip()
        if l.startswith("|") and l.endswith("|"):
            flush_para()
            tabbuf.append(l)
            continue
        flush_tab()
        fig = FIGURA.match(l.strip())
        if fig:
            flush_para()
            story.append(figura(fig.group(1), fig.group(2)))
            continue
        # bloco de citação: tira o marcador e muda o estilo do parágrafo
        em_nota = l.startswith(">")
        if em_nota != estado["nota"]:
            flush_para()
            estado["nota"] = em_nota
        if em_nota:
            l = l[1:].strip()
        # item de lista: cada item é um parágrafo próprio, com marcador
        if l.startswith("- "):
            flush_para()
            pbuf.append("• " + l[2:])
            continue
        # item numerado (listas e referências): idem, com o número que já tem
        if re.match(r"\d{1,2}\. ", l):
            flush_para()
            pbuf.append(l)
            continue
        if l.startswith("### "):
            flush_para(); story.append(Numerado(inline(l[4:]), H3))
        elif l.startswith("## "):
            flush_para(); story.append(Numerado(inline(l[3:]), H2))
        elif l.startswith("# "):
            flush_para(); story.append(Numerado(inline(l[2:]), H1))
        elif l.strip() in ("---", ""):
            flush_para()
        else:
            pbuf.append(l)
    flush_para(); flush_tab()
    doc.build(story)
    print(f"[ok] {DST}")


if __name__ == "__main__":
    import sys
    args = [a for a in sys.argv[1:] if a != "--linhas"]
    Numerado.ligado = "--linhas" in sys.argv
    if Numerado.ligado:  # versão para revisão: sem justificar, os espaços ficam iguais
        BODY.alignment = 0
    if len(args) == 2:
        SRC = Path(args[0]).resolve()
        DST = Path(args[1]).resolve()
    elif args:
        sys.exit("uso: gera_preprint_pdf.py [ENTRADA.md SAIDA.pdf] [--linhas]")
    if SRC == DST or DST.suffix.lower() != ".pdf":
        sys.exit("a saída tem de ser um .pdf diferente da entrada")
    main()
