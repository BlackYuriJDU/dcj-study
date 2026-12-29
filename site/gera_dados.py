"""Gera os dados que o site lithofoundation.org lê desta pesquisa.

Os números vêm do repositório; os textos dos achados, em inglês e português,
vêm de `site/achados.json`. Cada texto guarda a impressão digital da linha do
FINDINGS.md em que foi revisado: se a linha muda, ou se surge um achado novo, a
geração (e `tests/test_site_dados.py`) falha até alguém revisar o texto.

Uso:
    python3 -I site/gera_dados.py                    # só confere; sai 1 se houver erro
    python3 -I site/gera_dados.py --saida DIR        # grava DIR/site.json
    python3 -I site/gera_dados.py --revisei SLUG...  # depois de reler e corrigir o texto
"""

import argparse
import hashlib
import json
import math
import re
import subprocess
import sys
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
REPO = "https://github.com/BlackYuriJDU/dcj-study"
TSV = "pipeline/data/stx6_crosscheck_input.tsv"
FORMATO = 1  # sobe quando o site precisar mudar para ler o arquivo
CAMPOS = ("short", "title", "plain", "number", "caveat")
TIPOS = ("reproduction", "extension", "hypothesis", "reanalysis", "correction", "descriptive")


def ler(rel, base=BASE):
    return (base / rel).read_text(encoding="utf-8")


def achar(padrao, texto, onde):
    m = re.search(padrao, texto, re.M)
    if not m:
        raise ValueError(f"{onde}: não achei {padrao!r}")
    return m


def linhas_findings(texto):
    """Cada linha das tabelas de resultados do FINDINGS.md: resultado, tipo, relatório, digital."""
    saida, na_tabela = [], False
    for linha in texto.splitlines():
        if not linha.startswith("|"):
            na_tabela = False
        elif linha.startswith("| Result |"):
            na_tabela = True
        elif na_tabela and not linha.startswith("|---"):
            celulas = [c.strip() for c in re.split(r"(?<!\\)\|", linha)[1:-1]]
            # |Δ| sem escape abre colunas a mais; o resultado, o tipo e o relatório ficam nas pontas
            link = re.search(r"\]\(([^)\s]+)\)", celulas[-1])
            if link:
                relatorio = link.group(1)
            elif celulas[-1] == "same" and saida:
                relatorio = saida[-1]["relatorio"]
            else:
                raise ValueError(f"FINDINGS.md: linha sem relatório: {celulas[0][:80]}")
            tipo = celulas[1].split()[0].rstrip(";,(").lower()
            if tipo not in TIPOS:
                raise ValueError(f"FINDINGS.md: tipo desconhecido {celulas[1]!r}")
            saida.append({"resultado": celulas[0], "tipo": tipo,
                          "exploratorio": "exploratory" in celulas[1],
                          "relatorio": relatorio, "linha": linha,
                          "digital": hashlib.sha256(linha.encode()).hexdigest()[:16]})
    return saida


def endereco(rel, base=BASE):
    alvo = base / rel
    if not alvo.exists():
        raise ValueError(f"FINDINGS.md aponta para {rel}, que não existe")
    return f"{REPO}/{'tree' if alvo.is_dir() else 'blob'}/main/{rel}"


def erros_dos_textos(textos, linhas):
    """Tudo o que impede publicar: achado sem texto, texto órfão, desatualizado ou incompleto."""
    erros = []
    por_resultado = {}
    grupos = {g["id"] for g in textos["grupos"]}
    slugs = [a["slug"] for a in textos["achados"]]
    erros += [f"slug repetido: {s}" for s in sorted({s for s in slugs if slugs.count(s) > 1})]
    for a in textos["achados"]:
        if a["resultado"] in por_resultado:
            erros.append(f"{a['slug']}: dois textos para a mesma linha")
        por_resultado[a["resultado"]] = a
        if not re.fullmatch(r"[a-z0-9]+(-[a-z0-9]+)*", a["slug"]):
            erros.append(f"{a['slug']}: slug inválido")
        if a["grupo"] not in grupos:
            erros.append(f"{a['slug']}: grupo desconhecido {a['grupo']!r}")
        for lingua in ("en", "pt"):
            erros += [f"{a['slug']}: falta {lingua}.{c}" for c in CAMPOS
                      if not str(a.get(lingua, {}).get(c, "")).strip()]
    for linha in linhas:
        a = por_resultado.pop(linha["resultado"], None)
        if a is None:
            erros.append(f"achado sem texto em site/achados.json: {linha['resultado'][:90]}")
        elif a["linha_revisada"] != linha["digital"]:
            erros.append(f"{a['slug']}: a linha do FINDINGS.md mudou; releia o texto do site, corrija nas duas "
                         f"línguas e rode python3 -I site/gera_dados.py --revisei {a['slug']}")
    erros += [f"{a['slug']}: a linha saiu do FINDINGS.md ou mudou de título" for a in por_resultado.values()]
    return erros


def conferencias(textos, base=BASE):
    """Conferências cegas com resultado (a mesma regra de tests/test_metadados_citacao.py)."""
    saida = []
    for p in sorted((base / "verificacao").glob("[0-9][0-9]-*")):
        if not any(a.name != ".gitkeep" for a in (p / "resultados").glob("*")):
            continue
        num = p.name[:2]
        nome = textos["conferencias"].get(num)
        if not nome or not nome.get("en") or not nome.get("pt"):
            raise ValueError(f"site/achados.json: falta o nome da conferência {num} ({p.name}) nas duas línguas")
        saida.append({"id": num, "nome": nome, "href": f"{REPO}/tree/main/verificacao/{p.name}"})
    return saida


def grafico_stx6(commit, base=BASE):
    """Mesmo formato do src/data/stx6.json do site (scripts/build_data.py de lá)."""
    bruto = (base / TSV).read_bytes()
    linhas = bruto.decode().strip().split("\n")
    cab = linhas[0].split("\t")

    def nlp(p):
        return round(-math.log10(max(float(p), 1e-300)), 3)

    variantes = []
    for linha in linhas[1:]:
        r = dict(zip(cab, linha.split("\t")))
        z_g = float(r["beta_gwas"]) / float(r["se_gwas"])
        z_e = float(r["beta_eqtl_meta"]) / float(r["se_eqtl_meta"])
        variantes.append({"pos": int(r["pos_b37"]), "g": nlp(r["p_gwas"]),
                          "e": nlp(r["p_eqtl_meta"]), "same": z_g * z_e > 0})
    variantes.sort(key=lambda v: v["pos"])
    return {"source": f"{REPO}/blob/{commit}/{TSV}", "commit": commit,
            "sha256": hashlib.sha256(bruto).hexdigest(), "build": "GRCh37", "chrom": "1",
            "n": len(variantes), "variants": variantes}


def gerar(commit, data, base=BASE):
    textos = json.loads(ler("site/achados.json", base))
    findings = ler("FINDINGS.md", base)
    linhas = linhas_findings(findings)
    erros = erros_dos_textos(textos, linhas)
    if erros:
        raise ValueError("\n".join(erros))
    por_resultado = {a["resultado"]: a for a in textos["achados"]}
    achados = []
    for linha in linhas:
        a = por_resultado[linha["resultado"]]
        pt = linha["relatorio"]
        en = re.sub(r"\.md$", ".en.md", pt)
        achados.append({
            "slug": a["slug"], "grupo": a["grupo"], "tipo": linha["tipo"],
            "exploratorio": linha["exploratorio"],
            "href": {"en": endereco(en if en != pt and (base / en).exists() else pt, base),
                     "pt": endereco(pt, base)},
            "en": {c: a["en"][c] for c in CAMPOS}, "pt": {c: a["pt"][c] for c in CAMPOS}})
    cff = ler("CITATION.cff", base)
    cegas = conferencias(textos, base)
    return {
        "formato": FORMATO,
        "commit": commit,
        "data": data,
        "versao": achar(r"^version: (v[\d.]+)$", cff, "CITATION.cff").group(1),
        "data_da_versao": achar(r'^date-released: "(\d{4}-\d\d-\d\d)"$', cff, "CITATION.cff").group(1),
        "doi": achar(r"^doi: (\S+)$", cff, "CITATION.cff").group(1),
        "testes": int(achar(r"^NUCLEO_ESPERADO = (\d+)$", ler("tests/test_docs_i18n.py", base),
                            "tests/test_docs_i18n.py").group(1)),
        "conferencias": cegas,
        "grupos": textos["grupos"],
        "achados": achados,
        "stx6": grafico_stx6(commit, base),
    }


def marcar_revisados(slugs, base=BASE):
    caminho = base / "site/achados.json"
    textos = json.loads(caminho.read_text(encoding="utf-8"))
    digital = {l["resultado"]: l["digital"] for l in linhas_findings(ler("FINDINGS.md", base))}
    por_slug = {a["slug"]: a for a in textos["achados"]}
    for s in slugs:
        if s not in por_slug:
            raise ValueError(f"não existe texto com o slug {s!r}")
        if por_slug[s]["resultado"] not in digital:
            raise ValueError(f"{s}: o campo \"resultado\" não é igual a nenhuma linha do FINDINGS.md")
        por_slug[s]["linha_revisada"] = digital[por_slug[s]["resultado"]]
    caminho.write_text(json.dumps(textos, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def main(argv=None):
    ap = argparse.ArgumentParser(description="Dados do site a partir da pesquisa")
    ap.add_argument("--saida", type=Path, help="pasta onde gravar site.json")
    ap.add_argument("--revisei", nargs="+", metavar="SLUG", help="marca o texto como revisado")
    args = ap.parse_args(argv)
    try:
        if args.revisei:
            marcar_revisados(args.revisei)
        commit, data = subprocess.run(["git", "show", "-s", "--format=%H %cs", "HEAD"], cwd=BASE, text=True,
                                      capture_output=True, check=True).stdout.split()
        dados = gerar(commit, data)
    except ValueError as e:
        print(e, file=sys.stderr)
        return 1
    if args.saida:
        args.saida.mkdir(parents=True, exist_ok=True)
        (args.saida / "site.json").write_text(
            json.dumps(dados, ensure_ascii=False, separators=(",", ":")) + "\n", encoding="utf-8")
    print(f"{len(dados['achados'])} achados, {dados['testes']} testes, {len(dados['conferencias'])} conferências "
          f"cegas, {dados['versao']}, {dados['commit'][:7]}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
