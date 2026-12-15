#!/usr/bin/env python3
"""verifica_catalogo.py — confere o censo contra o catálogo local. Sem rede.

1. Set-diff: toda linha do catálogo local (tabela principal + adendo) tem de
   estar coberta por pelo menos uma entrada de CATALOGO.json, e toda entrada
   tem de apontar para linhas que existem. Acessos citados na célula de nome
   de cada linha têm de aparecer como `id` ou `aliases` de uma entrada dessa
   linha.
2. Campos: classe A/B/C, formato e status do vocabulário do PROTOCOLO.md.
3. Correções fixadas no PR 0 (GSE90977 camundongo etc.).
4. ATLAS_METADADOS.tsv: schema exato, espécie coerente com o catálogo,
   réplica técnica com grupo de independência do original.
5. TRIAGEM.md: toda entrada B/C aparece com a mesma classe, e vice-versa.
6. PLANO.md: sha256 dos planos pré-registrados confere.

Saída: relatório em texto; código 1 se houver qualquer erro.
Uso: python3 -I research/censo/scripts/verifica_catalogo.py [--raiz DIR]
"""
import argparse
import csv
import hashlib
import json
import re
import sys
from pathlib import Path

RAIZ_REPO = Path(__file__).resolve().parents[3]
CATALOGO_LOCAL = "research/catalogo_datasets_prionicas_CJD.md"
CENSO = "research/censo"

CLASSES = {"A", "B", "C"}
FORMATOS = {"raw", "processado", "agregado", "portal", "sob_pedido", "sem_dataset"}
STATUS = {
    "ja_analisado_no_repo", "plano_pre_registrado", "elegivel_trilho_a",
    "pendente_verificacao", "comparador_genetico", "fora_de_escopo_especie",
    "superserie", "sob_pedido", "agregado_descritivo", "referencia_controle",
    "sem_dataset", "inviavel_recursos",
}
CAMPOS = ["id", "linhas_catalogo", "nome", "tipo_dado", "formato", "classe",
          "status", "especie", "n_catalogo", "escopo", "url"]
SCHEMA_ATLAS = ("study accession subseries sample_id donor_id library_id "
                "replicate_of independence_group species condition tissue region "
                "sex age platform covariates n_cells url retrieved sha256").split()

RE_LINHA = re.compile(r"^\| (\d+|A\d+) \| (.+?) \|")
RE_ACESSO = re.compile(
    r"\b(GSE\d+|GCST\d+|PRJ[EN][AB]\d+|PXD\d+|NCT\d+|SRP\d+|mgh_prnp_freeze2)\b")

# Correções do PR 0: (id, campo, valor esperado ou função de teste, motivo)
CORRECOES = [
    ("GSE90977", "especie", "Mus musculus", "camundongo no GEO oficial"),
    ("GSE90977", "classe", "C", "fora do escopo de sCJD humana"),
    ("GSE90977", "status", "fora_de_escopo_especie", "modelo animal"),
    ("GSE40562", "status", "comparador_genetico", "FFI"),
    ("GSE30643", "status", "comparador_genetico", "gCJD"),
    ("mgh_prnp_freeze2", "status", "comparador_genetico", "príon genético"),
    ("GSE40562", "classe", "C", "FFI"),
    ("GSE30643", "classe", "C", "gCJD"),
    ("mgh_prnp_freeze2", "classe", "C", "príon genético"),
    ("GSE124571", "n_verificado", lambda v: "21" in v and "20 doadores" in v
     and "replicate sCJD_2" in v, "21 amostras com 1 réplica técnica"),
    ("GSE214373", "n_verificado", lambda v: "14" in v and "5 sCJD / 9 controle" in v,
     "14 humanas, 5 sCJD / 9 controle"),
    ("GSE214374", "n_verificado", lambda v: "6 bibliotecas" in v and "26 doadores" in v
     and "10 sCJD / 10 controle" in v, "6 bibliotecas, 26 doadores (PR 3b)"),
    ("GSE214374", "classe", "A", "doadores ligados aos núcleos; plano pré-registrado (PR 3a/3b)"),
    ("PXD050656", "especie", "Ovis aries", "ovelha com scrapie (PMID 39520708; TRIAGEM_FINAL.md)"),
    ("PXD050656", "classe", "C", "fora do escopo de sCJD humana"),
    ("PXD050656", "status", "fora_de_escopo_especie", "ovelha"),
    ("GSE214376", "status", "superserie", "supersérie"),
]


def linhas_catalogo(texto):
    """{linha: [acessos citados na célula de nome]} do catálogo local."""
    out = {}
    for ln in texto.splitlines():
        m = RE_LINHA.match(ln)
        if m:
            out[m.group(1)] = RE_ACESSO.findall(m.group(2))
    return out


def set_diff(linhas, entradas, dedup=None):
    """Erros do cruzamento catálogo × entradas."""
    erros = []
    dedup = dedup or {}
    cobertas = {}
    for e in entradas:
        for l in e.get("linhas_catalogo", []):
            cobertas.setdefault(l, []).append(e)
    for l in sorted(set(linhas) - set(cobertas)):
        erros.append(f"linha {l} do catálogo sem entrada em CATALOGO.json")
    for l in sorted(set(cobertas) - set(linhas)):
        erros.append(f"CATALOGO.json aponta para linha {l}, que não existe no catálogo")
    for l, acessos in linhas.items():
        ids = set()
        for e in cobertas.get(l, []):
            ids.add(e["id"])
            ids.update(e.get("aliases", []))
        for a in acessos:
            if a not in ids:
                erros.append(f"linha {l}: acesso {a} não está em nenhuma entrada dessa linha")
    for dup, orig in dedup.items():
        de = {e["id"] for e in cobertas.get(dup, [])}
        do = {e["id"] for e in cobertas.get(orig, [])}
        if not de or de != do:
            erros.append(f"deduplicação {dup}→{orig} não está numa entrada única")
    return erros


def valida_campos(entradas):
    erros = []
    vistos = set()
    for e in entradas:
        i = e.get("id", "?")
        for c in CAMPOS:
            if c not in e:
                erros.append(f"{i}: campo ausente {c}")
        if i in vistos:
            erros.append(f"{i}: id repetido")
        vistos.add(i)
        if e.get("classe") not in CLASSES:
            erros.append(f"{i}: classe inválida {e.get('classe')}")
        if e.get("status") not in STATUS:
            erros.append(f"{i}: status inválido {e.get('status')}")
        fm = e.get("formato", [])
        if not fm or not set(fm) <= FORMATOS:
            erros.append(f"{i}: formato inválido {fm}")
        if e.get("classe") == "A" and e.get("especie") != "Homo sapiens":
            erros.append(f"{i}: classe A exige Homo sapiens")
    return erros


def valida_correcoes(entradas):
    por_id = {e["id"]: e for e in entradas}
    erros = []
    for i, campo, esperado, motivo in CORRECOES:
        e = por_id.get(i)
        if e is None:
            erros.append(f"correção {i}: entrada ausente")
            continue
        v = e.get(campo, "")
        ok = esperado(v) if callable(esperado) else v == esperado
        if not ok:
            erros.append(f"correção {i}.{campo} = {v!r} ({motivo})")
    return erros


def valida_atlas(caminho, entradas):
    erros = []
    por_id = {e["id"]: e for e in entradas}
    with open(caminho, encoding="utf-8", newline="") as f:
        r = csv.reader(f, delimiter="\t")
        cab = next(r)
        if cab != SCHEMA_ATLAS:
            return [f"ATLAS: cabeçalho difere do schema: {cab}"]
        for n, row in enumerate(r, start=2):
            if len(row) != len(SCHEMA_ATLAS):
                erros.append(f"ATLAS linha {n}: {len(row)} colunas")
                continue
            d = dict(zip(SCHEMA_ATLAS, row))
            e = por_id.get(d["accession"])
            if e is None:
                erros.append(f"ATLAS linha {n}: {d['accession']} fora de CATALOGO.json")
            elif d["species"] != e["especie"]:
                erros.append(f"ATLAS linha {n}: espécie {d['species']} ≠ {e['especie']}")
            if d["replicate_of"] != "NA" and d["independence_group"] != d["replicate_of"]:
                erros.append(f"ATLAS linha {n}: réplica fora do grupo de independência do original")
            if d["subseries"] != "NA" and d["subseries"] not in por_id:
                erros.append(f"ATLAS linha {n}: supersérie {d['subseries']} fora do catálogo")
    return erros


def valida_triagem(texto, entradas):
    erros = []
    classe_tri = {}
    secao = None
    for ln in texto.splitlines():
        if ln.startswith("## Classe B"):
            secao = "B"
        elif ln.startswith("## Classe C"):
            secao = "C"
        elif ln.startswith("## "):
            secao = None
        elif secao and ln.startswith("| ") and not ln.startswith("| ID") \
                and not ln.startswith("|---"):
            classe_tri[ln.split("|")[1].strip()] = secao
    por_id = {e["id"]: e for e in entradas}
    for i, c in classe_tri.items():
        if i not in por_id:
            erros.append(f"TRIAGEM: {i} não está em CATALOGO.json")
        elif por_id[i]["classe"] != c:
            erros.append(f"TRIAGEM: {i} classe {c} ≠ {por_id[i]['classe']}")
    for e in entradas:
        if e["classe"] in ("B", "C") and e["id"] not in classe_tri:
            erros.append(f"TRIAGEM: {e['id']} (classe {e['classe']}) ausente")
    return erros


def valida_planos(raiz):
    erros = []
    plano = (raiz / CENSO / "PLANO.md").read_text(encoding="utf-8")
    regs = re.findall(r"`(planos/[\w.]+\.md)` \| `([0-9a-f]{64})`", plano)
    if not regs:
        erros.append("PLANO.md: nenhum sha256 de plano registrado")
    for rel, h in regs:
        p = raiz / CENSO / rel
        if not p.exists():
            erros.append(f"PLANO.md: {rel} não existe")
        elif hashlib.sha256(p.read_bytes()).hexdigest() != h:
            erros.append(f"PLANO.md: {rel} mudou depois do pré-registro (sha256 difere)")
    return erros


def verificar(raiz=RAIZ_REPO):
    raiz = Path(raiz)
    linhas = linhas_catalogo((raiz / CATALOGO_LOCAL).read_text(encoding="utf-8"))
    doc = json.loads((raiz / CENSO / "CATALOGO.json").read_text(encoding="utf-8"))
    ent = doc["entradas"]
    erros = []
    erros += set_diff(linhas, ent, doc.get("regras", {}).get("deduplicacao"))
    erros += valida_campos(ent)
    erros += valida_correcoes(ent)
    erros += valida_atlas(raiz / CENSO / "ATLAS_METADADOS.tsv", ent)
    erros += valida_triagem((raiz / CENSO / "TRIAGEM.md").read_text(encoding="utf-8"), ent)
    erros += valida_planos(raiz)
    resumo = {
        "linhas_catalogo": len(linhas),
        "linhas_apos_dedup": len(linhas) - len(doc.get("regras", {}).get("deduplicacao", {})),
        "entradas": len(ent),
        "classe": {c: sum(e["classe"] == c for e in ent) for c in sorted(CLASSES)},
    }
    return erros, resumo


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--raiz", default=str(RAIZ_REPO))
    a = ap.parse_args(argv)
    erros, resumo = verificar(a.raiz)
    print(f"linhas no catálogo local: {resumo['linhas_catalogo']} "
          f"({resumo['linhas_apos_dedup']} após deduplicar)")
    print(f"entradas em CATALOGO.json: {resumo['entradas']} | classes: {resumo['classe']}")
    for e in erros:
        print("ERRO:", e)
    print("OK" if not erros else f"FALHOU ({len(erros)} erros)")
    return 1 if erros else 0


if __name__ == "__main__":
    sys.exit(main())
