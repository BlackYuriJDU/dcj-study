#!/usr/bin/env python3
"""atualiza_catalogo.py — roda as queries congeladas de BUSCA.md. Exige --rede.

Nunca roda em teste: recusa sem --rede e recusa sempre que for chamado de
dentro do pytest (PYTEST_CURRENT_TEST no ambiente), mesmo com --rede.

O que faz com --rede:
  * executa cada query de QUERIES (GEO, ENA, GWAS Catalog, PRIDE);
  * grava a resposta bruta em research/censo/busca_bruta/<AAAA-MM-DD>/<ID>.json
    e um MANIFESTO.tsv com URL, data, código HTTP e sha256;
  * opcional --geo-miniml GSE90977 ...: baixa só o MINiML de metadados da
    série (nunca matrizes nem dados brutos) para conferir espécie e contagens;
  * lista acessos retornados que não estão em CATALOGO.json como CANDIDATOS.

Não edita CATALOGO.json: incluir um candidato é decisão de triagem, feita
em PR de consolidação. Não baixa dados de análise.
"""
import argparse
import datetime as dt
import hashlib
import json
import os
import re
import sys
import urllib.parse
import urllib.request
from pathlib import Path

RAIZ = Path(__file__).resolve().parents[3]
CENSO = RAIZ / "research" / "censo"

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?"
ESUMMARY = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?"
QUERIES = {
    "Q-GEO-1": EUTILS + urllib.parse.urlencode({
        "db": "gds", "retmax": 500, "retmode": "json",
        "term": '("Creutzfeldt-Jakob Syndrome"[MeSH] OR Creutzfeldt[All Fields] OR '
                'prion[All Fields]) AND "Homo sapiens"[Organism] AND gse[Entry Type]'}),
    "Q-GEO-2": EUTILS + urllib.parse.urlencode({
        "db": "gds", "retmax": 500, "retmode": "json",
        "term": "(Creutzfeldt[All Fields] OR prion[All Fields]) AND gse[Entry Type]"}),
    "Q-ENA-1": "https://www.ebi.ac.uk/ena/portal/api/search?" + urllib.parse.urlencode({
        "result": "study", "format": "json", "fields": "study_accession,study_title",
        "query": 'study_title="*Creutzfeldt*" OR study_title="*prion*"'}),
    "Q-ENA-2": "https://www.ebi.ac.uk/ena/portal/api/search?" + urllib.parse.urlencode({
        "result": "read_run", "format": "json",
        "fields": "run_accession,study_accession,scientific_name",
        "query": 'tax_eq(9606) AND (study_title="*Creutzfeldt*" OR study_title="*prion*")'}),
    "Q-GWAS-1": "https://www.ebi.ac.uk/gwas/rest/api/efoTraits/search/findByEfoTrait?"
                + urllib.parse.urlencode({"trait": "Creutzfeldt Jakob disease"}),
    "Q-GWAS-2": "https://www.ebi.ac.uk/gwas/summary-statistics/api/traits?size=500",
    "Q-PRIDE-1": "https://www.ebi.ac.uk/pride/ws/archive/v2/search/projects?"
                 + urllib.parse.urlencode({"keyword": "Creutzfeldt", "pageSize": 100}),
}
MINIML = "https://ftp.ncbi.nlm.nih.gov/geo/series/{pre}nnn/{acc}/miniml/{acc}_family.xml.tgz"
RE_ACESSO = re.compile(r"\b(GSE\d+|GCST\d+|PRJ[EN][AB]\d+|PXD\d+|ERP\d+|SRP\d+)\b")


def recusa(argv_rede):
    if os.environ.get("PYTEST_CURRENT_TEST"):
        return "recusado: atualiza_catalogo.py nunca roda dentro de teste"
    if not argv_rede:
        return "recusado: esta busca usa a rede; passe --rede explicitamente"
    return None


def baixar(url, destino):
    req = urllib.request.Request(url, headers={"User-Agent": "censo-scjd/1.0"})
    with urllib.request.urlopen(req, timeout=60) as r:
        corpo = r.read()
        codigo = r.status
    destino.write_bytes(corpo)
    return codigo, hashlib.sha256(corpo).hexdigest(), corpo


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--rede", action="store_true", help="autoriza acesso à rede")
    ap.add_argument("--geo-miniml", nargs="*", default=[],
                    help="séries GEO cujo MINiML (só metadados) deve ser baixado")
    a = ap.parse_args(argv)
    motivo = recusa(a.rede)
    if motivo:
        print(motivo, file=sys.stderr)
        return 2
    hoje = dt.date.today().isoformat()
    saida = CENSO / "busca_bruta" / hoje
    saida.mkdir(parents=True, exist_ok=True)
    conhecidos = set()
    for e in json.loads((CENSO / "CATALOGO.json").read_text(encoding="utf-8"))["entradas"]:
        conhecidos.add(e["id"])
        conhecidos.update(e.get("aliases", []))
    manifesto = ["id\turl\tdata\thttp\tsha256"]
    candidatos = set()
    alvos = dict(QUERIES)
    for acc in a.geo_miniml:
        if not re.fullmatch(r"GSE\d+", acc):
            print(f"ignorado (não é GSE): {acc}", file=sys.stderr)
            continue
        alvos[f"MINIML-{acc}"] = MINIML.format(pre=acc[:-3], acc=acc)
    for qid, url in alvos.items():
        ext = ".xml.tgz" if qid.startswith("MINIML") else ".json"
        try:
            codigo, h, corpo = baixar(url, saida / f"{qid}{ext}")
        except Exception as ex:  # registra a falha, não esconde
            manifesto.append(f"{qid}\t{url}\t{hoje}\tERRO:{type(ex).__name__}\tNA")
            print(f"{qid}: falhou ({ex})", file=sys.stderr)
            continue
        manifesto.append(f"{qid}\t{url}\t{hoje}\t{codigo}\t{h}")
        if qid.startswith("Q-GEO"):  # esearch devolve UIDs; o acesso GSE vem do esummary
            ids = json.loads(corpo).get("esearchresult", {}).get("idlist", [])
            if ids:
                url2 = ESUMMARY + urllib.parse.urlencode(
                    {"db": "gds", "retmode": "json", "id": ",".join(ids)})
                try:
                    codigo2, h2, corpo = baixar(url2, saida / f"{qid}-esummary.json")
                    manifesto.append(f"{qid}-esummary\t{url2}\t{hoje}\t{codigo2}\t{h2}")
                except Exception as ex:
                    manifesto.append(f"{qid}-esummary\t{url2}\t{hoje}\tERRO:{type(ex).__name__}\tNA")
        if ext == ".json":
            candidatos.update(set(RE_ACESSO.findall(corpo.decode("utf-8", "replace"))) - conhecidos)
    (saida / "MANIFESTO.tsv").write_text("\n".join(manifesto) + "\n", encoding="utf-8")
    print(f"respostas em {saida.relative_to(RAIZ)}")
    print("CANDIDATOS (não incluídos; triar em PR de consolidação):")
    for c in sorted(candidatos):
        print("  ", c)
    return 0


if __name__ == "__main__":
    sys.exit(main())
