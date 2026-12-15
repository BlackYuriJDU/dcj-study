# -*- coding: utf-8 -*-
"""test_censo_catalogo.py — gates do Censo Público da sCJD (PR 0).

Chama research/censo/scripts/verifica_catalogo.py (set-diff catálogo local ×
CATALOGO.json, atlas, triagem e sha256 dos planos pré-registrados) e confere
que atualiza_catalogo.py nunca acessa a rede dentro de teste. Sem rede.
"""
import copy
import csv
import importlib.util
import json
import subprocess
import sys
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
SCRIPTS = BASE / "research" / "censo" / "scripts"
CENSO = BASE / "research" / "censo"


def _modulo(nome):
    spec = importlib.util.spec_from_file_location(nome, SCRIPTS / f"{nome}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _catalogo():
    return json.loads((CENSO / "CATALOGO.json").read_text(encoding="utf-8"))


def test_verifica_catalogo_passa():
    r = subprocess.run([sys.executable, "-I", str(SCRIPTS / "verifica_catalogo.py")],
                       capture_output=True, text=True, cwd=BASE)
    assert r.returncode == 0, r.stdout + r.stderr
    assert "linhas no catálogo local: 25 (24 após deduplicar)" in r.stdout
    assert "entradas em CATALOGO.json: 26" in r.stdout


def test_set_diff_detecta_entrada_faltante_e_linha_inventada():
    vc = _modulo("verifica_catalogo")
    linhas = vc.linhas_catalogo(
        (BASE / vc.CATALOGO_LOCAL).read_text(encoding="utf-8"))
    ent = _catalogo()["entradas"]
    assert vc.set_diff(linhas, ent, {"A1": "5"}) == []
    sem_9 = [e for e in ent if e["id"] != "GSE124571"]
    assert any("linha 9" in e for e in vc.set_diff(linhas, sem_9))
    inventada = copy.deepcopy(ent) + [dict(ent[0], id="GSE0", linhas_catalogo=["99"])]
    assert any("linha 99" in e for e in vc.set_diff(linhas, inventada))
    sem_alias = copy.deepcopy(ent)
    for e in sem_alias:
        e.pop("aliases", None)
    assert any("SRP229077" in e for e in vc.set_diff(linhas, sem_alias))


def test_deduplicacao_gcst_a1():
    por_linha = {}
    for e in _catalogo()["entradas"]:
        for l in e["linhas_catalogo"]:
            por_linha.setdefault(l, []).append(e["id"])
    assert por_linha["A1"] == por_linha["5"] == ["GCST90001389"]


def test_gse90977_fora_do_escopo_humano():
    """IMPACTO IMP-001: confere a correção registrada; não reconsulta o GEO."""
    e = {x["id"]: x for x in _catalogo()["entradas"]}["GSE90977"]
    assert e["especie"] == "Mus musculus" and e["classe"] == "C"
    assert e["status"] == "fora_de_escopo_especie"
    vc = _modulo("verifica_catalogo")
    ent = copy.deepcopy(_catalogo()["entradas"])
    for x in ent:
        if x["id"] == "GSE90977":
            x.update(especie="Homo sapiens", classe="A")
    erros = vc.valida_correcoes(ent)
    assert any("GSE90977.especie" in m for m in erros)



def test_pxd050656_fora_do_escopo_humano():
    """IMPACTO IMP-002: confere a correção registrada (PR 3a, TRIAGEM_FINAL.md); não reconsulta o PRIDE."""
    e = {x["id"]: x for x in _catalogo()["entradas"]}["PXD050656"]
    assert e["especie"] == "Ovis aries" and e["classe"] == "C"
    assert e["status"] == "fora_de_escopo_especie"
    triagem = (CENSO / "TRIAGEM_FINAL.md").read_text(encoding="utf-8")
    assert "PMID 39520708" in triagem and "Ovis aries" in triagem
    vc = _modulo("verifica_catalogo")
    ent = copy.deepcopy(_catalogo()["entradas"])
    for x in ent:
        if x["id"] == "PXD050656":
            x.update(especie="Homo sapiens", classe="B")
    erros = vc.valida_correcoes(ent)
    assert any("PXD050656.especie" in m for m in erros)
    assert any("PXD050656.classe" in m for m in erros)

def test_replica_tecnica_gse124571_fora_do_primario():
    with open(CENSO / "ATLAS_METADADOS.tsv", encoding="utf-8", newline="") as f:
        linhas = [r for r in csv.DictReader(f, delimiter="\t")
                  if r["accession"] == "GSE124571"]
    rep = [r for r in linhas if r["replicate_of"] != "NA"]
    assert len(rep) == 1
    assert rep[0]["library_id"] == "replicate sCJD_2"
    assert rep[0]["independence_group"] == "sCJD_2"
    assert "excluir_do_primario=sim" in rep[0]["covariates"]
    n = sum(int(r["covariates"].split("n_doadores=")[1].split(";")[0])
            for r in linhas if "n_doadores=" in r["covariates"])
    assert n == 20


def test_planos_tem_exposicao_previa_e_sha_confere():
    vc = _modulo("verifica_catalogo")
    assert vc.valida_planos(BASE) == []
    for acc in ("GSE124571", "GSE214373", "GSE214374"):
        txt = (CENSO / "planos" / f"{acc}.md").read_text(encoding="utf-8")
        assert "## exposicao_previa" in txt
        assert "## Desfecho primário (um)" in txt
        assert "MDE" in txt


def test_atualiza_catalogo_recusa_sem_rede_e_dentro_de_teste():
    for args in ([], ["--rede"]):
        r = subprocess.run(
            [sys.executable, "-I", str(SCRIPTS / "atualiza_catalogo.py"), *args],
            capture_output=True, text=True, cwd=BASE)
        assert r.returncode == 2, (args, r.stdout, r.stderr)
        assert "recusado" in r.stderr
    assert not (CENSO / "busca_bruta").exists()


def test_gate_allowlist_de_dataset():
    gc = _modulo("gate_censo")
    padroes = gc.allowlist(None, "GSE124571")
    ok = ["research/censo/GSE124571/RELATORIO.md", "tests/test_censo_GSE124571.py"]
    assert gc.fora_da_allowlist(ok, padroes) == []
    ruins = ["research/censo/CATALOGO.json", "pipeline/lib/ols.py",
             "tests/test_censo_GSE214373.py", "requirements.txt"]
    assert gc.fora_da_allowlist(ruins, padroes) == ruins
    assert gc.fora_da_allowlist(["corpus/numbers.json"], gc.ALLOW_FUNDACAO) == \
        ["corpus/numbers.json"]
