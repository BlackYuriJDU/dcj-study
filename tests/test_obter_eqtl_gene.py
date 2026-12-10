# -*- coding: utf-8 -*-
"""Issue #13: obter_eqtl_gene.py usa os mesmos datasets, a mesma janela e o
mesmo formato dos caches de STX6, mudando só o gene. Testado sem rede."""
import importlib.util
import sys
from pathlib import Path

import pytest

BASE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(BASE / "pipeline" / "lib"))
import fontes_qtl as F  # noqa: E402


def _script():
    spec = importlib.util.spec_from_file_location(
        "obter_eqtl_gene", BASE / "pipeline" / "scripts" / "obter_eqtl_gene.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_stx6_continua_padrao():
    reg = F.datasets("ge")[0]
    assert reg["gene"] == "STX6"
    assert F.nome_cache(reg).endswith("_stx6.tsv")
    assert F.GENES["STX6"][0] == F.STX6 == "ENSG00000135823"
    # ID conferido no Open Targets (busca por símbolo e consulta direta)
    assert F.GENES["KIAA1614"][0] == "ENSG00000135835"


def test_baixa_kiaa1614_nos_mesmos_datasets(tmp_path, monkeypatch):
    destino = tmp_path / "proveniencia_qtl_kiaa1614.tsv"
    monkeypatch.setattr(F, "GENES", dict(F.GENES, KIAA1614=(F.KIAA1614, destino)))
    vistos = []

    def remoto(reg):
        vistos.append((reg["dataset_id"], reg["gene"]))
        return "180950000\tA\tG\trs1\t0.5\t0.1\t0.1\t0.2"

    stx6 = F.datasets("ge")                       # lê do DATA real
    monkeypatch.setattr(F, "_consultar_remoto", remoto)
    monkeypatch.setattr(F, "DATA", tmp_path)
    mod = _script()
    monkeypatch.setattr(sys, "argv", ["obter_eqtl_gene.py", "KIAA1614"])
    assert mod.main() == 0
    assert vistos == [(r["dataset_id"], "KIAA1614") for r in stx6]
    meta, regs = F.carregar_proveniencia("KIAA1614")
    assert [r["dataset_id"] for r in regs] == [r["dataset_id"] for r in stx6]
    assert [r["n_amostras"] for r in regs] == [r["n_amostras"] for r in stx6]
    assert "ENSG00000135835" in meta["filtro_ge"]
    for r in regs:
        cache = tmp_path / F.nome_cache(r)
        assert cache.name.endswith("_kiaa1614.tsv")
        assert F.sha256_arquivo(cache) == r["sha256"] and r["linhas"] == 1
        assert F.ler_eqtl(r)[0][:3] == (180950000, "A", "G")


@pytest.mark.parametrize("arg", [[], ["STX6"], ["XYZ"]])
def test_argumento_invalido(monkeypatch, arg):
    mod = _script()
    monkeypatch.setattr(sys, "argv", ["obter_eqtl_gene.py"] + arg)
    assert mod.main() == 2


def test_retentativa_relê_a_janela_inteira(monkeypatch):
    mod = _script()
    chamadas = []

    def remoto(reg):
        chamadas.append(1)
        if len(chamadas) < 3:
            raise ValueError("iteration failed (error code -2)")
        return "ok"

    monkeypatch.setattr(F, "_consultar_remoto", remoto)
    assert mod.consultar_com_retentativa({"dataset_id": "X"}, espera=0) == "ok"
    assert len(chamadas) == 3


def test_retentativa_desiste_e_propaga(monkeypatch):
    mod = _script()

    def remoto(reg):
        raise OSError("rede")

    monkeypatch.setattr(F, "_consultar_remoto", remoto)
    with pytest.raises(OSError):
        mod.consultar_com_retentativa({"dataset_id": "X"}, espera=0)


def test_falha_no_meio_nao_troca_o_conjunto_ativo(tmp_path, monkeypatch):
    destino = tmp_path / "proveniencia_qtl_kiaa1614.tsv"
    destino.write_text("antigo\n")
    monkeypatch.setattr(F, "GENES", dict(F.GENES, KIAA1614=(F.KIAA1614, destino)))
    stx6 = F.datasets("ge")
    ativo = tmp_path / F.nome_cache(dict(stx6[0], gene="KIAA1614"))
    ativo.write_text("antigo\n")
    chamadas = []

    def remoto(reg):
        chamadas.append(reg["dataset_id"])
        if len(chamadas) == 3:
            raise OSError("rede")
        return "1\tA\tG\trs1\t0.5\t0.1\t0.1\t0.2"

    monkeypatch.setattr(F, "_consultar_remoto", remoto)
    monkeypatch.setattr(F, "DATA", tmp_path)
    mod = _script()
    monkeypatch.setattr(mod, "TENTATIVAS", 1)
    monkeypatch.setattr(sys, "argv", ["obter_eqtl_gene.py", "KIAA1614"])
    with pytest.raises(OSError):
        mod.main()
    assert ativo.read_text() == "antigo\n"
    assert destino.read_text() == "antigo\n"


def test_publicacao_falha_e_volta_ao_conjunto_anterior(tmp_path, monkeypatch):
    """Se uma troca falhar no meio, caches e proveniência voltam juntos ao
    estado anterior (achado do CodeRabbit no PR #21)."""
    import os as _os
    monkeypatch.setattr(F, "DATA", tmp_path)
    mod = _script()
    destino = tmp_path / "prov.tsv"
    destino.write_text("prov antiga\n")
    area = tmp_path / "area"
    area.mkdir()
    novos = []
    for i in range(3):
        (tmp_path / f"c{i}.tsv").write_text(f"antigo {i}\n")
        n = area / f"c{i}.tsv"
        n.write_text(f"novo {i}\n")
        novos.append(n)
    real = _os.replace
    chamadas = []

    def replace(a, b):
        chamadas.append(b)
        if len(chamadas) == 3:
            raise OSError("disco")
        return real(a, b)

    monkeypatch.setattr(mod.os, "replace", replace)
    with pytest.raises(OSError):
        mod.publicar(novos, destino, "prov nova\n")
    for i in range(3):
        assert (tmp_path / f"c{i}.tsv").read_text() == f"antigo {i}\n"
    assert destino.read_text() == "prov antiga\n"
    assert not list(tmp_path.glob("*.novo.*"))
    assert not list(tmp_path.glob("*.bak.*"))


def test_publicacao_com_sucesso_nao_deixa_sobras(tmp_path, monkeypatch):
    monkeypatch.setattr(F, "DATA", tmp_path)
    mod = _script()
    destino = tmp_path / "prov.tsv"
    destino.write_text("prov antiga\n")
    (tmp_path / "c0.tsv").write_text("antigo\n")
    area = tmp_path / "area"
    area.mkdir()
    (area / "c0.tsv").write_text("novo\n")
    mod.publicar([area / "c0.tsv"], destino, "prov nova\n")
    assert (tmp_path / "c0.tsv").read_text() == "novo\n"
    assert destino.read_text() == "prov nova\n"
    assert sorted(x.name for x in tmp_path.iterdir()) == ["area", "c0.tsv", "prov.tsv"]


def test_restauracao_continua_e_propaga_o_erro_original(tmp_path, monkeypatch, capsys):
    """Uma restauração que falha não interrompe as outras; o backup dela fica
    e o erro propagado é o da troca, não o da restauração."""
    import os as _os
    monkeypatch.setattr(F, "DATA", tmp_path)
    mod = _script()
    destino = tmp_path / "prov.tsv"
    destino.write_text("prov antiga\n")
    area = tmp_path / "area"
    area.mkdir()
    novos = []
    for i in range(3):
        (tmp_path / f"c{i}.tsv").write_text(f"antigo {i}\n")
        (area / f"c{i}.tsv").write_text(f"novo {i}\n")
        novos.append(area / f"c{i}.tsv")
    real = _os.replace
    chamadas = []

    def replace(a, b):
        chamadas.append((str(a), str(b)))
        if len(chamadas) == 3:
            raise OSError("troca")
        if ".bak." in str(a) and str(b).endswith("c1.tsv"):
            raise OSError("restauração")
        return real(a, b)

    monkeypatch.setattr(mod.os, "replace", replace)
    with pytest.raises(OSError, match="troca"):
        mod.publicar(novos, destino, "prov nova\n")
    assert (tmp_path / "c0.tsv").read_text() == "antigo 0\n"   # restaurado
    assert (tmp_path / "c2.tsv").read_text() == "antigo 2\n"   # nunca trocado
    assert list(tmp_path.glob("c1.tsv.bak.*"))                  # backup mantido
    assert "restauração incompleta" in capsys.readouterr().err
    assert not list(tmp_path.glob("*.novo.*"))


def test_copia_que_falha_nao_deixa_temporarios(tmp_path, monkeypatch):
    monkeypatch.setattr(F, "DATA", tmp_path)
    mod = _script()
    area = tmp_path / "area"
    area.mkdir()
    for i in range(2):
        (area / f"c{i}.tsv").write_text("novo\n")
    real = mod.shutil.copyfile
    n = []

    def copia(a, b):
        n.append(1)
        real(a, b)
        if len(n) == 2:
            raise OSError("disco cheio")

    monkeypatch.setattr(mod.shutil, "copyfile", copia)
    with pytest.raises(OSError):
        mod.publicar([area / "c0.tsv", area / "c1.tsv"], tmp_path / "p.tsv", "x\n")
    assert not list(tmp_path.glob("*.novo.*"))
    assert not (tmp_path / "c0.tsv").exists()
