# -*- coding: utf-8 -*-
"""
test_dossie_apendice_a.py — O Apêndice A do dossiê de auditoria roda e confere.

O apêndice traz um script em Python (só biblioteca padrão) e a saída esperada.
Até 2026-12-15 o script quebrava no passo do oráculo (`KeyError: 'PP4_colocR'`),
porque a saída do `coloc.abf` real ganhou uma linha de cabeçalho `#` e ninguém
rodava o apêndice. Este teste extrai o bloco do próprio dossiê, roda-o sobre os
dois TSV versionados e exige a saída esperada escrita logo abaixo dele.

As seis linhas de PP.H2–H4 têm de bater caractere a caractere. A última linha é
ruído de ponto flutuante (~1e-16), que pode variar com a libm: dela se exige só
que o valor do texto e o recalculado fiquem abaixo de 1e-12.
"""
import re
import subprocess
import sys
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
DOSSIE = BASE / "auditoria" / "DOSSIE_AUDITORIA_DCJ_STUDY.md"
ENTRADA = BASE / "pipeline" / "data" / "stx6_crosscheck_input.tsv"
SAIDA_R = BASE / "pipeline" / "data" / "stx6_crosscheck_colocR_output.tsv"


def _bloco(texto, rotulo, depois_de):
    """Primeiro bloco ```<rotulo> depois do marcador `depois_de`."""
    inicio = texto.index(depois_de)
    m = re.compile(r"^```" + rotulo + r"\n(.*?)^```$", re.S | re.M).search(texto, inicio)
    assert m, f"bloco {rotulo} não encontrado depois de {depois_de!r}"
    return m.group(1)


def _apendice():
    texto = DOSSIE.read_text(encoding="utf-8")
    script = _bloco(texto, "python", "## Apêndice A")
    esperado = _bloco(texto, "text", "Saída esperada:").splitlines()
    comando = _bloco(texto, "bash", "## Apêndice A").strip()
    return script, esperado, comando


def test_apendice_a_roda_e_reproduz_a_saida_esperada(tmp_path):
    script, esperado, _ = _apendice()
    arq = tmp_path / "verifica_ancoras_coloc.py"
    arq.write_text(script, encoding="utf-8")
    r = subprocess.run([sys.executable, "-I", str(arq), str(ENTRADA), str(SAIDA_R)],
                       cwd=BASE, capture_output=True, text=True, check=False)
    assert r.returncode == 0, r.stderr
    obtido = r.stdout.splitlines()
    assert len(obtido) == len(esperado) == 7
    assert obtido[:6] == esperado[:6]

    rot = "max |SNP.PP.H4 - coloc.abf R| = "
    assert obtido[6].startswith(rot) and esperado[6].startswith(rot)
    assert float(obtido[6][len(rot):]) < 1e-12
    assert float(esperado[6][len(rot):]) < 1e-12


def test_apendice_a_ancoras_batem_com_a_secao_2_1():
    """As linhas [D] do apêndice são as âncoras que o resto do repositório cita."""
    _, esperado, _ = _apendice()
    d = {ln.split("]")[1].split("H2=")[0].strip(): ln for ln in esperado if ln.startswith("[D]")}
    assert "H4=0.979605" in d["oficial (W 0.04 / 0.0225)"]
    assert "H3=0.020388" in d["oficial (W 0.04 / 0.0225)"]
    assert "H4=0.827677" in d["p12=1e-06"]
    # a linha [A] guarda o erro da v0.4 (H3 ≈ 0,995), registrado em CORRECOES.md
    assert "H3=0.994997" in esperado[0]

    texto = DOSSIE.read_text(encoding="utf-8")
    secao = texto[texto.index("### 2.1 "):texto.index("### 2.2 ")]
    for v in ("0.979605", "0.020388"):
        assert v.replace(".", ",") in secao
    # a seção 2.1 cita a diferença do oráculo com dois algarismos, como o apêndice imprime
    assert esperado[6].endswith("= 1.1e-16") and "1,1×10⁻¹⁶" in secao


def test_apendice_a_comando_usa_os_arquivos_versionados():
    _, _, comando = _apendice()
    partes = comando.split()
    assert partes[0] == "python3" and partes[1].endswith("verifica_ancoras_coloc.py")
    assert partes[2:] == [str(p.relative_to(BASE)) for p in (ENTRADA, SAIDA_R)]
    for p in (ENTRADA, SAIDA_R):
        assert p.exists()
