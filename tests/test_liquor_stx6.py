"""Camada A — sintaxina-6 no líquor: trava o poder, a escala, a cegueira e o congelamento.

Nada aqui lê valor de desfecho. O que se protege é: (a) os números do plano são os que o
script imprime; (b) a conversão NPX(log2) -> desvio-padrão bate por outra rota; (c) a
estrutura conferida no INV é a registrada; (d) o script de estrutura recusa, por
construção, as colunas de valor; (e) o plano está congelado por sha256.
"""

import csv
import hashlib
import json
import re
import subprocess
import sys
from math import sqrt
from pathlib import Path

import pytest
from scipy import stats

RAIZ = Path(__file__).resolve().parent.parent
A = RAIZ / "research" / "liquor_stx6"
PLANO = (A / "PRE_REGISTRO.md").read_text(encoding="utf-8")
CORRIDO = " ".join(PLANO.split())


@pytest.fixture(scope="module")
def poder():
    subprocess.run([sys.executable, "-I", str(A / "scripts" / "poder.py")], check=True)
    return json.loads((A / "resultados" / "poder.json").read_text(encoding="utf-8"))


@pytest.fixture(scope="module")
def estrutura():
    return json.loads((A / "resultados" / "estrutura.json").read_text(encoding="utf-8"))


def _br(v, casas):
    return f"{v:.{casas}f}".replace(".", ",")


def test_o_plano_esta_congelado_por_sha256():
    """Plano antes do dado: o selo é o que prova, e ele tem de bater."""
    congelamento = (A / "CONGELAMENTO.md").read_text(encoding="utf-8")
    achado = re.search(r"sha256\s+([0-9a-f]{64})\s+PRE_REGISTRO\.md", congelamento)
    assert achado, "o CONGELAMENTO.md tem de trazer o sha256 do plano"
    real = hashlib.sha256((A / "PRE_REGISTRO.md").read_bytes()).hexdigest()
    assert achado.group(1) == real, "o plano mudou depois de congelado: isso vai para EMENDAS.md"


def test_os_grupos_sao_os_publicados(poder):
    """126 casos e 42 controles: é daqui que sai todo o resto."""
    assert poder["grupos"] == {"MM(V)1": 42, "VV2": 42, "MV2K": 42, "CTRL": 42}
    assert poder["casos"] == 126
    assert poder["proteinas_no_painel"] == 797 and poder["comparacoes_na_tabela"] == 7
    assert poder["alfa_primario_unilateral"] == 0.05
    assert "126 casos" in CORRIDO and "42 controles" in CORRIDO


def test_o_mde_bate_com_scipy(poder):
    """Segunda rota: o MDE do script contra a normal do scipy, linha a linha."""
    for L in poder["linhas"]:
        fator = sqrt(1 / L["n1"] + 1 / L["n2"])
        uni = (stats.norm.isf(0.05) + stats.norm.isf(0.20)) * fator
        bil = (stats.norm.isf(0.025) + stats.norm.isf(0.20)) * fator
        bonf = (stats.norm.isf(0.05 / 797 / 2) + stats.norm.isf(0.20)) * fator
        assert L["mde_unilateral_0_05"] == pytest.approx(uni, abs=5e-4), L["comparacao"]
        assert L["mde_bilateral_0_05"] == pytest.approx(bil, abs=5e-4), L["comparacao"]
        assert L["mde_bonferroni_797"] == pytest.approx(bonf, abs=5e-4), L["comparacao"]
        # A margem de equivalência é, por declaração, o próprio MDE unilateral.
        assert L["margem_de_equivalencia"] == L["mde_unilateral_0_05"], L["comparacao"]
    primario = [L for L in poder["linhas"] if "primário" in L["comparacao"]]
    assert len(primario) == 1, "um desfecho primário, não dois"
    assert (primario[0]["n1"], primario[0]["n2"]) == (126, 42)
    # E os números do plano são exatamente os que o script imprimiu.
    assert f"**{_br(primario[0]['mde_unilateral_0_05'], 3)} DP**" in CORRIDO
    assert _br(primario[0]["mde_bonferroni_797"], 3) in CORRIDO
    subtipo = [L for L in poder["linhas"] if L["n1"] == 42 and L["n2"] == 42][0]
    assert _br(subtipo["mde_unilateral_0_05"], 3) in CORRIDO


def test_o_poder_bate_com_scipy(poder):
    """O poder por tamanho de efeito, recalculado por fora, e a frase que ele obriga."""
    fator = sqrt(1 / 126 + 1 / 42)
    for d_txt, valor in poder["poder_no_primario_se_o_efeito_for"].items():
        esperado = float(stats.norm.sf(stats.norm.isf(0.05) - float(d_txt) / fator))
        assert valor == pytest.approx(esperado, abs=5e-4), d_txt
        assert f"{round(valor * 100)}%" in CORRIDO, d_txt
    # Menos da metade das vezes para 0,3 DP: é o que obriga a frase do relatório.
    assert poder["poder_no_primario_se_o_efeito_for"]["0.3"] < 0.55
    assert "não exclui" in CORRIDO and "0,443 DP, não zero" in CORRIDO


def test_a_conversao_de_npx_para_desvio_padrao(poder):
    """d = Phi^-1(1 - P/2) * sqrt(1/n1 + 1/n2): a única ponte de escala deste braço."""
    conv = poder["conversao_npx_para_desvio_padrao"]
    fator = sqrt(1 / 126 + 1 / 42)
    for p_txt, d in conv["exemplos_de_p_no_primario"].items():
        esperado = float(stats.norm.isf(float(p_txt) / 2)) * fator
        assert d == pytest.approx(esperado, abs=5e-4), p_txt
    # O p = 0,05 dá um d MENOR que o MDE a 80% de poder: o MDE embute o poder, o p não.
    assert conv["exemplos_de_p_no_primario"]["0.05"] < 0.443
    assert "residual" in conv["o_desvio_padrao_e"]
    # E o plano declara que o desvio-padrão é o residual, não o bruto.
    assert "desvio-padrão residual do modelo ajustado" in CORRIDO
    for p_txt in ("0.05", "0.01", "0.001"):
        assert _br(conv["exemplos_de_p_no_primario"][p_txt], 3) in CORRIDO, p_txt


def test_a_equivalencia_tem_margem_declarada(poder):
    """Sem TOST com Delta declarado, a expressão 'nulo forte' fica proibida."""
    eq = poder["equivalencia"]
    assert eq["delta_declarado"] == pytest.approx(0.443, abs=5e-4)
    assert "TOST" in eq["procedimento"] and "IC90" in eq["procedimento"]
    assert "nulo forte" in eq["regra"]
    assert "TOST" in CORRIDO and "IC90" in CORRIDO
    assert '"nulo forte" não pode aparecer no relatório' in CORRIDO


def test_um_desfecho_primario_com_direcao_e_alfa_declarados():
    """Uma proteína, uma comparação, uma direção, um alfa: declarados antes do dado."""
    assert "## 4. Desfecho primário: um só" in PLANO
    assert "O43752" in CORRIDO and "Cell Regulation" in CORRIDO
    assert "unilateral, α = 0,05" in CORRIDO
    assert "**maior nos doentes**" in CORRIDO
    # A direção vem de exposição prévia, e o plano admite isso em vez de fingir previsão.
    assert "não é uma previsão independente" in CORRIDO
    # O beta primário é o ajustado, com a frase do rodapé do próprio anexo.
    assert "age, sex, and diagnostic group as covariates" in CORRIDO
    # E o braço não se vende como mais do que é.
    for proibido in ("causalidade", "biomarcador", "diagnóstico"):
        assert proibido in CORRIDO, f"o plano tem de negar explicitamente: {proibido}"


def test_os_controles_estao_declarados_antes(estrutura):
    """PC, NC e calibração do painel: todos nomeados no plano e presentes no painel."""
    painel = [a for a in estrutura["anexos"] if a["chave"] == "anexo3_painel"][0]
    meta = painel["metadado_de_plataforma"]
    for pc in ("NEFL", "MAPT", "ENO2"):
        assert pc in meta, f"controle positivo {pc} tem de estar no painel"
        assert pc in CORRIDO, f"controle positivo {pc} tem de estar declarado no plano"
        assert meta[pc]["uniprot"] in CORRIDO, pc
    # Controle de especificidade: mesma família, mesmo painel, sem sinal de GWAS.
    assert meta["STX16"]["painel"] == meta["STX6"]["painel"] == "Cell Regulation"
    assert "STX16" in CORRIDO and "O14662" in CORRIDO
    # Calibração contra o painel inteiro, com a hierarquia de interpretação fixada.
    for pedaco in ("percentil", "p empírico", "decil superior", "30% dos 797"):
        assert pedaco in CORRIDO, pedaco
    assert "Hierarquia de interpretação" in CORRIDO


def test_o_veredito_tem_tres_estados_e_uma_regra_de_parada():
    """Efeito detectado, limite estreito, indeterminado — e o que mata a ideia."""
    for estado in ("efeito detectado", "limite estreito", "indeterminado"):
        assert f"**{estado}**" in CORRIDO, estado
    assert "O que mata a ideia:" in CORRIDO
    assert "controle positivo falhando" in CORRIDO
    # Ordem de leitura: a sintaxina-6 por último, e isso está escrito.
    assert "por último** a linha da sintaxina-6" in CORRIDO
    assert "EMENDAS.md" in CORRIDO


def test_o_inv_confere_a_estrutura_dos_anexos(estrutura):
    """O que o INV achou, registrado: 797 proteínas nas 7 comparações, nada filtrado."""
    anexos = {a["chave"]: a for a in estrutura["anexos"]}
    assert set(anexos) == {"anexo3_painel", "anexo4_diferencial", "anexo7_anotacao"}

    painel = anexos["anexo3_painel"]
    assert painel["linhas_de_dado"] == painel["identificadores_distintos"] == 797
    assert painel["genes_com_mais_de_um_ensaio"] == {"NPPB": 2}, "a réplica de painel não é da STX6"
    assert painel["metadado_de_plataforma"]["STX6"] == {
        "uniprot": "O43752", "gene": "STX6", "painel": "Cell Regulation"}

    dif = anexos["anexo4_diferencial"]
    assert dif["comparacoes"] == 7
    assert set(dif["linhas_por_comparacao"].values()) == {797}, "nenhuma comparação é filtrada"
    assert dif["linhas_de_dado"] == 797 * 7 == 5579
    assert len(dif["linhas_de_rodape"]) == 3
    assert any("age, sex, and diagnostic group" in r for r in dif["linhas_de_rodape"])
    assert "797 × 7 = 5.579" in CORRIDO

    # A sintaxina-6 não está na tabela de anotação biológica do artigo.
    assert anexos["anexo7_anotacao"]["alvo_presente"] is False
    assert "não** está nela" in CORRIDO


def test_a_cegueira_e_propriedade_do_codigo(estrutura):
    """As colunas de valor estão na lista de recusa, e o INV registra que elas existem."""
    assert set(estrutura["colunas_recusadas"]) == {
        "log2_fold_change (npx)", "beta_coefficienta", "p-value", "q-valueb"}
    dif = [a for a in estrutura["anexos"] if a["chave"] == "anexo4_diferencial"][0]
    assert set(dif["colunas_de_valor_presentes_e_nao_lidas"]) == set(estrutura["colunas_recusadas"])
    fonte = (A / "scripts" / "estrutura.py").read_text(encoding="utf-8")
    assert "RECUSADAS" in fonte and "log2_fold_change (npx)" in fonte
    assert "lista de recusa" in CORRIDO
    # O plano declara o que foi lido e o que não foi, sem ambiguidade.
    assert "Não li:" in CORRIDO
    assert "nenhuma célula de log2FC, beta, P ou Q" in CORRIDO


def test_as_fontes_tem_sha256_e_nada_grande_versionado():
    """Cada anexo é identificado por sha256 de todos os bytes, não por URL."""
    with open(A / "dados" / "FONTES.tsv", encoding="utf-8") as f:
        fontes = list(csv.DictReader(f, delimiter="\t"))
    assert len(fontes) == 3
    for fonte in fontes:
        assert len(fonte["sha256"]) == 64 and int(fonte["bytes"]) > 0
        assert fonte["url"].startswith("https://static-content.springer.com/")
        assert "10.1186%2Fs40478-025-02168-9" in fonte["url"]
        # O plano cita o prefixo do selo de cada anexo.
        assert fonte["sha256"][:8] in CORRIDO, fonte["chave"]
    assert not list((A / "dados").glob("*.xlsx")), "os anexos não são versionados: só o selo"


def test_os_confundidores_declarados_entram_no_plano():
    """Atraso punção-início, limite de detecção, KNN: declarados antes, não depois."""
    for pedaco in ("1,1 mês no MM(V)1 contra 8,0 no MV2K", "KNN (k = 3)",
                   "49 das 92", "invalida leitura causal"):
        assert pedaco in CORRIDO, pedaco
