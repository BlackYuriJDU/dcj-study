"""Protege research/proteina_gal3st1/: a camada de proteína dos três loci de risco da sCJD.

Refaz as sete colocalizações a partir dos recortes versionados, confere cada uma contra o `coloc`
5.2.3 do R, e compara com o texto do relatório todos os números que ele cita. Protege também a
correção da emenda 1 (orientação pelo alelo de risco, que nos três líderes não é o alelo de efeito
do arquivo da sCJD) e a regra de calibração de P3."""
import csv
import gzip
import hashlib
import importlib.util
import json
import sys
from pathlib import Path
from statistics import NormalDist

import pytest

RAIZ = Path(__file__).resolve().parents[1]
A = RAIZ / "research" / "proteina_gal3st1"
sys.path.insert(0, str(RAIZ / "pipeline" / "lib"))

_spec = importlib.util.spec_from_file_location("proteina_analise", A / "scripts" / "analise.py")
AN = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(AN)

TEXTO = " ".join((A / "RELATORIO.md").read_text(encoding="utf-8").split())
RESUMO = json.loads((A / "resultados" / "resumo.json").read_text(encoding="utf-8"))
FLUIDOS = ["liquor_GAL3ST1", "soro_GAL3ST1", "liquor_STX6", "soro_STX6", "liquor_PRNP", "soro_PRNP"]
TODOS = FLUIDOS + ["plasma_aask_GAL3ST1", "soro_viking_GAL3ST1"]


def _br(x, casas):
    return f"{x:.{casas}f}".replace(".", ",")


def _tsv(p):
    abre = gzip.open if str(p).endswith(".gz") else open
    with abre(p, "rt", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def _iguais(a, b, onde=""):
    if isinstance(a, dict):
        assert a.keys() == b.keys(), onde
        for k in a:
            _iguais(a[k], b[k], f"{onde}/{k}")
    elif isinstance(a, list):
        assert len(a) == len(b), onde
        for i, (x, y) in enumerate(zip(a, b)):
            _iguais(x, y, f"{onde}[{i}]")
    elif isinstance(a, float):
        assert a == pytest.approx(b, abs=0, rel=1e-9), onde
    else:
        assert a == b, onde


@pytest.fixture(scope="module")
def novo():
    return AN.tudo()


def test_pre_registro_nao_mudou():
    h = hashlib.sha256((A / "PRE_REGISTRO.md").read_bytes()).hexdigest()
    assert h in (A / "CONGELAMENTO.md").read_text(encoding="utf-8")
    assert h in TEXTO


def test_recalculo_bate_com_o_resumo_versionado(novo):
    _iguais(json.loads(json.dumps(novo)), RESUMO)


def test_recortes_tem_a_procedencia_declarada():
    """Todo arquivo de dados está no sha256 e toda fonte do FONTES.tsv tem md5 publicado."""
    somas = dict(l.split()[::-1] for l in (A / "sha256_entradas.txt").read_text().strip().splitlines())
    for arq in sorted((A / "dados").glob("*.tsv*")):
        if arq.name == "FONTES.tsv":
            continue
        assert arq.name in somas, arq.name
        assert hashlib.sha256(arq.read_bytes()).hexdigest() == somas[arq.name], arq.name
    fontes = {f["chave"]: f for f in _tsv(A / "dados" / "FONTES.tsv")}
    for chave, _locus, _rot, arquivo, n_pub, _papel in AN.ARQUIVOS:
        assert chave in fontes, chave
        assert len(fontes[chave]["md5_publicado"]) == 32, chave
        assert int(fontes[chave]["n_publicado"]) == n_pub, chave
        if (A / "dados" / arquivo).exists():
            assert fontes[chave]["acesso"] in arquivo, chave


def test_builds_conferidos_em_duas_ancoras_por_janela(novo):
    for chave in TODOS:
        ancoras = novo[chave]["ancoras_de_build_conferidas"]
        assert len(ancoras) == 2, chave
        for rs, (p37, p38) in ancoras.items():
            assert (p37, p38) == AN.ANCORAS[novo[chave]["locus"]][rs], (chave, rs)
    # Os deslocamentos que o relatório cita saem das próprias âncoras
    desloc = {l: {p38 - p37 for p37, p38 in v.values()} for l, v in AN.ANCORAS.items()}
    assert desloc == {"gal3st1": {-395_987}, "stx6": {30_864}, "prnp": {19_354}}
    assert "chr22 (GAL3ST1) −395.987, chr1 (STX6) +30.864, chr20 (PRNP) +19.354" in TEXTO


def test_tabela_de_resultados_do_relatorio(novo):
    limpo = TEXTO.replace("**", "")
    for chave in TODOS:
        v = novo[chave]
        linha = (f"| {v['n_publicado']:,} | {v['n_pares']:,} |".replace(",", ".")
                 + f" {_br(v['sinal_cis']['max_abs_z_proteina'], 2)} | {_br(v['pp']['H1'], 3)} |"
                 + f" {_br(v['pp']['H3'], 3)} | {_br(v['pp']['H4'], 3)} | {v['veredito']} |")
        assert linha in limpo, (chave, linha)


def test_veredito_segue_os_limiares_pre_registrados(novo):
    """PP.H4 >= 0,8 compartilhado; PP.H3 >= 0,8 variantes distintas; entre os dois, indeterminado."""
    for chave in TODOS:
        v = novo[chave]
        esperado = "compartilhado" if v["pp"]["H4"] >= 0.8 else ("variantes distintas" if v["pp"]["H3"] >= 0.8 else "indeterminado")
        assert v["veredito"] == esperado, chave
        assert (chave == "liquor_STX6") == (v["veredito"] == "compartilhado"), chave
    assert novo["liquor_STX6"]["pp"]["H4"] >= 0.8
    # e sobrevive ao prior mais conservador
    assert novo["liquor_STX6"]["pp_H4_por_p12"]["1e-06"] >= 0.8
    for chave in [c for c in TODOS if c != "liquor_STX6"]:
        assert novo[chave]["pp"]["H4"] < 0.5, chave
        assert novo[chave]["pp"]["H3"] < 0.8, chave
        assert novo[chave]["pp"]["H1"] > novo[chave]["pp"]["H3"], chave  # a massa vai para H1


def test_calibracao_p3(novo):
    c = novo["_calibracao"]
    assert c["arquivos_de_fluido"] == len(FLUIDOS) == 6
    assert c["com_sinal_cis_z4"] == ["liquor_STX6"]
    assert c["painel_cego"] is False
    assert "**Um dos seis passou**" in TEXTO
    # o VIKING passa o limiar numérico mas não entra na regra (emenda 4)
    assert novo["soro_viking_GAL3ST1"]["sinal_cis"]["passa_z4"] is True
    assert novo["soro_viking_GAL3ST1"]["papel"] == "direcao"
    emendas = (A / "EMENDAS.md").read_text(encoding="utf-8")
    assert "VIKING não conta para a calibração" in " ".join(emendas.split())


def test_direcao_por_alelo_de_risco(novo):
    """Emenda 1: a orientação é pelo alelo que AUMENTA o risco, que nos três líderes é o alelo
    'outro' do arquivo da sCJD. Refaz o sinal direto da tabela de pares."""
    pares = {}
    for locus in ("gal3st1", "stx6", "prnp"):
        for r in _tsv(RAIZ / "research" / "sulfatideo_gal3st1" / "dados" / f"pares_{locus}.tsv.gz"):
            pares[(locus, int(r["pos37"]))] = r
    for chave in TODOS:
        v, L = novo[chave], novo[chave]["lider_scjd"]
        r = pares[(v["locus"], L["pos37"])]
        beta_scjd = float(r["beta_scjd"])
        assert beta_scjd < 0, chave                       # o alelo de efeito do arquivo é o protetor
        assert L["alelo_de_efeito_do_arquivo_scjd"] == r["ea"] == L["outro"], chave
        assert L["alelo_de_risco"] == r["oa"], chave
        prot = _tsv(A / "dados" / dict((a[0], a[3]) for a in AN.ARQUIVOS)[chave])
        p = next(x for x in prot if int(x["pos37"]) == L["pos37"] and {x["effect_allele"], x["other_allele"]} == {r["ea"], r["oa"]})
        esperado = -float(p["beta"]) if p["effect_allele"] == r["ea"] else float(p["beta"])
        assert L["beta_proteina_por_alelo_de_risco"] == pytest.approx(esperado, abs=5e-5), chave
        assert (L["z_proteina"] > 0) == (esperado > 0), chave
    # e o sulfatídeo no GAL3ST1 sobe com o alelo de risco, como diz o relatório
    assert novo["liquor_GAL3ST1"]["lider_scjd"]["beta_sulfatideo_por_alelo_de_risco"] == 0.21
    assert "+0,21 desvio-padrão" in TEXTO


def test_numeros_de_direcao_no_texto(novo):
    esperado = {"liquor_STX6": ("lider_scjd", 4), "soro_STX6": ("lider_scjd", 4),
                "liquor_GAL3ST1": ("lider_scjd", 4), "soro_GAL3ST1": ("lider_scjd", 4),
                "liquor_PRNP": ("lider_scjd", 4), "soro_PRNP": ("lider_scjd", 4)}
    for chave, (qual, casas) in esperado.items():
        L = novo[chave][qual]
        b = f"+{_br(L['beta_proteina_por_alelo_de_risco'], casas)}" if L["beta_proteina_por_alelo_de_risco"] > 0 else _br(L["beta_proteina_por_alelo_de_risco"], casas).replace("-", "−")
        ic = [f"+{_br(x, casas)}" if x > 0 else _br(x, casas).replace("-", "−") for x in L["ic95"]]
        z = f"+{_br(L['z_proteina'], 2)}" if L["z_proteina"] > 0 else _br(L["z_proteina"], 2).replace("-", "−")
        assert f"{b} | {ic[0]} a {ic[1]} | {z} |" in TEXTO.replace("**", ""), chave
    # a manchete, com o p
    L = novo["liquor_STX6"]["lider_scjd"]
    assert L["p_proteina"] == 1.71e-07 and "p = 1,7×10⁻⁷" in TEXTO
    assert L["rsid"] == "rs11586493" and L["alelo_de_risco"] == "G"
    assert f"+0,121 desvio-padrão, IC 95% +{_br(L['ic95'][0], 3)} a +{_br(L['ic95'][1], 3)}, z +{_br(L['z_proteina'], 2)}" in TEXTO


def test_mde_e_poder_p6(novo):
    """O erro-padrão sai com precisão cheia de dados/pares_proteina.tsv.gz; no JSON ele vem arredondado."""
    nd, exatos = NormalDist(), {}
    for r in _tsv(A / "dados" / "pares_proteina.tsv.gz"):
        exatos[(r["conjunto"], int(r["pos37"]))] = float(r["se_prot"])
    for chave in TODOS:
        L = novo[chave]["lider_scjd"]
        se = exatos[(chave, L["pos37"])]
        assert se == pytest.approx(L["se_proteina"], abs=5.1e-5), chave
        assert L["mde_z4_dp"] == pytest.approx(4 * se, abs=5e-5), chave
        exato = {}
        for b, poder in L["poder_z4_pos_hoc"].items():
            exato[b] = nd.cdf(float(b) / se - 4) + nd.cdf(-float(b) / se - 4)
            assert poder == pytest.approx(exato[b], abs=5e-4), (chave, b)
        pc = [f"{int(100 * exato[b] + 0.5):d}%" for b in ("0.05", "0.1", "0.1214")]
        assert f"| {_br(L['se_proteina'], 4)} | {_br(L['mde_z4_dp'], 3)} | {pc[0]} | {pc[1]} | {pc[2]} |" in TEXTO.replace("**", ""), chave
    # o nulo do soro de GAL3ST1 é o que tem poder; o do líquor, não
    assert novo["soro_GAL3ST1"]["lider_scjd"]["poder_z4_pos_hoc"]["0.1214"] >= 0.98
    assert novo["liquor_GAL3ST1"]["lider_scjd"]["poder_z4_pos_hoc"]["0.1"] < 0.5
    assert novo["soro_viking_GAL3ST1"]["lider_scjd"]["poder_z4_pos_hoc"]["0.1214"] < 0.01


def test_candidatas_do_gal3st1_p5(novo):
    for chave in ("liquor_GAL3ST1", "soro_GAL3ST1", "plasma_aask_GAL3ST1", "soro_viking_GAL3ST1"):
        c = novo[chave]["candidatas"]
        assert set(c) == {"rs2267158", "rs2267161"}
        assert c["rs2267158"]["snp_pp_h4"] + c["rs2267161"]["snp_pp_h4"] <= 1.0001
    liq, soro = novo["liquor_GAL3ST1"]["candidatas"], novo["soro_GAL3ST1"]["candidatas"]
    assert f"rs2267158 {_br(liq['rs2267158']['snp_pp_h4'], 3)} contra rs2267161 {_br(liq['rs2267161']['snp_pp_h4'], 3)}" in TEXTO
    assert f"{_br(soro['rs2267158']['snp_pp_h4'], 3)} contra {_br(soro['rs2267161']['snp_pp_h4'], 3)} no soro" in TEXTO
    aask = novo["plasma_aask_GAL3ST1"]["candidatas"]                 # emenda 2: chegou na última tentativa
    assert f"**{_br(aask['rs2267158']['snp_pp_h4'], 3)} contra {_br(aask['rs2267161']['snp_pp_h4'], 3)}** no plasma afro-americano" in TEXTO
    assert novo["plasma_aask_GAL3ST1"]["n_publicado"] == 466


def test_sensibilidade_de_janela(novo):
    for chave in TODOS:
        s = novo[chave]["sensibilidade_janela"]
        assert set(s) == {"100kb", "50kb"}
        for j, val in s.items():
            assert val["n_pares"] < novo[chave]["n_pares"], (chave, j)
            assert abs(val["PP.H4"] - novo[chave]["pp"]["H4"]) < 0.01, (chave, j)
    assert all(v["PP.H4"] == novo["liquor_STX6"]["pp"]["H4"] for v in novo["liquor_STX6"]["sensibilidade_janela"].values())
    assert f"fica em {_br(novo['liquor_STX6']['pp']['H4'], 4)} nas três janelas" in TEXTO


def test_coloc_do_r_reproduz_a_implementacao_do_repositorio(novo):
    """coloc 5.2.3 contra pipeline/lib/coloc_abf.py, nos mesmos pares."""
    linhas = {r["conjunto"]: r for r in _tsv(A / "resultados" / "coloc_R.tsv")}
    assert set(linhas) == set(TODOS)
    for chave, r in linhas.items():
        v = novo[chave]
        assert int(r["n_snps"]) == v["n_pares"], chave
        for i in range(5):
            assert float(r[f"PP.H{i}"]) == pytest.approx(v["pp"][f"H{i}"], abs=1.01e-4), (chave, i)
        assert float(r["PP.H4_p12_1e6"]) == pytest.approx(v["pp_H4_por_p12"]["1e-06"], abs=1.01e-4), chave


def test_coloc_susie_do_r(novo):
    linhas = {r["traco"]: r for r in _tsv(A / "resultados" / "coloc_susie_R.tsv")}
    assert set(linhas) == {"scjd", "liquor_STX6"}
    for t, r in linhas.items():
        assert r["hit_scjd"] == r["hit_prot"] == "180961245", t
        assert float(r["lambda"]) < 0.05, t                      # sumário e LD de referência batem
        assert float(r["PP.H4"]) == pytest.approx(novo["liquor_STX6"]["pp"]["H4"], abs=1.01e-4), t
        assert float(r["PP.H4_p12_1e6"]) >= 0.8, t
        assert "pureza=0.98" in r["conjuntos"], t
    assert "n = 21 e 20, pureza 0,98" in TEXTO


def test_relatorio_nao_promete_mais_do_que_mostra():
    baixo = TEXTO.lower()
    for proibido in ("tratamento", "terapia", "diagnóstic", "paciente", "mediador", "mediada"):
        assert proibido not in baixo, proibido
    assert baixo.count("mediação") == baixo.count("colocalização não é mediação") == 2
    assert "nada aqui vira causalidade nem clínica" in baixo
    assert "o aptâmero não acompanha esta proteína em fluido" in baixo
    assert "sobreposição de amostras não conferida" in baixo
    assert "não verificado" in baixo and "38996988" in TEXTO       # Jiang 2024 não pôde ser lido
    assert "rótulo: **extensão**" in TEXTO.lower()


def test_secao_3_7_do_artigo_do_sulfatideo(novo):
    """Os números que a seção 3.7 cita saem deste braço, não de memória."""
    artigo = " ".join((RAIZ / "preprint" / "sulfatideo" / "manuscript.md").read_text(encoding="utf-8").split())
    liq, soro, stx = novo["liquor_GAL3ST1"], novo["soro_GAL3ST1"], novo["liquor_STX6"]
    assert f"largest |z| in the window {liq['sinal_cis']['max_abs_z_proteina']:.2f} in CSF and {soro['sinal_cis']['max_abs_z_proteina']:.2f} in" in artigo
    assert f"PP.H4 is {liq['pp']['H4']:.3f} and {soro['pp']['H4']:.3f} with the posterior mass on PP.H1 ({liq['pp']['H1']:.2f} and {soro['pp']['H1']:.2f})" in artigo
    L, S = liq["lider_scjd"], soro["lider_scjd"]
    assert f"{L['beta_proteina_por_alelo_de_risco']:.3f} SD (95% CI {L['ic95'][0]:.3f} to +{L['ic95'][1]:.3f}) in CSF".replace("-", "−") in artigo
    assert f"{S['beta_proteina_por_alelo_de_risco']:.3f} ({S['ic95'][0]:.3f} to +{S['ic95'][1]:.3f}) in serum".replace("-", "−") in artigo
    pod = S["poder_z4_pos_hoc"]
    assert f"an effect of 0.10 SD with probability {pod['0.1']:.2f} and one of 0.12 SD with {pod['0.1214']:.2f}" in artigo
    T = stx["lider_scjd"]
    assert f"more syntaxin-6 (+{T['beta_proteina_por_alelo_de_risco']:.3f} SD, 95% CI +{T['ic95'][0]:.3f} to" in artigo
    assert f"+{T['ic95'][1]:.3f}, z +{T['z_proteina']:.2f}, p = 1.7 × 10⁻⁷)" in artigo
    assert f"(PP.H4 {stx['pp']['H4']:.3f}, {stx['pp_H4_por_p12']['1e-06']:.3f} at p12 = 10⁻⁶" in artigo
    # o depósito de cérebro que o artigo cita ao lado continua sendo o versionado aqui
    dep = {(r["gene"], r["tipo"]): r for r in _tsv(RAIZ / "research" / "comparacao_kucukali_2025" / "dados" / "deposito_loci.tsv")}
    assert f"(PP.H4 {float(dep[('STX6', 'pQTL')]['PP.H4']):.4f} in ROSMAP dorsolateral" in artigo
    assert ("GAL3ST1", "pQTL") not in dep
    # e a frase antiga saiu de vez
    for frase in ("We did not test the protein layer", "so that test needs a pre-registration of",
                  "it is still untested here"):
        assert frase not in artigo, frase
