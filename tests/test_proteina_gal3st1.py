"""Protege research/proteina_gal3st1/: a camada de proteína dos três loci de risco da sCJD.

Refaz as oito colocalizações a partir dos recortes versionados, confere cada uma contra o `coloc`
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

import numpy as np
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
    for arq in sorted((A / "dados").iterdir()):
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


def test_builds_conferidos_em_quatro_ancoras_por_janela(novo):
    """O plano pede pelo menos três âncoras por janela; a primeira rodada usou duas (emenda 5)."""
    for chave in TODOS:
        ancoras = novo[chave]["ancoras_de_build_conferidas"]
        assert len(ancoras) == 4 >= 3, chave
        for rs, (p37, p38) in ancoras.items():
            assert (p37, p38) == AN.ANCORAS[novo[chave]["locus"]][rs], (chave, rs)
    # Os deslocamentos que o relatório cita são os do líder de cada janela
    for locus, d in (("gal3st1", -395_987), ("stx6", 30_864), ("prnp", 19_354)):
        lider = AN.ANCORAS[locus][{"gal3st1": "rs2267158", "stx6": "rs11586493",
                                   "prnp": "rs2093390"}[locus]]
        assert lider[1] - lider[0] == d, locus
    assert "chr22 (GAL3ST1) −395.987, chr1 (STX6) +30.864, chr20 (PRNP) +19.354" in TEXTO


def test_coordenadas_vem_da_cadeia_oficial(novo):
    """Emendas 5 e 7: o deslocamento muda dentro da janela, então a posição sai dos blocos do Ensembl.

    O que isto protege: se alguém voltar a parear pelo `pos37` gravado no recorte, os nulos perdem ~20%
    das variantes em silêncio. Na janela do STX6, a do resultado positivo, um bloco só cobre tudo."""
    blocos = _tsv(A / "dados" / "liftover_b38_b37.tsv")
    for locus, ancoras in AN.ANCORAS.items():
        usados = set()
        for rs, (p37, p38) in ancoras.items():
            d = [int(b["desloc_b37_menos_b38"]) for b in blocos
                 if b["chr"] == AN.CROMOSSOMO[locus] and int(b["ini_b38"]) <= p38 <= int(b["fim_b38"])]
            assert d == [p37 - p38], (locus, rs)
            usados.add(d[0])
        assert (len(usados) == 1) == (locus == "stx6"), locus
    for chave in TODOS:
        v, dados = novo[chave], AN.le_proteina(novo[chave]["locus"], dict((a[0], a[3]) for a in AN.ARQUIVOS)[chave])[0]
        assert "sem_bloco" not in v["variantes_por_desvio_corrigido"], chave
        if v["locus"] == "stx6":
            assert set(v["variantes_por_desvio_corrigido"]) == {"0"}, chave
        por_pos = {int(d["pos37"]) for d in dados}
        assert sum(v["descartes"]["pares_por_desvio_corrigido"].values()) == v["n_pares"], chave
        assert v["lider_scjd"]["pos37"] in por_pos, chave
    # uma âncora fora do lugar tem de parar a análise, não passar calada
    ruim = [dict(d) for d in AN.le_proteina("stx6", "liquor_STX6_GCST90421275.tsv")[0]]
    next(d for d in ruim if d["rsid"] == "rs11586493")["pos37"] = "1"
    with pytest.raises(SystemExit):
        AN.confere_build("stx6", ruim)


def test_tabela_de_resultados_do_relatorio(novo):
    limpo = TEXTO.replace("**", "")
    for chave in TODOS:
        v = novo[chave]
        linha = (f"| {v['n_publicado']:,} | {v['n_pares']:,} |".replace(",", ".")
                 + f" {_br(v['sinal_cis']['max_abs_z_na_janela_inteira'], 2)} | {_br(v['pp']['H1'], 3)} |"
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
    # a regra fala da janela inteira, não só dos pares: as duas medidas têm de dar o mesmo veredito
    for chave in FLUIDOS:
        sc = novo[chave]["sinal_cis"]
        assert sc["passa_z4"] == (max(sc["max_abs_z_proteina"], sc["max_abs_z_na_janela_inteira"]) >= 4)
        assert (chave == "liquor_STX6") == sc["passa_z4"], chave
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
    assert (f"largest |z| in the window {liq['sinal_cis']['max_abs_z_na_janela_inteira']:.2f} in CSF"
            f" and {soro['sinal_cis']['max_abs_z_na_janela_inteira']:.2f} in") in artigo
    assert f"PP.H4 is {liq['pp']['H4']:.3f} and {soro['pp']['H4']:.3f} with the posterior mass on PP.H1 ({liq['pp']['H1']:.2f} and {soro['pp']['H1']:.2f})" in artigo
    L, S = liq["lider_scjd"], soro["lider_scjd"]
    assert f"{L['beta_proteina_por_alelo_de_risco']:.3f} SD (95% CI {L['ic95'][0]:.3f} to +{L['ic95'][1]:.3f}) in CSF".replace("-", "−") in artigo
    assert f"{S['beta_proteina_por_alelo_de_risco']:.3f} ({S['ic95'][0]:.3f} to +{S['ic95'][1]:.3f}) in serum".replace("-", "−") in artigo
    pod, pgw = S["poder_z4_pos_hoc"], S["poder_z_genomico_pos_hoc"]
    assert (f"reached |z| ≥ 4 for an effect of 0.10 SD with probability {pod['0.1']:.2f} and for one of"
            f" 0.12 SD with {pod['0.1214']:.2f} ({pgw['0.1']:.2f} and {pgw['0.1214']:.2f} at"
            " genome-wide significance)") in artigo
    assert f"reaching |z| ≥ 4 for an effect of 0.12 SD" in artigo      # resumo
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
    # o artigo tem de carregar a ressalva mais forte: o sinal está abaixo do limiar que a fonte usa
    assert "below the threshold its own source study used to call a cis-pQTL" in artigo
    assert "p < 5 × 10⁻⁸ within 1 Mb of the transcription start site" in artigo
    assert "limited seven ways" in artigo
    assert "syntaxin-6, a trans-Golgi-network SNARE, is intracellular in the same way" in artigo


def test_prior_nos_nulos_no_relatorio(novo):
    """Correção de dezembro, item 1: o relatório dizia que o prior não mexia em nenhum nulo.

    Mexe: no soro de STX6 o PP.H4 é 0,248 no prior padrão. O texto agora dá os valores, e o que
    vale para todos os nulos é o limiar, não a imobilidade."""
    nulos = [c for c in TODOS if c != "liquor_STX6"]
    for chave in nulos:
        for p12, pp in novo[chave]["pp_H4_por_p12"].items():
            assert pp < 0.8, (chave, p12)            # nenhum nulo chega ao limiar em prior nenhum
    maior = max(novo[c]["pp"]["H4"] for c in nulos)
    assert maior == novo["soro_STX6"]["pp"]["H4"] > 0.06      # a frase antiga seria falsa aqui
    s = novo["soro_STX6"]["pp_H4_por_p12"]
    assert (f"no soro de STX6 o PP.H4 cai de **{_br(s['1e-05'], 3)}** para {_br(s['5e-06'], 3)} e"
            f" {_br(s['1e-06'], 3)}") in TEXTO
    a = novo["plasma_aask_GAL3ST1"]["pp_H4_por_p12"]
    assert f"de {_br(a['1e-05'], 3)} para {_br(a['5e-06'], 3)} e {_br(a['1e-06'], 3)}" in TEXTO
    assert "Nos nulos, mexer no prior não muda nada" not in TEXTO
    # e a correção está registrada, como manda o CLAUDE.md
    cor = (RAIZ / "CORRECOES.md").read_text(encoding="utf-8")
    assert "PP.H4 ≤ 0,06 em todos" in cor and "test_prior_nos_nulos_no_relatorio" in cor


def test_associacoes_curadas_no_relatorio():
    """O texto cita o catálogo pelo arquivo gravado, e não usa hotspots do SomaScan como controle."""
    linhas = _tsv(A / "dados" / "associacoes_catalogo.tsv")
    assert {r["chave"] for r in linhas} == set(TODOS)
    achadas = {(r["acesso"], r["variante"]): r for r in linhas if r["variante"]}
    assert {k: (r["p"], int(r["n_associacoes_da_variante_no_catalogo"])) for k, r in achadas.items()} == {
        ("GCST90090264", "rs704-G"): ("1e-25", 2110), ("GCST90090264", "rs528298-A"): ("3e-14", 104),
        ("GCST90086509", "rs74480769-G"): ("3e-12", 168)}
    for trecho in ("rs528298-A em CFH (p = 3×10⁻¹⁴)", "rs704-G em SARM1/VTN (p = 1×10⁻²⁵)",
                   "rs74480769-G em C7 (p = 3×10⁻¹²)", "GCST90090264", "GCST90086509",
                   "rs704 aparece em 2.110 associações, rs528298 em 104 e rs74480769 em 168",
                   "Dois dos oito estudos têm associação curada", "**595 proteínas**",
                   "**Não provam, e retiro isso**"):
        assert trecho in TEXTO, trecho
    assert "evidência direta de que o aptâmero" not in TEXTO
    cor = " ".join((RAIZ / "CORRECOES.md").read_text(encoding="utf-8").split())
    assert "/gwas/rest/api/v2/studies/<ACC>/associations" in cor and "HTTP 404" in cor
    assert "test_associacoes_curadas_no_relatorio" in cor


def test_poder_declara_o_limiar_e_a_variante(novo):
    """O poder de 99% é a |z| >= 4 e na variante líder. O relatório tem de dizer as duas coisas."""
    s = novo["soro_GAL3ST1"]
    L, M = s["lider_scjd"], s["poder_na_variante_mediana_da_janela"]
    assert L["poder_z4_pos_hoc"]["0.1214"] > L["poder_z_genomico_pos_hoc"]["0.1214"]
    assert L["se_proteina"] < M["se_mediano"]        # o líder é mais bem medido que a mediana
    assert (f"um efeito de 0,1214 chegaria a 5×10⁻⁸ com {round(L['poder_z_genomico_pos_hoc']['0.1214'] * 100)}%"
            f" de probabilidade, e um de 0,10 com {round(L['poder_z_genomico_pos_hoc']['0.1'] * 100)}%") in TEXTO
    assert (f"o erro-padrão dela é {_br(L['se_proteina'], 4)} contra {_br(M['se_mediano'], 4)} na mediana"
            f" das {format(M['n_variantes'], ',').replace(',', '.')} variantes") in TEXTO
    assert f"cai para {round(M['poder_z4']['0.1214'] * 100)}%" in TEXTO
    assert "poder não é exclusão" in TEXTO and "o limiar frouxo deste braço" in TEXTO
    # e o limiar do estudo-fonte, que é a ressalva mais forte
    assert "We defined cis-pQTL as all variant-aptamer associations with raw P<5×10⁻⁸" in TEXTO
    assert "**isto não conta como pQTL cis em Western 2024**" in TEXTO


def test_susie_declara_o_alcance_do_painel_de_ld(novo):
    """A conferência por susie só vê as variantes com LD versionada: o relatório não pode omitir isso."""
    pos = []
    with gzip.open(RAIZ / "pipeline" / "data" / "ld_1000g_eur_stx6.tsv.gz", "rt") as f:
        for ln in f:
            if not ln.startswith("#") and not ln.startswith("pos_b37"):
                pos.append(int(ln.split("\t", 1)[0]))
    largura = round((max(pos) - min(pos)) / 1000)
    assert f"{len(pos)} variantes em {largura} kb" in TEXTO
    r = _tsv(A / "resultados" / "coloc_susie_R.tsv")[0]
    com_ld, pares = int(r["n_variantes_com_ld"]), novo["liquor_STX6"]["n_pares"]
    assert f"**{com_ld} dos {pares} pares** ({round(100 * com_ld / pares)}%)" in TEXTO
    assert f"O ABF nessas mesmas {com_ld} dá PP.H4 {r['ABF.PP.H4'].replace('.', ',')}, e {r['ABF.PP.H4_p12_1e6'].replace('.', ',')}" in TEXTO


def test_regiao_cis_da_fonte():
    """A ressalva mais forte: na região cis de Western 2024 (±1 Mb do TSS) nada chega a 5e-8."""
    larga = _tsv(A / "dados" / "liquor_STX6_cis_1Mb.tsv.gz")
    TSS = 181_023_121                                   # Ensembl GRCh38, STX6 na fita reversa
    assert all(abs(int(r["pos38"]) - TSS) <= 1_000_000 for r in larga)
    assert min(int(r["pos38"]) for r in larga) < TSS - 990_000 < TSS + 990_000 < max(int(r["pos38"]) for r in larga)
    # este recorte não passou por md5; as linhas em comum com o que passou têm de ser idênticas
    chave = {(r["pos38"], r["ea"], r["oa"]): (r["beta"], r["se"], r["p"]) for r in larga}
    conferido = _tsv(A / "dados" / "liquor_STX6_GCST90421275.tsv")
    for r in conferido:
        assert chave[(r["pos38"], r["effect_allele"], r["other_allele"])] == (r["beta"], r["standard_error"], r["p_value"])
    menor = min(larga, key=lambda r: float(r["p"]))
    lider = next(r for r in larga if r["rsid"] == "rs11586493")
    assert menor["rsid"] == "rs534102361" and 5e-8 < float(menor["p"]) < float(lider["p"])
    assert f"{float(menor['p']):.1e}" == "1.4e-07" and f"{float(lider['p']):.1e}" == "1.8e-07"
    assert abs(int(menor["pos38"]) - int(lider["pos38"])) == 1_755 and "a 1,8 kb do líder" in TEXTO
    assert len(larga) == 5178 and "5.178 variantes a até 1 Mb do TSS do STX6 é 1,4×10⁻⁷" in TEXTO
    assert f"0,05/{len(conferido):,} variantes = 3,9×10⁻⁵".replace("1,280", "1.280") in TEXTO
    assert f"{0.05 / len(conferido):.1e}" == "3.9e-05"
    artigo = " ".join((RAIZ / "preprint" / "sulfatideo" / "manuscript.md").read_text(encoding="utf-8").split())
    assert "the smallest p among the 5,178 variants in that region of the same file is 1.4 × 10⁻⁷" in artigo
    assert "which is why it is absent" not in artigo and "é por isso que a sintaxina-6" not in TEXTO


def test_nenhum_nulo_e_descrito_alem_da_tabela(novo):
    """Correção de dezembro, segunda leva: o texto dizia que nenhum dos quatro chegava perto de 4."""
    v = novo["soro_viking_GAL3ST1"]
    assert v["sinal_cis"]["max_abs_z_na_janela_inteira"] == 4.23 and v["sinal_cis"]["rsid_do_max"] == "rs73392169"
    assert "o de Shetland a **4,23**" in TEXTO and "Nenhum dos quatro chega perto" not in TEXTO
    linha = next(r for r in _tsv(A / "dados" / "soro_viking_GAL3ST1_GCST90444010.tsv") if r["rsid"] == "rs73392169")
    n = v["poder_na_variante_mediana_da_janela"]["n_variantes"]
    assert float(linha["p_value"]) == 3.32e-05 > 0.05 / n and n == 2164 and f"{0.05 / n:.1e}" == "2.3e-05"
    assert "O p do próprio arquivo é 3,3×10⁻⁵" in TEXTO and "2.164 variantes da janela (2,3×10⁻⁵)" in TEXTO
    P = v["lider_proteina"]
    assert round(abs(P["pos37"] - AN.LIDER["gal3st1"]) / 1000) == 69 and "a 69 kb do líder" in TEXTO
    assert P["z_scjd"] == -0.32 and "z da sCJD −0,32" in TEXTO
    for c in TODOS[:2] + TODOS[6:]:
        assert novo[c]["sinal_cis"]["p_do_max"] > 5e-8, c
    assert novo["plasma_aask_GAL3ST1"]["sinal_cis"]["max_abs_z_na_janela_inteira"] == 3.20
    pequenos = [c for c in TODOS if c not in ("liquor_STX6", "soro_STX6", "plasma_aask_GAL3ST1")]
    assert len(pequenos) == 5 and "nos outros cinco fica abaixo de 0,06" in TEXTO
    assert all(max(novo[c]["pp_H4_por_p12"].values()) < 0.06 for c in pequenos)
    achado = (RAIZ / "FINDINGS.md").read_text(encoding="utf-8")
    liq, soro = (f"{novo[c]['pp']['H4']:.3f}" for c in ("liquor_GAL3ST1", "soro_GAL3ST1"))
    assert f"PP.H4 {liq} in CSF (n = 3,506) and {soro} in serum" in achado
    site = (RAIZ / "site" / "achados.json").read_text(encoding="utf-8")
    assert f"PP.H4 {liq} in spinal fluid and {soro} in blood" in site
    assert f"PP.H4 {liq} no líquor e {soro} no sangue".replace("0.0", "0,0") in site
    assert f"PP.H4 {liq} no líquor e {soro} no soro".replace("0.0", "0,0") in TEXTO
    assert "in any of four cohorts (largest" not in achado and "4.23 at a variant with no risk effect" in achado


def test_deriva_de_build_nos_numeros_do_texto(novo):
    """Quantos pares só existem com a coordenada corrigida: os números do texto saem do resumo."""
    frac = {}
    for chave in TODOS:
        dd = novo[chave]["descartes"]["pares_por_desvio_corrigido"]
        desl = sum(n for o, n in dd.items() if o != "0")
        frac[chave] = (desl, 100 * desl / novo[chave]["n_pares"])
    g = [frac[c] for c in TODOS if novo[c]["locus"] == "gal3st1"]
    p = [frac[c] for c in ("liquor_PRNP", "soro_PRNP")]
    assert all(frac[c][0] == 0 for c in TODOS if novo[c]["locus"] == "stx6")
    assert f"de {_br(min(x[1] for x in g), 1)}% a {_br(max(x[1] for x in g), 1)}% dos pares" in TEXTO
    assert f"({min(x[0] for x in g)} a {max(x[0] for x in g)} variantes)" in TEXTO
    assert f"{_br(p[0][1], 1)}% e {_br(p[1][1], 1)}% dos dois do PRNP ({p[0][0]} e {p[1][0]})" in TEXTO
    for c in ("liquor_GAL3ST1", "soro_GAL3ST1"):
        assert _br(novo[c]["pp"]["H4"], 4) in TEXTO, c
    emendas = (A / "EMENDAS.md").read_text(encoding="utf-8")
    for c in TODOS:                                     # tabela da emenda 7: certos = usados - errados + perdidos
        n = f"{novo[c]['n_pares']:,}".replace(",", ".")
        linha = next(l for l in emendas.splitlines() if l.startswith("|") and f"| {n} |" in l)
        certos, tol, perd, err = (int(x.replace(".", "")) for x in linha.split("|")[2:6])
        assert certos == tol - err + perd, c


# ---------------------------------------------------------------- segunda revisão independente (emenda 8)
def _corrido(*partes):
    return " ".join(RAIZ.joinpath(*partes).read_text(encoding="utf-8").split())


def _site(slug):
    return next(a for a in json.loads((RAIZ / "site" / "achados.json").read_text(encoding="utf-8"))["achados"] if a["slug"] == slug)


def _sinal(x, casas):
    return ("+" if x > 0 else "−") + _br(abs(x), casas)


def test_p4_completo_e_sdy(novo):
    """O plano pede a líder conjunta de cada par e as duas candidatas do GAL3ST1, com Holm por gene."""
    limpo, familias = TEXTO.replace("**", ""), {"stx6": {}, "gal3st1": {}, "prnp": {}}
    for chave in TODOS:
        v = novo[chave]
        linhas = {L["rsid"]: L for L in (v["lider_scjd"], v["top_conjunto"], *v.get("candidatas", {}).values())}
        for rs, L in linhas.items():
            assert L["z_scjd"] < 0, (chave, rs)                 # alelo de efeito do arquivo = protetor
            linha = (f"{_sinal(L['beta_proteina_por_alelo_de_risco'], 4)} | {_sinal(L['ic95'][0], 4)} a"
                     f" {_sinal(L['ic95'][1], 4)} | {_sinal(L['z_proteina'], 2)} |")
            assert linha in limpo, (chave, rs, linha)
            familias[v["locus"]][(chave, rs)] = L["p_proteina"]
        assert (v["top_conjunto"]["rsid"] == v["lider_scjd"]["rsid"]) == (chave != "soro_STX6"), chave
    assert novo["soro_STX6"]["top_conjunto"]["rsid"] == "rs1044595"
    assert {g: len(f) for g, f in familias.items()} == {"stx6": 3, "gal3st1": 8, "prnp": 2}
    for gene, f in familias.items():
        passa = []
        for i, p in enumerate(sorted(f.values())):
            if p >= 0.05 / (len(f) - i):
                break
            passa.append(p)
        assert len(passa) == (3 if gene == "stx6" else 0), gene
    sd = {c: novo[c]["sdY_estimado"] for c in TODOS}
    assert (f"sai entre {_br(min(sd.values()), 3)} e {_br(max(sd.values()), 3)} nos oito arquivos"
            f" ({_br(sd['liquor_STX6'], 3)} no líquor de STX6 e {_br(sd['liquor_GAL3ST1'], 3)} no do GAL3ST1)") in TEXTO


def test_sensibilidade_ao_prior_de_efeito(novo):
    """O artigo usa W = 0,2² nos traços quantitativos; este plano fixou 0,15². Os dois têm de estar ditos."""
    w = {c: novo[c]["pp_H4_com_W_quantitativo_0_2"] for c in TODOS}
    liq, soro, stx = w["liquor_GAL3ST1"], w["soro_GAL3ST1"], w["liquor_STX6"]
    assert f"{_br(stx, 4)} no líquor de STX6, {_br(liq, 4)} e {_br(soro, 4)} no GAL3ST1" in TEXTO
    assert all(x < 0.21 for c, x in w.items() if c != "liquor_STX6") and "abaixo de 0,21 nos outros" in TEXTO
    artigo = _corrido("preprint", "sulfatideo", "manuscript.md")
    assert "fixed 0.15² for the protein traits instead" in artigo
    assert f"PP.H4 is {liq:.3f} and {soro:.3f} at *GAL3ST1* (cerebrospinal fluid and serum) and {stx:.3f} at *STX6*" in artigo


def test_outros_gwas_da_proteina(novo):
    """Os quatro arquivos são os do GWAS Catalog, não todos os que existem: faltavam deCODE e Fenland."""
    linhas = _tsv(A / "dados" / "decode_pqtl_st2.tsv")
    assert {(r["gene"], r["aptamero"]) for r in linhas} == {("GAL3ST1", "8696_15"), ("STX6", "10945_11"), ("PRNP", "6545_58")}
    assert {r["cis_trans"] for r in linhas} == {"trans"}
    dec, por_gene = novo["_decode"], novo["_decode"]["linhas_por_gene"]
    assert dec["cis_nos_tres_genes"] == 0 and sum(por_gene.values()) == len(linhas) == 21
    assert f"há 21 ({por_gene['GAL3ST1']} do GAL3ST1, {por_gene['STX6']} do STX6, {por_gene['PRNP']} do PRNP), **todas em trans**" in TEXTO
    assert f"um efeito cis de {_br(dec['GAL3ST1_no_lider']['efeito_com_80pc_de_poder'], 3)} desvio-padrão" in TEXTO
    assert 1.0 < dec["razao_mediana_do_ep"] < 1.25               # os betas da tabela estão mesmo em desvios-padrão
    artigo, busca = _corrido("preprint", "sulfatideo", "manuscript.md"), _corrido("research", "proteina_gal3st1", "BUSCA.md")
    assert f"lists {por_gene['GAL3ST1']} for this protein, all in trans" in artigo
    assert f"lists {por_gene['GAL3ST1']} for this aptamer, all in trans" in _corrido("FINDINGS.md")
    for syn in ("syn53002885", "syn53018665", "syn53012598", "syn51471422"):
        assert syn in busca, syn
    todos = {n: _corrido(*n.split("/")) for n in ("preprint/sulfatideo/manuscript.md", "FINDINGS.md", "site/achados.json", "OPEN_QUESTIONS.md")}
    for nome, texto in todos.items():
        assert not any(f in texto for f in ("ll four public", "every public *GAL3ST1*", "todo GWAS público dessa", "s quatro estudos públicos",
                                            "these are the public tests there are")), nome
        assert nome == "site/achados.json" or ("deCODE" in texto and "Fenland" in texto), nome


def test_composicao_da_amostra_de_liquor():
    """Western 2024, resultados: 1.243 controles, 1.021 com Alzheimer, 1.242 com outras. Não é gente saudável."""
    assert 1243 + 1021 + 1242 == 3506 and 1021 + 1242 == 2263 and round(100 * 2263 / 3506) == 65
    assert "1.243 controles cognitivamente normais, 1.021 casos de Alzheimer de início tardio e 1.242 pessoas" in TEXTO
    assert "65% têm alguma doença do cérebro" in TEXTO
    lider = next(r for r in _tsv(A / "dados" / "liquor_STX6_GCST90421275.tsv") if r["rsid"] == "rs11586493")
    assert f"n = {int(lider['n']):,}".replace(",", ".") in TEXTO
    assert "1,243 cognitively normal controls and 2,263 people" in _corrido("FINDINGS.md")
    artigo = _corrido("preprint", "sulfatideo", "manuscript.md")
    assert "1,243 of them from cognitively normal controls and 2,263 from people" in artigo and "are 65% people with Alzheimer's" in artigo
    s = _site("stx6-csf-protein")
    assert "1,243 with normal cognition" in s["en"]["plain"] and "1.243 com cognição normal" in s["pt"]["plain"]
    for nome in ("FINDINGS.md", "OPEN_QUESTIONS.md", "site/achados.json"):
        assert "people without prion disease" not in _corrido(nome) and "pessoas sem doença priônica" not in _corrido(nome), nome


def test_ordem_do_plano_e_regra_emendada():
    """O plano só ficou público com os resultados, e a regra de exclusão da janela não foi seguida."""
    assert "se a conferência falhar, a janela sai da análise" in _corrido("research", "proteina_gal3st1", "PRE_REGISTRO.md")
    emendas = _corrido("research", "proteina_gal3st1", "EMENDAS.md")
    assert "**regra emendada**" in emendas and "16:24:31" in emendas and "18:31:35" in emendas
    assert "**Pela letra do plano, a primária nem teria resposta:**" in TEXTO and "publicado só junto com os resultados" in TEXTO
    artigo = _corrido("preprint", "sulfatideo", "manuscript.md")
    assert "published in public commits before" not in artigo and "under a pre-registration of its own" not in artigo
    assert "**The third was not.**" in artigo and "in the same push as the results" in artigo
    assert "By the letter both windows would be out and the primary question would have no answer" in artigo
    confirmado = artigo.split("**Pre-specified and confirmed as written:**")[1].split("- **")[0]
    assert "only the *STX6* window" in confirmado and "P1" not in confirmado and "P2" not in confirmado
    assert "reported under an amended rule" in _corrido("FINDINGS.md")


def test_resumo_do_artigo_e_site_dizem_a_direcao(novo):
    """Número, sinal e palavra de direção juntos: trocar "more" por "less", ou o sinal, tem de derrubar isto."""
    L, v = novo["liquor_STX6"]["lider_scjd"], novo["liquor_STX6"]
    b, (lo, hi), z = L["beta_proteina_por_alelo_de_risco"], L["ic95"], L["z_proteina"]
    assert b > 0 and lo > 0
    resumo = _corrido("preprint", "sulfatideo", "manuscript.md").split("## Abstract")[1].split("## 1.")[0]
    assert (f"the sCJD risk allele goes with more syntaxin-6 in the same cerebrospinal fluid (+{b:.3f} SD, z +{z:.2f},"
            f" p = 1.7 × 10⁻⁷) and the two signals colocalize (PP.H4 {v['pp']['H4']:.3f})") in resumo
    assert "is indeterminate" in resumo and "is flat" not in resumo and "does not reach the 5 × 10⁻⁸ its source study required" in resumo
    g = [novo[c]["pp"]["H4"] for c in ("liquor_GAL3ST1", "soro_GAL3ST1")]
    assert f"cerebrospinal fluid or serum (PP.H4 {g[0]:.3f} and {g[1]:.3f})" in resumo
    s, h, h6 = _site("stx6-csf-protein"), v["pp"]["H4"], v["pp_H4_por_p12"]["1e-06"]
    assert s["en"]["number"] == f"+{b:.3f} standard deviations per risk allele (95% CI +{lo:.3f} to +{hi:.3f}); PP.H4 {h:.3f} ({h6:.3f} at p12 = 10⁻⁶)"
    assert s["pt"]["number"] == f"+{_br(b, 3)} desvio-padrão por alelo de risco (IC 95% +{_br(lo, 3)} a +{_br(hi, 3)}); PP.H4 {_br(h, 3)} ({_br(h6, 3)} com p12 = 10⁻⁶)"
    assert "goes with more syntaxin-6" in s["en"]["title"] and "have slightly more of it" in s["en"]["plain"]
    assert "anda com mais sintaxina-6" in s["pt"]["title"] and "tem um pouco mais dela" in s["pt"]["plain"]
    q, G = _site("gal3st1-protein"), novo["liquor_GAL3ST1"]["lider_scjd"]
    e, (a, c) = G["beta_proteina_por_alelo_de_risco"], G["ic95"]
    assert e < 0 and q["en"]["number"].endswith(f"−{-e:.3f} standard deviations (95% CI −{-a:.3f} to +{c:.3f})")
    assert q["pt"]["number"].endswith(f"−{_br(-e, 3)} desvio-padrão (IC 95% −{_br(-a, 3)} a +{_br(c, 3)})")


def test_bloco_de_ld_do_lider_do_stx6():
    """PP.H4 não aponta a variante: quantas outras estão a r² >= 0,95 do líder no painel versionado."""
    pos, dos = [], []
    with gzip.open(RAIZ / "pipeline" / "data" / "ld_1000g_eur_stx6.tsv.gz", "rt") as f:
        linhas = [ln.rstrip("\n").split("\t") for ln in f if not ln.startswith("#")]
    cab = linhas[0]
    for r in linhas[1:]:
        pos.append(int(r[cab.index("pos_b37")]))
        dos.append([int(x) for x in r[cab.index("dosagens")]])
    r2 = np.corrcoef(np.array(dos, float))[pos.index(180_961_245)] ** 2
    outras = int((r2 >= 0.95).sum()) - 1
    assert f"{outras} outras variantes têm r² ≥ 0,95 com o líder do STX6" in TEXTO
    assert f"{outras} others are at r² ≥ 0.95" in _corrido("preprint", "sulfatideo", "manuscript.md")
    assert f"{outras} other variants are at r² ≥ 0.95 with it" in _corrido("FINDINGS.md")
