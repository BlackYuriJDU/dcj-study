"""Censo PR 1 — GSE124571: recalcula o primário a partir dos arquivos versionados,
confere o texto do relatório, o sha256 do plano e o da assinatura congelada.

A análise usa só numpy e a biblioteca padrão (RELATORIO.md, Desvios, item 3); o último
teste confere esses números contra scipy/statsmodels (versões de requirements.txt).
"""
import gzip
import hashlib
import importlib.util
import io
import json
import re
import tarfile
from pathlib import Path

import numpy as np
import pytest

RAIZ = Path(__file__).resolve().parents[1]
CENSO = RAIZ / "research" / "censo"
BASE = CENSO / "GSE124571"


def _carrega(nome):
    """Carrega um script do dataset pelo caminho (não é pacote instalado)."""
    spec = importlib.util.spec_from_file_location(f"censo_gse124571_{nome}", BASE / "scripts" / f"{nome}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


analise = _carrega("analise")   # analise.py põe scripts/ no sys.path e importa estat
estat = analise.estat

SHA_PLANO = "321f8b5676da5ebfd3e48f73e447a222041d89d512b2366ac68d5502cb195263"
SHA_ASSINATURA = "bb76a1918c78a80ecf5d9c7b7c19ffdec6cbc0841a426aae3e6d718fb5105104"


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def fmt(v, nd):
    return f"{v:.{nd}f}".replace(".", ",").replace("-", "−")


@pytest.fixture(scope="module")
def recalculo():
    out, passam, assin = analise.analisa()
    return out, passam, assin


@pytest.fixture(scope="module")
def relatorio():
    return (BASE / "RELATORIO.md").read_text(encoding="utf-8")


# ---------- plano e dados ----------
def test_plano_sha256_confere_com_plano_md():
    assert sha(CENSO / "planos" / "GSE124571.md") == SHA_PLANO
    assert SHA_PLANO in (CENSO / "PLANO.md").read_text(encoding="utf-8")


def test_dados_versionados_conferem_com_manifesto():
    linhas = (BASE / "dados" / "MANIFESTO.tsv").read_text(encoding="utf-8").splitlines()
    cab = linhas[0].split("\t")
    conferidos = 0
    for ln in linhas[1:]:
        r = dict(zip(cab, ln.split("\t")))
        p = BASE / "dados" / r["arquivo"]
        if r["versionado"] == "sim":
            assert p.stat().st_size == int(r["bytes"]) <= 10 * 1024 * 1024
            assert sha(p) == r["sha256"], r["arquivo"]
            conferidos += 1
        else:
            assert not p.exists(), f"{r['arquivo']} não deveria estar versionado"
    assert conferidos == 6


# ---------- estatística própria contra referências tabeladas ----------
def test_estat_contra_referencias():
    assert estat.t_ppf(0.975, 18) == pytest.approx(2.100922, abs=1e-6)
    assert estat.t_ppf(0.975, 9) == pytest.approx(2.262157, abs=1e-6)
    assert estat.t_p_bilateral(2.100922, 18) == pytest.approx(0.05, abs=1e-6)
    assert estat.mde_t_ind(10, 10) == pytest.approx(1.3249, abs=5e-4)   # TTestIndPower
    assert list(estat.bh([0.01, 0.04, 0.03])) == pytest.approx([0.03, 0.04, 0.04])


# ---------- primário ----------
def test_primario_recalculado_a_partir_da_matriz(recalculo):
    out, _, _ = recalculo
    pr = out["primario"]
    assert out["n_sCJD"] == 10 and out["n_controle"] == 10
    assert pr["sondas"] == ["ILMN_1761721"]
    # recálculo independente do caminho de analise.py: lê a matriz direto
    with gzip.open(BASE / "dados" / "GSE124571_series_matrix.txt.gz", "rt", encoding="utf-8") as f:
        txt = f.read()
    titulos = re.search(r'^!Sample_title\t(.*)$', txt, re.M).group(1).replace('"', "").split("\t")
    linha = re.search(r'^"ILMN_1761721"\t(.*)$', txt, re.M).group(1).split("\t")
    v = dict(zip(titulos, np.log2([float(x) for x in linha])))
    cjd = [v[f"sCJD_{i}"] for i in range(1, 11)]
    ctl = [v[f"CTRL_{i}"] for i in range(1, 11)]
    w = estat.welch(cjd, ctl)
    assert w["diff"] == pytest.approx(pr["diff"], abs=1e-12)
    assert w["p"] == pytest.approx(pr["p"], abs=1e-12)
    assert pr["diff"] < 0 and pr["ic_sup"] < 0 and pr["reproduz"]
    salvo = json.loads((BASE / "resultados" / "resultados.json").read_text(encoding="utf-8"))
    for k in ("diff", "ic_inf", "ic_sup", "p", "mde_d", "mde_log2"):
        assert salvo["primario"][k] == pytest.approx(pr[k], abs=1e-10), k


def test_relatorio_traz_os_numeros_recalculados(recalculo, relatorio):
    out, _, _ = recalculo
    pr, fam, sens, qc = out["primario"], out["familia"], out["sensibilidades"], out["qc"]
    esperados = [
        f"Δ = {fmt(pr['diff'], 3)} log2 (fold change {fmt(pr['fold_change'], 3)})",
        f"IC 95% [{fmt(pr['ic_inf'], 3)}; {fmt(pr['ic_sup'], 3)}]",
        f"p = {fmt(pr['p'], 4)}",
        f"**{fmt(pr['mde_d'], 3)} DP** = {fmt(pr['mde_log2'], 3)} log2",
        f"d observado = {fmt(pr['d_observado'], 2)}",
        f"p = {fmt(pr['tost_p'], 3)}",
        f"q = {fmt(fam['VPS26A']['q_bh'], 3)}",
        f"q = {fmt(fam['VPS29']['q_bh'], 3)}",
        f"[{fmt(fam['VPS29']['ic_inf'], 3)}; {fmt(fam['VPS29']['ic_sup'], 3)}]",
        f"Δ = {fmt(sens['s1_replica_media_com_sCJD_2']['diff'], 3)}",
        f"p = {fmt(sens['s3_permutacao_exata']['p'], 4)}",
        f"= {fmt(qc['r_replica_vs_sCJD_2'], 4)}",
        f"{out['assinatura']['n_genes']} genes** ({out['assinatura']['n_up']} up, {out['assinatura']['n_down']} down)",
        f"{out['descritivo']['n_sondas_passam']} sondas passam, {out['descritivo']['n_genes_passam']} genes",
        SHA_PLANO,
        SHA_ASSINATURA,
    ]
    faltam = [e for e in esperados if e not in relatorio]
    assert not faltam, faltam
    assert "Ajuste por sexo e idade:** **não realizado" in relatorio
    assert out["sensibilidades"]["s3_permutacao_exata"]["n_rearranjos"] == 184756


def test_relatorio_sem_linguagem_proibida(relatorio):
    baixo = relatorio.lower()
    for termo in ("causa ", "causal ", "medeia", "mediado por", "diagnóstic", "tratamento", "nulo forte"):
        if termo == "causal " and "nada aqui é causal" in baixo:
            continue
        assert termo not in baixo, termo


def test_replica_fora_do_primario_e_qc(recalculo):
    out, _, _ = recalculo
    assert out["replica_excluida"] == "GSM3536990"
    assert out["qc"]["sCJD_2_e_o_mais_correlacionado"]
    assert out["qc"]["mapeamento_SAMPLE_n_para_GSM_confere"]


# ---------- assinatura congelada ----------
def test_assinatura_sha256_e_recalculo(recalculo):
    _, _, assin = recalculo
    a = BASE / "assinatura_trafego_vesicular.tsv"
    b = BASE / "resultados" / "assinatura_congelada.tsv"
    assert sha(a) == SHA_ASSINATURA
    assert sha(b) == SHA_ASSINATURA
    texto = "gene\tdirecao\ttermos_go\tdelta_log2\tq_min\n" + "".join(
        f"{g}\t{dr}\t{t}\t{d:.6f}\t{q:.6g}\n" for g, dr, t, d, q in assin)
    assert hashlib.sha256(texto.encode("utf-8")).hexdigest() == SHA_ASSINATURA
    linhas = a.read_text(encoding="utf-8").splitlines()[1:]
    assert len(linhas) == 111
    assert {ln.split("\t")[1] for ln in linhas} == {"up", "down"}


# ---------- atlas ----------
def test_atlas_por_amostra():
    raiz = (CENSO / "ATLAS_METADADOS.tsv").read_text(encoding="utf-8").splitlines()[0]
    linhas = (BASE / "ATLAS.tsv").read_text(encoding="utf-8").splitlines()
    assert linhas[0] == raiz
    cab = linhas[0].split("\t")
    rows = [dict(zip(cab, ln.split("\t"))) for ln in linhas[1:]]
    assert len(rows) == 21
    assert len({r["donor_id"] for r in rows}) == 20
    rep = [r for r in rows if r["replicate_of"] != "NA"]
    assert len(rep) == 1 and rep[0]["sample_id"] == "GSM3536990" and rep[0]["replicate_of"] == "GSM3536981"
    assert "primario=nao" in rep[0]["covariates"]
    assert sum(r["condition"] == "sCJD" for r in rows) == 11
    assert all(r["sha256"] == analise.SHA["GSE124571_series_matrix.txt.gz"] for r in rows)


# ---------- Trilho B ----------
def test_gse90977_especie_mus_musculus():
    soft = gzip.open(BASE / "dados" / "GSE90977_family.soft.gz", "rt", encoding="utf-8").read()
    org = re.findall(r"^!Sample_organism_ch1 = (.*)$", soft, re.M)
    assert len(org) == 16 and set(org) == {"Mus musculus"}
    assert "!Series_sample_taxid = 10090" in soft
    with tarfile.open(BASE / "dados" / "GSE90977_family.xml.tgz", "r:gz") as t:
        xml = "".join(io.TextIOWrapper(t.extractfile(m), encoding="utf-8").read()
                      for m in t.getmembers() if m.isfile())
    tax = re.findall(r'<Organism taxid="(\d+)">([^<]*)', xml)
    assert len(tax) == 17 and set(tax) == {("10090", "Mus musculus")}
    assert "sCJD" in re.search(r"^!Series_title = (.*)$", soft, re.M).group(1)


def test_achado_a2_correlacao_ctrl3_ctrl4():
    meta, gsm, _, val = analise.le_matriz()
    x = np.log2(val)
    r = np.corrcoef(x.T)
    i3, i4 = gsm.index("GSM3536972"), gsm.index("GSM3536973")
    ir, io_ = gsm.index("GSM3536990"), gsm.index("GSM3536981")
    assert r[i3, i4] > r[ir, io_]
    assert round(r[i3, i4], 5) == 0.99582 and round(r[ir, io_], 5) == 0.9955


# ---------- segunda rota: scipy / statsmodels (versões de requirements.txt) ----------
def test_estat_confere_com_scipy_e_statsmodels(recalculo):
    from scipy import stats
    from statsmodels.stats.multitest import multipletests
    from statsmodels.stats.power import TTestIndPower
    from statsmodels.stats.weightstats import ttost_ind

    out, _, _ = recalculo
    pr = out["primario"]
    meta, gsm, ids, val = analise.le_matriz()
    sym, _ = analise.le_anotacao()
    info = analise.amostras(meta, gsm)
    v, _ = analise.valores_gene("VPS35", ids, sym, np.log2(val))
    doad = [g for g in gsm if g != analise.REPLICA]
    c = v[[gsm.index(g) for g in doad if info[g]["condicao"] == "sCJD"]]
    k = v[[gsm.index(g) for g in doad if info[g]["condicao"] == "controle"]]
    r = stats.ttest_ind(c, k, equal_var=False)
    ci = r.confidence_interval()
    assert pr["p"] == pytest.approx(r.pvalue, abs=1e-12)
    assert (pr["ic_inf"], pr["ic_sup"]) == pytest.approx((ci.low, ci.high), abs=1e-12)
    assert pr["mde_d"] == pytest.approx(
        TTestIndPower().solve_power(effect_size=None, nobs1=10, ratio=1, alpha=0.05, power=0.8), abs=1e-6)
    sd = estat.sd_combinado(c, k)
    assert pr["tost_p"] == pytest.approx(ttost_ind(c, k, -0.5 * sd, 0.5 * sd, usevar="unequal")[0], abs=1e-12)
    fam = out["familia"]
    q = multipletests([fam["VPS26A"]["p"], fam["VPS29"]["p"]], method="fdr_bh")[1]
    assert [fam["VPS26A"]["q_bh"], fam["VPS29"]["q_bh"]] == pytest.approx(list(q), abs=1e-12)
    perm = stats.permutation_test((c, k), lambda a, b: np.mean(a) - np.mean(b),
                                  permutation_type="independent", n_resamples=10**6,
                                  alternative="two-sided").pvalue
    assert out["sensibilidades"]["s3_permutacao_exata"]["p"] == pytest.approx(perm, abs=1e-12)
