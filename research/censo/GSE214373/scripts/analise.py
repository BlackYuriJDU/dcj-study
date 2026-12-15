#!/usr/bin/env python3
"""Censo PR 2 — GSE214373: validação cruzada da assinatura congelada em GSE124571.

Uso: .venv/bin/python -I research/censo/GSE214373/scripts/analise.py
Lê só arquivos versionados; escreve resultados/. Regras: planos/GSE214373.md
(congelado) e MAPEAMENTO.md (fixado antes de qualquer escore).
Dependências: numpy, scipy, statsmodels (versões de requirements.txt).
"""
import csv
import gzip
import hashlib
import io
import itertools
import json
import math
import sys
import tarfile
from pathlib import Path

import numpy as np
from scipy import stats
from statsmodels.stats.multitest import multipletests
from statsmodels.stats.power import TTestIndPower
from statsmodels.stats.weightstats import ttost_ind

BASE = Path(__file__).resolve().parents[1]
CENSO = BASE.parent
DADOS = BASE / "dados"
RES = BASE / "resultados"

PLANO = CENSO / "planos" / "GSE214373.md"
ASSINATURA = CENSO / "GSE124571" / "resultados" / "assinatura_congelada.tsv"
ASSINATURA_PLANO = CENSO / "GSE124571" / "assinatura_trafego_vesicular.tsv"
SHA_PLANO = "c843ceeecba4d6f2a71663d57cb1509a9f026add6700185d22ae577eb5d5fd16"
SHA_ASSINATURA = "bb76a1918c78a80ecf5d9c7b7c19ffdec6cbc0841a426aae3e6d718fb5105104"

CONTAGENS = DADOS / "GSE214373_raw_counts.csv.gz"
NORMALIZADA = DADOS / "GSE214373_normalized_counts.csv.gz"
MATRIZ = DADOS / "GSE214373_series_matrix.txt.gz"
MINIML = DADOS / "GSE214373_family.xml.tgz"
GENE_INFO = DADOS / "Homo_sapiens.gene_info.gz"
MANIFESTO_214374 = DADOS / "GSE214374_sample_manifest.csv.gz"   # Emenda 1: só metadados

ALPHA = 0.05
PODER = 0.80
DELTA_EQ_DP = 0.8           # margem de equivalência do plano, em DP
TERMOS = ["endossomo", "lisossomo", "exossomo_extracelular"]
GENES_SEXO_Y = ["RPS4Y1", "DDX3Y", "UTY", "KDM5D", "EIF1AY", "USP9Y", "ZFY"]


def sha256(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def confere_hashes():
    """Para se o plano ou a assinatura não baterem (plano, seção Entrada)."""
    for p, esperado in ((PLANO, SHA_PLANO), (ASSINATURA, SHA_ASSINATURA), (ASSINATURA_PLANO, SHA_ASSINATURA)):
        obtido = sha256(p)
        if obtido != esperado:
            sys.exit(f"sha256 não confere: {p} ({obtido} != {esperado})")


# ---------------- leitura ----------------
def le_metadados():
    """Uma entrada por GSM, a partir da series matrix."""
    campos = {}
    carac = []
    with gzip.open(MATRIZ, "rt", encoding="utf-8") as fh:
        for linha in csv.reader(fh, delimiter="\t"):
            if not linha or not linha[0].startswith("!Sample_"):
                continue
            chave, vals = linha[0], linha[1:]
            if chave == "!Sample_characteristics_ch1":
                carac.append(vals)
            elif chave == "!Sample_relation":
                campos.setdefault(chave, []).append(vals)
            else:
                campos.setdefault(chave, vals)
    amostras = []
    for i, gsm in enumerate(campos["!Sample_geo_accession"]):
        d = {"gsm": gsm, "titulo": campos["!Sample_title"][i]}
        for bloco in carac:
            k, v = bloco[i].split(": ", 1)
            d[k.lower()] = v
        for bloco in campos.get("!Sample_relation", []):
            k, v = bloco[i].split(": ", 1)
            d[k.lower()] = v
        d["plataforma"] = campos["!Sample_platform_id"][i]
        d["instrumento"] = campos["!Sample_instrument_model"][i]
        d["coluna"] = d["titulo"].split("_")[0]
        amostras.append(d)
    return amostras


def le_desenho_serie():
    with gzip.open(MATRIZ, "rt", encoding="utf-8") as fh:
        return [l.split("\t", 1)[1].strip().strip('"') for l in fh if l.startswith("!Series_overall_design")]


def le_matriz(caminho):
    """IDs sem versão (somando repetidos), colunas e matriz amostras em colunas."""
    with gzip.open(caminho, "rt") as fh:
        r = csv.reader(fh)
        cab = next(r)[1:]
        acum = {}
        for linha in r:
            gid = linha[0].split(".")[0]
            v = np.array(linha[1:], dtype=float)
            acum[gid] = acum[gid] + v if gid in acum else v
    ids = list(acum)
    return ids, cab, np.vstack([acum[i] for i in ids])


def le_gene_info():
    simbolo, sinonimo, ensg = {}, {}, {}
    with gzip.open(GENE_INFO, "rt", encoding="utf-8") as fh:
        next(fh)
        for linha in fh:
            c = linha.rstrip("\n").split("\t")
            if c[0] != "9606":
                continue
            gid = c[1]
            simbolo.setdefault(c[2], set()).add(gid)
            if c[4] != "-":
                for s in c[4].split("|"):
                    sinonimo.setdefault(s, set()).add(gid)
            ensg[gid] = [x.split(":", 1)[1] for x in c[5].split("|") if x.startswith("Ensembl:ENSG")]
    return simbolo, sinonimo, ensg


def le_manifesto_214374():
    """Emenda 1: metadados por doador da subsérie irmã GSE214374 (idade, PMI, códon 129, cepa)."""
    with gzip.open(MANIFESTO_214374, "rt", encoding="utf-8-sig") as fh:
        return {r["Sample ID"]: r for r in csv.DictReader(fh)}


def pmi_horas(txt):
    """'10 d' -> 240; '50 h' -> 50; '<0.5 h' -> None (biópsia; não ocorre nesta série)."""
    v, u = txt.split()
    if v.startswith("<"):
        return None
    return float(v) * (24.0 if u == "d" else 1.0)


def le_assinatura():
    with open(ASSINATURA, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


# ---------------- mapeamento ----------------
def mapeia(genes, ids_matriz, gene_info):
    """Regra do MAPEAMENTO.md. Retorna {gene: {...}} com status e linhas da matriz."""
    simbolo, sinonimo, ensg = gene_info
    pos = {g: i for i, g in enumerate(ids_matriz)}
    out = {}
    for g in genes:
        via, gids = "simbolo", simbolo.get(g, set())
        if not gids:
            cand = sinonimo.get(g, set())
            via, gids = ("sinonimo_unico", cand) if len(cand) == 1 else ("nenhuma", set())
        ensgs = sorted({e for gid in gids for e in ensg.get(gid, [])})
        linhas = [pos[e] for e in ensgs if e in pos]
        out[g] = {"via": via, "geneid": ";".join(sorted(gids)) or "NA", "n_geneid": len(gids),
                  "ensg": ";".join(e for e in ensgs if e in pos) or "NA",
                  "linhas": linhas, "status": "presente" if linhas else "ausente"}
    return out


def expressao(contagens, mapa, genes, cols_ordem):
    """log2(CPM + 1) por gene da lista, colunas na ordem pedida."""
    lib = contagens.sum(axis=0)
    m = np.vstack([contagens[mapa[g]["linhas"]].sum(axis=0) for g in genes])
    m = m[:, cols_ordem]
    return np.log2(m / lib[cols_ordem] * 1e6 + 1.0), lib[cols_ordem]


def zscore(x):
    return (x - x.mean(axis=1, keepdims=True)) / x.std(axis=1, ddof=1, keepdims=True)


def escore(z, up, down, w=None):
    w = np.ones(z.shape[0]) if w is None else w
    s = np.zeros(z.shape[1])
    if up.any():
        s = s + (w[up, None] * z[up]).sum(axis=0) / w[up].sum()
    if down.any():
        s = s - (w[down, None] * z[down]).sum(axis=0) / w[down].sum()
    return s


# ---------------- estatística ----------------
def welch(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    r = stats.ttest_ind(x, y, equal_var=False)
    ic = r.confidence_interval(1 - ALPHA)
    return {"diff": float(x.mean() - y.mean()), "t": float(r.statistic), "gl": float(r.df),
            "p": float(r.pvalue), "ic_inf": float(ic.low), "ic_sup": float(ic.high)}


def sd_combinado(x, y):
    n1, n2 = len(x), len(y)
    return math.sqrt(((n1 - 1) * np.var(x, ddof=1) + (n2 - 1) * np.var(y, ddof=1)) / (n1 + n2 - 2))


def permutacao_exata(x, y):
    z = np.concatenate([x, y])
    n, n1 = len(z), len(x)
    idx = np.array(list(itertools.combinations(range(n), n1)))
    s1 = z[idx].sum(axis=1)
    d = np.abs(s1 / n1 - (z.sum() - s1) / (n - n1))
    obs = abs(np.mean(x) - np.mean(y))
    return float(np.mean(d >= obs - 1e-12)), len(idx)


def permutacao_exata_t_welch(x, y):
    """Só descritivo (revisão independente): mesma permutação com |t de Welch| como estatística."""
    z = np.concatenate([x, y])
    n, n1 = len(z), len(x)
    idx = list(itertools.combinations(range(n), n1))
    obs = abs(stats.ttest_ind(x, y, equal_var=False).statistic)
    cnt = 0
    for c in idx:
        m = np.zeros(n, bool)
        m[list(c)] = True
        cnt += abs(stats.ttest_ind(z[m], z[~m], equal_var=False).statistic) >= obs - 1e-12
    return cnt / len(idx)


def mde(n1, n2):
    return float(TTestIndPower().solve_power(effect_size=None, nobs1=n1, ratio=n2 / n1,
                                             alpha=ALPHA, power=PODER, alternative="two-sided"))


def resumo(x, y, mde_dp):
    w = welch(x, y)
    sd = sd_combinado(x, y)
    w.update({"d": w["diff"] / sd, "sd_combinado": sd, "mde_dp": mde_dp,
              "mde_escala": mde_dp * sd})
    return w


def ols_grupo(y, grupo, covs):
    """MQO y ~ 1 + grupo + covs; coeficiente do grupo com IC 95%."""
    X = np.column_stack([np.ones(len(y)), grupo] + covs)
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    res = y - X @ beta
    gl = len(y) - X.shape[1]
    s2 = res @ res / gl
    cov = s2 * np.linalg.inv(X.T @ X)
    se = math.sqrt(cov[1, 1])
    tc = stats.t.ppf(1 - ALPHA / 2, gl)
    t = beta[1] / se
    return {"coef": float(beta[1]), "se": se, "gl": gl, "t": float(t),
            "p": float(2 * stats.t.sf(abs(t), gl)),
            "ic_inf": float(beta[1] - tc * se), "ic_sup": float(beta[1] + tc * se)}


# ---------------- análise ----------------
def analisa():
    confere_hashes()
    amostras = le_metadados()
    assin = le_assinatura()
    ids, cab, cont = le_matriz(CONTAGENS)
    gi = le_gene_info()

    # amostras por nome (nunca por posição); sCJD primeiro
    amostras.sort(key=lambda a: (a["condition"] != "sCJD", a["coluna"]))
    ordem = [cab.index(a["coluna"]) for a in amostras]
    grupo = np.array([a["condition"] == "sCJD" for a in amostras])
    n1, n2 = int(grupo.sum()), int((~grupo).sum())

    genes = [r["gene"] for r in assin]
    mapa = mapeia(genes, ids, gi)
    pres = [g for g in genes if mapa[g]["status"] == "presente"]
    expr, lib = expressao(cont, mapa, pres, ordem)
    var0 = expr.std(axis=1, ddof=1) == 0
    for g, v in zip(pres, var0):
        if v:
            mapa[g]["status"] = "variancia_zero"
    usados = [g for g, v in zip(pres, var0) if not v]
    expr = expr[~var0]
    z = zscore(expr)
    info = {r["gene"]: r for r in assin}
    up = np.array([info[g]["direcao"] == "up" for g in usados])
    down = ~up
    mde_dp = mde(n1, n2)

    out = {"n_sCJD": n1, "n_controle": n2, "doadores": [a["coluna"] for a in amostras],
           "n_assinatura": len(genes),
           "n_up_assinatura": sum(r["direcao"] == "up" for r in assin),
           "n_down_assinatura": sum(r["direcao"] == "down" for r in assin),
           "n_usados": len(usados), "n_up_usados": int(up.sum()), "n_down_usados": int(down.sum()),
           "ausentes": [g for g in genes if mapa[g]["status"] == "ausente"],
           "variancia_zero": [g for g in genes if mapa[g]["status"] == "variancia_zero"],
           "via_sinonimo": [g for g in genes if mapa[g]["via"] == "sinonimo_unico"],
           "simbolo_com_mais_de_um_geneid": [g for g in genes if mapa[g]["n_geneid"] > 1],
           "mde_dp": mde_dp}

    # primário
    s = escore(z, up, down)
    p = resumo(s[grupo], s[~grupo], mde_dp)
    p["p_perm"], p["n_perm"] = permutacao_exata(s[grupo], s[~grupo])
    p["p_perm_t_welch_descritivo"] = permutacao_exata_t_welch(s[grupo], s[~grupo])
    delta = DELTA_EQ_DP * p["sd_combinado"]
    p["tost_delta_escala"] = delta
    p["tost_p"] = float(ttost_ind(s[grupo], s[~grupo], -delta, delta, usevar="unequal")[0])
    p["validado"] = bool(p["diff"] > 0 and p["ic_inf"] > 0)
    p["tost_atingivel"] = bool(mde_dp <= DELTA_EQ_DP)
    out["primario"] = p
    out["escores"] = {a["coluna"]: float(v) for a, v in zip(amostras, s)}

    # família BH (3 sub-assinaturas por termo GO)
    fam = {}
    for t in TERMOS:
        m = np.array([t in info[g]["termos_go"].split(";") for g in usados])
        st = escore(z[m], up[m], down[m])
        r = resumo(st[grupo], st[~grupo], mde_dp)
        r.update({"n_genes": int(m.sum()), "n_up": int((m & up).sum()), "n_down": int((m & down).sum())})
        fam[t] = r
    q = multipletests([fam[t]["p"] for t in TERMOS], method="fdr_bh")[1]
    for t, qq in zip(TERMOS, q):
        fam[t]["q"] = float(qq)
    out["familia"] = fam

    # sensibilidades
    sens = {}
    s1 = escore(z, up, np.zeros_like(down))
    sens["s1_so_up"] = resumo(s1[grupo], s1[~grupo], mde_dp)
    wgt = 1.0 / expr[:, ~grupo].var(axis=1, ddof=1)
    s2 = escore(z, up, down, wgt)
    sens["s2_ponderado"] = resumo(s2[grupo], s2[~grupo], mde_dp)
    sexo_m = np.array([a["sex"] == "M" for a in amostras], float)
    # registro (antes da Emenda 1): só sexo
    r3 = ols_grupo(s, grupo.astype(float), [sexo_m])
    r3["covariaveis"] = ["sexo (GEO)"]
    r3["nota"] = "calculado antes da Emenda 1; fica como registro, não é sensibilidade adicional"
    sens["s3_ajuste_sexo"] = r3
    # sensibilidade 3 do plano (Emenda 1): sexo + idade do manifesto de GSE214374
    man = le_manifesto_214374()
    idade = np.array([float(man[a["coluna"]]["Age"]) for a in amostras])
    r3b = ols_grupo(s, grupo.astype(float), [sexo_m, idade])
    r3b["covariaveis"] = ["sexo (GEO)", "idade em anos (GSE214374_sample_manifest)"]
    r3b["ausentes"] = ["RIN", "lote de sequenciamento"]
    r3b["regiao"] = "constante (córtex frontal nos 14)"
    sens["s3_ajuste_sexo_idade"] = r3b
    out["covariaveis_manifesto"] = covariaveis(amostras, man, grupo)
    out["sensibilidades"] = sens

    out["miniml"] = miniml_resumo()
    out["desenho_serie"] = le_desenho_serie()
    out["qc"] = qc(amostras, ids, cab, cont, ordem, grupo, gi, usados, up, down, s, lib)
    return out, mapa, amostras, usados


def covariaveis(amostras, man, grupo):
    """Descritivo: concordância com o GEO e idade/PMI/códon por grupo (Emenda 1)."""
    d = {"doadores_no_manifesto": sum(a["coluna"] in man for a in amostras),
         "grupo_concorda": all(man[a["coluna"]]["Experimental group"] ==
                               ("Post-mortem sCJD" if a["condition"] == "sCJD" else "Post-mortem control")
                               for a in amostras),
         "sexo_concorda": all(man[a["coluna"]]["Sex"] == a["sex"] for a in amostras)}
    for nome, g in (("sCJD", grupo), ("controle", ~grupo)):
        sel = [a for a, k in zip(amostras, g) if k]
        idade = [float(man[a["coluna"]]["Age"]) for a in sel]
        pmi = [pmi_horas(man[a["coluna"]]["PMI"]) for a in sel]
        d[nome] = {"idade_media": float(np.mean(idade)), "idade_dp": float(np.std(idade, ddof=1)),
                   "idade_min": min(idade), "idade_max": max(idade),
                   "pmi_h_min": min(pmi), "pmi_h_max": max(pmi), "pmi_h_mediana": float(np.median(pmi)),
                   "codon129": sorted({man[a["coluna"]]["Codon 129"] or "NA" for a in sel})}
    return d


def qc(amostras, ids, cab, cont, ordem, grupo, gi, usados, up, down, s, lib):
    q = {"tamanho_biblioteca": {a["coluna"]: float(v) for a, v in zip(amostras, lib)}}
    # correlação entre doadores (genes com CPM >= 1 em todas as 14)
    cpm = cont[:, ordem] / cont[:, ordem].sum(axis=0) * 1e6
    expr = np.log2(cpm[(cpm >= 1).all(axis=1)] + 1)
    r = np.corrcoef(expr.T)
    iu = np.triu_indices(len(amostras), 1)
    k = int(np.argmax(r[iu]))
    q["n_genes_correlacao"] = int(expr.shape[0])
    q["corr_mediana"] = float(np.median(r[iu]))
    q["corr_max"] = float(r[iu][k])
    q["corr_max_par"] = [amostras[iu[0][k]]["coluna"], amostras[iu[1][k]]["coluna"]]
    q["corr_min"] = float(r[iu].min())
    # sexo declarado x expressão (XIST e genes do Y)
    mapa = mapeia(["XIST"] + GENES_SEXO_Y, ids, gi)
    lib_all = cont.sum(axis=0)

    def l2(g):
        return np.log2(cont[mapa[g]["linhas"]].sum(axis=0)[ordem] / lib_all[ordem] * 1e6 + 1)
    xist = l2("XIST")
    ys = np.mean([l2(g) for g in GENES_SEXO_Y if mapa[g]["linhas"]], axis=0)
    infer = np.where(ys - xist > 0, "M", "F")
    q["sexo"] = {a["coluna"]: {"declarado": a["sex"], "xist_log2cpm": float(x), "y_log2cpm": float(y),
                               "inferido": str(i)} for a, x, y, i in zip(amostras, xist, ys, infer)}
    q["sexo_discordantes"] = [a["coluna"] for a, i in zip(amostras, infer) if a["sex"] != i]
    # mesmo escore na matriz normalizada do depositante (só concordância; sem teste)
    idn, cabn, norm = le_matriz(NORMALIZADA)
    mapn = mapeia(usados, idn, gi)
    ordn = [cabn.index(a["coluna"]) for a in amostras]
    en = np.log2(np.vstack([norm[mapn[g]["linhas"]].sum(axis=0) for g in usados])[:, ordn] + 1)
    ok = en.std(axis=1, ddof=1) > 0
    sn = escore(zscore(en[ok]), up[ok], down[ok])
    q["escore_deseq2_corr_pearson"] = float(np.corrcoef(s, sn)[0, 1])
    q["escore_deseq2_d"] = float((sn[grupo].mean() - sn[~grupo].mean()) / sd_combinado(sn[grupo], sn[~grupo]))
    # complexidade de biblioteca (descritivo; motivou o achado D1-2)
    c14 = cont[:, ordem]
    top3 = np.sort(c14, axis=0)[-3:].sum(axis=0) / c14.sum(axis=0)
    detect = (c14 > 0).sum(axis=0)
    fator = c14.sum(axis=0) / norm[:, ordn].sum(axis=0)
    q["complexidade"] = {a["coluna"]: {"genes_detectados": int(d), "frac_top3": float(t),
                                       "bruto_sobre_deseq2": float(f)}
                         for a, d, t, f in zip(amostras, detect, top3, fator)}
    q["genes_detectados_mediana"] = {"sCJD": float(np.median(detect[grupo])),
                                     "controle": float(np.median(detect[~grupo]))}
    q["corr_mediana_por_doador"] = {a["coluna"]: float(np.median(np.delete(r[i], i)))
                                    for i, a in enumerate(amostras)}
    q["colunas_ordem_csv"] = cab
    q["mesma_ordem_csv_e_gsm"] = cab == [a["coluna"] for a in sorted(amostras, key=lambda a: a["gsm"])]
    return q


def miniml_resumo():
    with tarfile.open(MINIML) as tf:
        xml = tf.extractfile("GSE214373_family.xml").read().decode("utf-8")
    return {"n_sample": xml.count("<Sample "), "tags": sorted(set(
        t.split('"')[1] for t in xml.split("<Characteristics tag=")[1:]))}


def grava(out, mapa, amostras):
    RES.mkdir(exist_ok=True)
    (RES / "resultados.json").write_text(json.dumps(out, indent=1, ensure_ascii=False) + "\n")
    with open(RES / "genes_mapeados.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["gene", "status", "via", "geneid", "ensg"])
        for g, m in mapa.items():
            w.writerow([g, m["status"], m["via"], m["geneid"], m["ensg"]])
    with open(RES / "escores_por_doador.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["doador", "gsm", "condicao", "sexo", "escore"])
        for a in amostras:
            w.writerow([a["coluna"], a["gsm"], a["condition"], a["sex"], f"{out['escores'][a['coluna']]:.6f}"])


if __name__ == "__main__":
    o, m, a, _ = analisa()
    grava(o, m, a)
    p = o["primario"]
    print(f"n = {o['n_sCJD']} x {o['n_controle']}; genes usados {o['n_usados']} "
          f"({o['n_up_usados']} up, {o['n_down_usados']} down); ausentes {len(o['ausentes'])}")
    print(f"primário: diff = {p['diff']:.3f} IC [{p['ic_inf']:.3f}; {p['ic_sup']:.3f}] "
          f"p = {p['p']:.4f} p_perm = {p['p_perm']:.4f} d = {p['d']:.2f} MDE = {o['mde_dp']:.3f} DP")
