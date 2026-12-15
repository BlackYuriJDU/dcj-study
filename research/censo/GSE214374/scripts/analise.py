#!/usr/bin/env python3
"""Censo PR 3b — GSE214374: assinatura congelada no pseudobulk de snRNA-seq por doador.

Uso: .venv/bin/python -I research/censo/GSE214374/scripts/analise.py
Lê só arquivos versionados: dados/GSE214374_pseudobulk_contagens.tsv.gz (gerado por
scripts/pseudobulk.py a partir do tar do depositante), o manifesto de amostras, a
assinatura congelada (GSE124571) e o gene_info do PR 2. Escreve resultados/.

Regras: planos/GSE214374.md (congelado) e as emendas A–G do RELATORIO.md, commitadas
antes do download. O primário é o mesmo do PR 2: as funções de mapeamento, escore,
Welch, permutação, MDE e MQO são as do script do PR 2, importadas sem alteração
(sha256 fixado abaixo).
"""
import csv
import gzip
import hashlib
import importlib.util
import io
import itertools
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy import stats
from statsmodels.stats.multitest import multipletests
from statsmodels.stats.weightstats import ttost_ind

BASE = Path(__file__).resolve().parents[1]
CENSO = BASE.parent
DADOS = BASE / "dados"
RES = BASE / "resultados"

PLANO = CENSO / "planos" / "GSE214374.md"
ASSINATURA = CENSO / "GSE124571" / "resultados" / "assinatura_congelada.tsv"
PR2 = CENSO / "GSE214373"
SCRIPT_PR2 = PR2 / "scripts" / "analise.py"
ESCORES_PR2 = PR2 / "resultados" / "escores_por_doador.tsv"
MAPEAMENTO_PR2 = PR2 / "MAPEAMENTO.md"
GENE_INFO = PR2 / "dados" / "Homo_sapiens.gene_info.gz"
PSEUDOBULK = DADOS / "GSE214374_pseudobulk_contagens.tsv.gz"
MANIFESTO_AMOSTRAS = DADOS / "GSE214374_sample_manifest.csv.gz"
NUCLEOS = RES / "nucleos_por_doador.tsv"

SHA = {
    PLANO: "a22484c13260e74d7d8689a09ac95645519b23c21c6d16f5030202b69bf71359",
    ASSINATURA: "bb76a1918c78a80ecf5d9c7b7c19ffdec6cbc0841a426aae3e6d718fb5105104",
    SCRIPT_PR2: "0f463af03047a001d93f89a2d8862f40cae32db4ce1fdb034c48ec5f877dcbd7",
    ESCORES_PR2: "d78658debf25a62f7215a30ef5e3b97ae3a93ca50907f3c1b21d3fb6add2dded",
    MAPEAMENTO_PR2: "4e116c3f19cec07c03c291c7003ba2d584e8105655ca0cd0f6a3787366dfa2c0",
    GENE_INFO: "73d224eae9c0179d579e8592da38458bac8fee97445628719f82f6b85424ad15",
    MANIFESTO_AMOSTRAS: "b7be35a9d0b0528ee193516f38e419bdbf636b6f72668efdc932c6344e0dfb3c",
}

DELTA_EQ_DP = 0.8              # margem de equivalência do plano, em DP
LIMITE_AUSENTES = 0.20         # plano: se faltar mais de 20% da assinatura, parar e perguntar
GENES_SEXO_Y = ["RPS4Y1", "DDX3Y", "UTY", "KDM5D", "EIF1AY", "USP9Y", "ZFY"]


def sha256(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def confere_hashes():
    for p, esperado in SHA.items():
        obtido = sha256(p)
        if obtido != esperado:
            sys.exit(f"sha256 não confere: {p} ({obtido} != {esperado})")


def _carrega_pr2():
    spec = importlib.util.spec_from_file_location("censo_gse214373_analise_pr3b", SCRIPT_PR2)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


confere_hashes()
pr2 = _carrega_pr2()
ALPHA = pr2.ALPHA
TERMOS = pr2.TERMOS


class Parada(SystemExit):
    """Condição de parada do plano ou da emenda F5: parar e perguntar ao mantenedor."""


# ---------------- leitura ----------------
def le_manifesto():
    txt = gzip.decompress(MANIFESTO_AMOSTRAS.read_bytes()).decode("utf-8-sig")
    out = {}
    for r in csv.DictReader(io.StringIO(txt)):
        g = r["Experimental group"]
        out[r["Sample ID"]] = {
            "doador": r["Sample ID"], "grupo_manifesto": g,
            "post_mortem": g.startswith("Post-mortem"), "sCJD": g.endswith("sCJD"),
            "sexo": r["Sex"].strip(), "idade": int(r["Age"]), "pmi": r["PMI"].strip(),
            "well_location": r["Well location"].strip()}
    return out


def le_pseudobulk():
    with gzip.open(PSEUDOBULK, "rt", encoding="utf-8") as fh:
        r = csv.reader(fh, delimiter="\t")
        cab = next(r)
        ids, nomes, linhas = [], [], []
        for linha in r:
            ids.append(linha[0])
            nomes.append(linha[1])
            linhas.append(linha[2:])
    return ids, nomes, cab[2:], np.array(linhas, dtype=np.int64)


# ---------------- estatística (além das do PR 2) ----------------
def permutacao_exata_t_welch_vet(x, y):
    """Só descritivo (Emenda A): permutação exata com |t de Welch| como estatística, vetorizada."""
    z = np.concatenate([x, y]).astype(float)
    n, n1 = len(z), len(x)
    n2 = n - n1
    idx = np.array(list(itertools.combinations(range(n), n1)))
    s1 = z[idx].sum(axis=1)
    q1 = (z[idx] ** 2).sum(axis=1)
    s2, q2 = z.sum() - s1, (z ** 2).sum() - q1
    m1, m2 = s1 / n1, s2 / n2
    v1 = (q1 - n1 * m1 ** 2) / (n1 - 1)
    v2 = (q2 - n2 * m2 ** 2) / (n2 - 1)
    t = np.abs(m1 - m2) / np.sqrt(v1 / n1 + v2 / n2)
    obs = abs(stats.ttest_ind(x, y, equal_var=False).statistic)
    return float(np.mean(t >= obs - 1e-9)), idx, t


# ---------------- análise ----------------
def analisa():
    man = le_manifesto()
    ids, nomes, doadores, cont = le_pseudobulk()
    if sorted(doadores) != sorted(man):
        raise SystemExit("doadores do pseudobulk diferem dos do manifesto")
    pm = [d for d in doadores if man[d]["post_mortem"]]
    pm.sort(key=lambda d: (not man[d]["sCJD"], d))            # sCJD primeiro
    bio = sorted((d for d in doadores if not man[d]["post_mortem"]), key=lambda d: (not man[d]["sCJD"], d))
    col = {d: i for i, d in enumerate(doadores)}
    grupo = np.array([man[d]["sCJD"] for d in pm])
    n1, n2 = int(grupo.sum()), int((~grupo).sum())
    if min(n1, n2) < 3:
        raise Parada("menos de 3 doadores post-mortem por grupo")

    assin = pr2.le_assinatura()
    info = {r["gene"]: r for r in assin}
    genes = [r["gene"] for r in assin]
    gi = pr2.le_gene_info()
    mapa = pr2.mapeia(genes, ids, gi)

    # parada 1 (plano): mais de 20% da assinatura ausente
    ausentes = [g for g in genes if mapa[g]["status"] == "ausente"]
    frac_ausente = len(ausentes) / len(genes)
    if frac_ausente > LIMITE_AUSENTES:
        raise Parada(f"{len(ausentes)} de {len(genes)} genes ausentes (> 20%): parar e perguntar")

    pres = [g for g in genes if mapa[g]["status"] == "presente"]
    ordem_pm = [col[d] for d in pm]
    ordem_bio = [col[d] for d in bio]
    expr_pm, lib_pm = pr2.expressao(cont, mapa, pres, ordem_pm)
    expr_bio, lib_bio = pr2.expressao(cont, mapa, pres, ordem_bio)
    var0 = expr_pm.std(axis=1, ddof=1) == 0                   # sobre os 20 post-mortem
    for g, v in zip(pres, var0):
        if v:
            mapa[g]["status"] = "variancia_zero"
    usados = [g for g, v in zip(pres, var0) if not v]
    expr_pm, expr_bio = expr_pm[~var0], expr_bio[~var0]
    up = np.array([info[g]["direcao"] == "up" for g in usados])
    down = ~up

    # parada 2 (emenda F5): componente up ou down vazio no primário ou numa sub-assinatura da família
    termos_usados = {t: np.array([t in info[g]["termos_go"].split(";") for g in usados]) for t in TERMOS}
    vazios = []
    if not up.any() or not down.any():
        vazios.append("primário")
    for t, m in termos_usados.items():
        if not (m & up).any() or not (m & down).any():
            vazios.append(t)
    if vazios:
        raise Parada(f"componente up ou down vazio em {vazios}: parar e perguntar")

    mu = expr_pm.mean(axis=1, keepdims=True)
    sd = expr_pm.std(axis=1, ddof=1, keepdims=True)
    z = pr2.zscore(expr_pm)
    z_bio = (expr_bio - mu) / sd                               # emenda F4: média e DP dos 20 post-mortem
    mde_dp = pr2.mde(n1, n2)

    out = {"n_sCJD": n1, "n_controle": n2, "doadores_post_mortem": pm, "doadores_biopsia": bio,
           "n_assinatura": len(genes),
           "n_up_assinatura": sum(r["direcao"] == "up" for r in assin),
           "n_down_assinatura": sum(r["direcao"] == "down" for r in assin),
           "n_usados": len(usados), "n_up_usados": int(up.sum()), "n_down_usados": int(down.sum()),
           "ausentes": ausentes, "frac_ausente": frac_ausente,
           "variancia_zero": [g for g in genes if mapa[g]["status"] == "variancia_zero"],
           "via_sinonimo": [g for g in genes if mapa[g]["via"] == "sinonimo_unico"],
           "simbolo_com_mais_de_um_geneid": [g for g in genes if mapa[g]["n_geneid"] > 1],
           "mde_dp": mde_dp, "n_genes_matriz": len(ids)}

    # primário
    s = pr2.escore(z, up, down)
    p = pr2.resumo(s[grupo], s[~grupo], mde_dp)
    p["p_perm"], p["n_perm"] = pr2.permutacao_exata(s[grupo], s[~grupo])
    p["p_perm_t_welch_descritivo"] = permutacao_exata_t_welch_vet(s[grupo], s[~grupo])[0]
    delta = DELTA_EQ_DP * p["sd_combinado"]
    p["tost_delta_escala"] = delta
    p["tost_p"] = float(ttost_ind(s[grupo], s[~grupo], -delta, delta, usevar="unequal")[0])
    p["concorda"] = bool(p["diff"] > 0 and p["ic_inf"] > 0)   # regra de decisão do plano
    p["tost_passou"] = bool(p["tost_p"] < ALPHA)              # emenda E: nunca "nulo forte"
    p["mde_menor_que_delta"] = bool(mde_dp <= DELTA_EQ_DP)
    out["primario"] = p
    out["escores"] = {d: float(v) for d, v in zip(pm, s)}

    # família BH (3 sub-assinaturas por termo GO)
    fam = {}
    for t in TERMOS:
        m = termos_usados[t]
        st = pr2.escore(z[m], up[m], down[m])
        r = pr2.resumo(st[grupo], st[~grupo], mde_dp)
        r.update({"n_genes": int(m.sum()), "n_up": int((m & up).sum()), "n_down": int((m & down).sum())})
        fam[t] = r
    q = multipletests([fam[t]["p"] for t in TERMOS], method="fdr_bh")[1]
    for t, qq in zip(TERMOS, q):
        fam[t]["q"] = float(qq)
    out["familia"] = fam

    # sensibilidades
    sens = {}
    s1 = pr2.escore(z, up, np.zeros_like(down))
    sens["s1_so_up"] = pr2.resumo(s1[grupo], s1[~grupo], mde_dp)
    sexo_m = np.array([man[d]["sexo"] == "M" for d in pm], float)
    idade = np.array([man[d]["idade"] for d in pm], float)
    r2 = pr2.ols_grupo(s, grupo.astype(float), [sexo_m, idade])
    r2["covariaveis"] = ["sexo (manifesto)", "idade (manifesto)"]
    r2["fora_do_modelo"] = ["PMI (descrito, não ajustado; plano e emenda C)"]
    sens["s2_ajuste_sexo_idade"] = r2
    sens["s3_composicao"] = {
        "realizada": False,
        "motivo": ("o depositante não fornece rótulo de tipo celular por núcleo; as colunas dos metadados "
                   "por núcleo estão em resultados/estrutura_tar.json. Nenhuma anotação é feita aqui (plano)")}
    out["sensibilidades"] = sens
    out["componentes_por_doador"] = {
        d: {"media_z_up": float(z[up, k].mean()), "media_z_down": float(z[down, k].mean())}
        for k, d in enumerate(pm)}

    # descritivo: biópsias (sem teste)
    sb = pr2.escore(z_bio, up, down)
    out["biopsias"] = {d: {"grupo": "sCJD" if man[d]["sCJD"] else "controle", "escore": float(v)}
                       for d, v in zip(bio, sb)}

    # descritivo: concordância entre ensaios (PR 2, 14 doadores em comum)
    with open(ESCORES_PR2, newline="", encoding="utf-8") as fh:
        e2 = {r["doador"]: float(r["escore"]) for r in csv.DictReader(fh, delimiter="\t")}
    comum = [d for d in pm if d in e2]
    a = np.array([out["escores"][d] for d in comum])
    b = np.array([e2[d] for d in comum])
    out["concordancia_pr2"] = {"n": len(comum), "doadores": comum,
                               "pearson_r": float(np.corrcoef(a, b)[0, 1]),
                               "escore_aqui": dict(zip(comum, map(float, a))),
                               "escore_pr2": dict(zip(comum, map(float, b)))}

    out["qc"] = qc(man, ids, cont, col, pm, bio, grupo, gi)
    return out, mapa, man, usados


def qc(man, ids, cont, col, pm, bio, grupo, gi):
    q = {}
    # núcleos, contagens e genes detectados por doador (descritivo)
    with open(NUCLEOS, newline="", encoding="utf-8") as fh:
        nuc = {r["doador"]: r for r in csv.DictReader(fh, delimiter="\t")}
    for chave in ("n_nucleos", "contagens_totais", "genes_detectados", "n_pocos_bc1_nucleos"):
        v = np.array([float(nuc[d][chave]) for d in pm])
        q[chave] = {"mediana_sCJD": float(np.median(v[grupo])), "mediana_controle": float(np.median(v[~grupo])),
                    "min_sCJD": float(v[grupo].min()), "max_sCJD": float(v[grupo].max()),
                    "min_controle": float(v[~grupo].min()), "max_controle": float(v[~grupo].max())}
    # contagens do pseudobulk batem com o resumo por doador
    q["pseudobulk_igual_nucleos"] = all(int(cont[:, col[d]].sum()) == int(nuc[d]["contagens_totais"])
                                        for d in pm + bio)
    # poço: manifesto x metadados por núcleo (achado D1)
    def expande(w):
        if "-" not in w:
            return [w]
        a, b = w.split("-")
        return [f"{a[0]}{i}" for i in range(int(a[1:]), int(b[1:]) + 1)]
    discord = [d for d in pm + bio
               if sorted(expande(man[d]["well_location"])) != sorted(nuc[d]["pocos_bc1_nucleos"].split(";"))]
    q["pocos_manifesto_discordantes"] = discord
    q["pocos_por_grupo_nucleos"] = {
        g: sum(int(nuc[d]["n_pocos_bc1_nucleos"]) for d in pm if man[d]["sCJD"] == (g == "sCJD"))
        for g in ("sCJD", "controle")}
    # sexo declarado x expressão (XIST e genes do Y), como no PR 2
    mapa = pr2.mapeia(["XIST"] + GENES_SEXO_Y, ids, gi)
    lib = cont.sum(axis=0)
    todos = pm + bio
    idx = [col[d] for d in todos]

    def l2(g):
        return np.log2(cont[mapa[g]["linhas"]].sum(axis=0)[idx] / lib[idx] * 1e6 + 1)
    xist = l2("XIST")
    ys = np.mean([l2(g) for g in GENES_SEXO_Y if mapa[g]["linhas"]], axis=0)
    infer = np.where(ys - xist > 0, "M", "F")
    q["sexo"] = {d: {"declarado": man[d]["sexo"], "xist_log2cpm": float(x), "y_log2cpm": float(y),
                     "inferido": str(i)} for d, x, y, i in zip(todos, xist, ys, infer)}
    q["sexo_discordantes"] = [d for d, i in zip(todos, infer) if man[d]["sexo"] != i]
    return q


def grava(out, mapa, man):
    RES.mkdir(exist_ok=True)
    (RES / "resultados.json").write_text(json.dumps(out, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    with open(RES / "genes_mapeados.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["gene", "status", "via", "geneid", "ensg"])
        for g, m in mapa.items():
            w.writerow([g, m["status"], m["via"], m["geneid"], m["ensg"]])
    with open(RES / "escores_por_doador.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["doador", "grupo", "sexo", "idade", "escore", "uso"])
        for d, v in out["escores"].items():
            w.writerow([d, "sCJD" if man[d]["sCJD"] else "controle", man[d]["sexo"], man[d]["idade"],
                        f"{v:.6f}", "primario"])
        for d, r in out["biopsias"].items():
            w.writerow([d, r["grupo"], man[d]["sexo"], man[d]["idade"], f"{r['escore']:.6f}", "biopsia_descritivo"])


if __name__ == "__main__":
    o, m, mn, _ = analisa()
    grava(o, m, mn)
    p = o["primario"]
    print(f"n = {o['n_sCJD']} x {o['n_controle']}; genes usados {o['n_usados']} "
          f"({o['n_up_usados']} up, {o['n_down_usados']} down); ausentes {len(o['ausentes'])}")
    print(f"primário: diff = {p['diff']:.3f} IC [{p['ic_inf']:.3f}; {p['ic_sup']:.3f}] p = {p['p']:.4f} "
          f"p_perm = {p['p_perm']:.4f} d = {p['d']:.2f} MDE = {o['mde_dp']:.3f} DP; concorda = {p['concorda']}")
