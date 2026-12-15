"""PR 1 do censo — GSE124571: primário, família BH, sensibilidades, QC, assinatura.

Uso (da raiz do repositório):
    python3 -I research/censo/GSE124571/scripts/analise.py

Lê só arquivos versionados em research/censo/GSE124571/dados/ e escreve em
research/censo/GSE124571/resultados/ e no caminho da assinatura definido no plano.
"""
import gzip
import hashlib
import json
import math
import os
import sys

import numpy as np

AQUI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, AQUI)
import estat  # noqa: E402

BASE = os.path.dirname(AQUI)
DADOS = os.path.join(BASE, "dados")
RES = os.path.join(BASE, "resultados")

SHA = {
    "GSE124571_series_matrix.txt.gz": "b8fa4e0d3547a9cab27ccdde72cba3cf1833b53d06f694e91f57e29935092b6d",
    "GSE124571_non-normalized.txt.gz": "d7be726960970370bb20be4f9487108a268b4e108ab4510fe2555565cdc4565f",
}
REPLICA = "GSM3536990"
ORIGINAL_REPLICA = "GSM3536981"   # sCJD_2
GENE_PRIMARIO = "VPS35"
FAMILIA = ["VPS26A", "VPS29"]
DELTA_EQ_SD = 0.5
GO_ALVO = {"GO:0005768": "endossomo", "GO:0005764": "lisossomo", "GO:0070062": "exossomo_extracelular"}
Q_LIM, FC_LIM = 0.05, math.log2(1.5)
GENES_SEXO = ["RPS4Y1", "DDX3Y", "UTY", "EIF1AY", "USP9Y", "ZFY"]  # GPL14951 não tem sonda de XIST


def sha256(caminho):
    return hashlib.sha256(open(caminho, "rb").read()).hexdigest()


def confere_sha():
    for nome, esperado in SHA.items():
        h = sha256(os.path.join(DADOS, nome))
        if h != esperado:
            raise SystemExit(f"sha256 diverge em {nome}: {h}")


def le_matriz():
    """Retorna metadados por amostra (ordem GSM) e matriz de valores (sondas x amostras)."""
    meta, ids, linhas = {}, [], []
    with gzip.open(os.path.join(DADOS, "GSE124571_series_matrix.txt.gz"), "rt", encoding="utf-8") as f:
        dentro = False
        for ln in f:
            c = [x.strip('"') for x in ln.rstrip("\n").split("\t")]
            if ln.startswith("!series_matrix_table_begin"):
                dentro = True
                cab = next(f).rstrip("\n").split("\t")
                gsm = [x.strip('"') for x in cab[1:]]
                continue
            if ln.startswith("!series_matrix_table_end"):
                break
            if dentro:
                ids.append(c[0])
                linhas.append([float(v) for v in c[1:]])
            elif ln.startswith("!Sample_"):
                meta.setdefault(c[0], []).append(c[1:])
    return meta, gsm, ids, np.array(linhas)


def le_anotacao():
    sym, ez = {}, {}
    with open(os.path.join(DADOS, "anotacao_GPL14951.tsv"), encoding="utf-8") as f:
        next(f)
        for ln in f:
            i, s, e = ln.rstrip("\n").split("\t")
            sym[i], ez[i] = s, e
    return sym, ez


def le_gene2go():
    """Entrez -> conjunto de termos-alvo (exclui anotações com qualificador NOT)."""
    go = {}
    with open(os.path.join(DADOS, "gene2go_9606_GOCC_alvo.tsv"), encoding="utf-8") as f:
        next(f)
        for ln in f:
            c = ln.rstrip("\n").split("\t")
            if c[0] != "9606" or c[2] not in GO_ALVO or c[4].startswith("NOT"):
                continue
            go.setdefault(c[1], set()).add(c[2])
    return go


def amostras(meta, gsm):
    titulos = meta["!Sample_title"][0]
    cond = meta["!Sample_characteristics_ch1"][0]
    assert meta["!Sample_geo_accession"][0] == gsm
    grupo = {}
    for g, t, c in zip(gsm, titulos, cond):
        grupo[g] = {"titulo": t, "condicao": "sCJD" if "sCJD" in c else "controle"}
    return grupo


def welch_vetorizado(a, b):
    n1, n2 = a.shape[1], b.shape[1]
    m1, m2 = a.mean(1), b.mean(1)
    v1, v2 = a.var(1, ddof=1), b.var(1, ddof=1)
    se2 = v1 / n1 + v2 / n2
    t = (m1 - m2) / np.sqrt(se2)
    df = se2 ** 2 / ((v1 / n1) ** 2 / (n1 - 1) + (v2 / n2) ** 2 / (n2 - 1))
    p = np.array([estat.t_p_bilateral(float(ti), float(di)) for ti, di in zip(t, df)])
    return m1 - m2, t, p


def valores_gene(gene, ids, sym, x):
    idx = [i for i, pid in enumerate(ids) if sym.get(pid) == gene]
    if not idx:
        raise SystemExit(f"sem sonda para {gene}")
    return x[idx].mean(0), [ids[i] for i in idx]


def analisa():
    confere_sha()
    meta, gsm, ids, val = le_matriz()
    sym, ez = le_anotacao()
    go = le_gene2go()
    info = amostras(meta, gsm)
    if (val <= 0).any():
        raise SystemExit("valor não positivo na matriz; log2 indefinido")
    x = np.log2(val)

    doadores = [g for g in gsm if g != REPLICA]
    cjd = [gsm.index(g) for g in doadores if info[g]["condicao"] == "sCJD"]
    ctl = [gsm.index(g) for g in doadores if info[g]["condicao"] == "controle"]
    i_rep, i_ori = gsm.index(REPLICA), gsm.index(ORIGINAL_REPLICA)
    out = {"n_sondas_matriz": len(ids), "n_sCJD": len(cjd), "n_controle": len(ctl),
           "replica_excluida": REPLICA, "replica_de": ORIGINAL_REPLICA}

    # ---- primário ----
    v35, sondas35 = valores_gene(GENE_PRIMARIO, ids, sym, x)
    w = estat.welch(v35[cjd], v35[ctl])
    sd = estat.sd_combinado(v35[cjd], v35[ctl])
    mde_d = estat.mde_t_ind(len(cjd), len(ctl))
    out["primario"] = {
        "gene": GENE_PRIMARIO, "sondas": sondas35, **w,
        "sd_combinado": sd, "d_observado": w["diff"] / sd,
        "mde_d": mde_d, "mde_log2": mde_d * sd,
        "tost_delta_sd": DELTA_EQ_SD, "tost_p": estat.tost_welch(v35[cjd], v35[ctl], DELTA_EQ_SD * sd),
        "fold_change": 2 ** w["diff"],
        "reproduz": bool(w["diff"] < 0 and w["ic_sup"] < 0),
    }

    # ---- família BH (VPS26A, VPS29) ----
    fam = {}
    for g in FAMILIA:
        vg, sg = valores_gene(g, ids, sym, x)
        fam[g] = {"sondas": sg, **estat.welch(vg[cjd], vg[ctl])}
    q = estat.bh([fam[g]["p"] for g in FAMILIA])
    for g, qi in zip(FAMILIA, q):
        fam[g]["q_bh"] = float(qi)
    out["familia"] = fam

    # ---- sensibilidades ----
    v35_s1 = v35.copy()
    v35_s1[i_ori] = (v35[i_ori] + v35[i_rep]) / 2.0
    s1 = estat.welch(v35_s1[cjd], v35_s1[ctl])
    p_perm, n_perm = estat.permutacao_exata(v35[cjd], v35[ctl])
    out["sensibilidades"] = {
        "s1_replica_media_com_sCJD_2": s1,
        "s2_ajuste_sexo_idade": "nao_realizado: sexo e idade ausentes nos metadados do GEO (só 'condition')",
        "s3_permutacao_exata": {"p": p_perm, "n_rearranjos": n_perm},
    }

    # ---- QC ----
    r_rep = [float(np.corrcoef(x[:, i_rep], x[:, j])[0, 1]) for j in range(len(gsm))]
    r_ori = r_rep[i_ori]
    outros = sorted([r for j, r in enumerate(r_rep) if j not in (i_rep, i_ori)], reverse=True)
    r_pares = np.corrcoef(x[:, [gsm.index(g) for g in doadores]].T)
    np.fill_diagonal(r_pares, np.nan)
    out["qc"] = {
        "r_replica_vs_sCJD_2": r_ori,
        "r_replica_vs_outros_max": outros[0],
        "r_replica_vs_outros_mediana": float(np.median(outros)),
        "sCJD_2_e_o_mais_correlacionado": bool(r_ori > outros[0]),
        "r_entre_doadores_max": float(np.nanmax(r_pares)),
        "r_entre_doadores_mediana": float(np.nanmedian(r_pares)),
        "vps35_replica_menos_original_log2": float(v35[i_rep] - v35[i_ori]),
    }
    out["qc"].update(qc_nao_normalizado(gsm, meta, ids, x, sym))
    out["sexo_inferido"] = sexo_inferido(gsm, info, ids, sym, x)

    # ---- por sonda (descritivo + assinatura) ----
    validas = [i for i, pid in enumerate(ids) if sym.get(pid, "")]
    xa = x[validas]
    dif, _, p = welch_vetorizado(xa[:, cjd], xa[:, ctl])
    qv = estat.bh(p)
    passa = (qv < Q_LIM) & (np.abs(dif) >= FC_LIM)
    out["descritivo"] = {"n_sondas_testadas": len(validas), "n_sondas_passam": int(passa.sum())}

    genes = {}
    for k, i in enumerate(validas):
        g = sym[ids[i]]
        d = genes.setdefault(g, {"ez": set(), "passa": []})
        if ez.get(ids[i]):
            d["ez"].add(ez[ids[i]])
        if passa[k]:
            d["passa"].append((float(p[k]), float(dif[k]), float(qv[k])))
    universo = sorted(genes)
    termos = {g: sorted(set().union(*[go.get(e, set()) for e in genes[g]["ez"]]) if genes[g]["ez"] else set())
              for g in universo}
    sub_universo = [g for g in universo if termos[g]]
    passam, conflito, assin = [], [], []
    for g in universo:
        lst = genes[g]["passa"]
        if not lst:
            continue
        sinais = {np.sign(d) for _, d, _ in lst}
        if len(sinais) > 1:
            conflito.append(g)
            continue
        pmin, dmin, qmin = min(lst)
        passam.append((g, dmin, qmin))
        if termos[g]:
            assin.append((g, "up" if dmin > 0 else "down",
                          ";".join(GO_ALVO[t] for t in termos[g]), dmin, qmin))
    out["descritivo"].update({
        "n_genes_universo": len(universo), "n_genes_sub_universo_go": len(sub_universo),
        "n_genes_passam": len(passam), "n_genes_conflito_direcao": len(conflito),
        "genes_conflito_direcao": conflito,
        "n_genes_passam_up": sum(1 for _, d, _ in passam if d > 0),
        "n_genes_passam_down": sum(1 for _, d, _ in passam if d < 0),
    })
    out["assinatura"] = {
        "n_genes": len(assin),
        "n_up": sum(1 for a in assin if a[1] == "up"),
        "n_down": sum(1 for a in assin if a[1] == "down"),
        "por_termo": {nome: sum(1 for a in assin if nome in a[2].split(";")) for nome in GO_ALVO.values()},
    }
    return out, passam, assin


def qc_nao_normalizado(gsm, meta, ids, x, sym):
    """Confere o mapeamento 'SAMPLE n' -> GSM (Spearman) e a detecção das sondas do retrômero."""
    with gzip.open(os.path.join(DADOS, "GSE124571_non-normalized.txt.gz"), "rt", encoding="utf-8") as f:
        cab = f.readline().rstrip("\n").split("\t")
        brutos, det = {}, {}
        for ln in f:
            c = ln.rstrip("\n").split("\t")
            brutos[c[0]] = [float(c[k]) for k in range(1, len(cab), 2)]
            det[c[0]] = [float(c[k]) for k in range(2, len(cab), 2)]
    nomes = [cab[k] for k in range(1, len(cab), 2)]
    desc = [d for d in meta["!Sample_description"][0]]
    desc2 = meta["!Sample_description"][1] if len(meta["!Sample_description"]) > 1 else [""] * len(gsm)
    alvo = [d if d.startswith("SAMPLE") else d2 for d, d2 in zip(desc, desc2)]
    comuns = [i for i, pid in enumerate(ids) if pid in brutos]
    b = np.array([brutos[ids[i]] for i in comuns])

    def rank(m):
        return np.argsort(np.argsort(m, axis=0), axis=0).astype(float)

    rn, rb = rank(x[comuns]), rank(b)
    rho = np.corrcoef(np.hstack([rn, rb]).T)[: len(gsm), len(gsm):]
    melhor = [nomes[int(np.argmax(rho[j]))] for j in range(len(gsm))]
    ok = all(m == a for m, a in zip(melhor, alvo))
    retromero = {}
    for g in [GENE_PRIMARIO] + FAMILIA:
        pid = [p for p in ids if sym.get(p) == g][0]
        retromero[g] = sum(1 for v in det[pid] if v < 0.01)
    return {"mapeamento_SAMPLE_n_para_GSM_confere": ok,
            "spearman_normalizado_vs_bruto_min_diagonal": float(min(rho[j, nomes.index(alvo[j])] for j in range(len(gsm)))),
            "n_sondas_em_comum_bruto": len(comuns),
            "deteccao_p_menor_0_01_em_21_amostras": retromero}


def sexo_inferido(gsm, info, ids, sym, x):
    """Descritivo: escore = média log2 das sondas de genes do Y; corte no maior intervalo.
    Não é metadado e não entra em ajuste (plano: ajuste só com metadado do GEO)."""
    idx = [i for i, p in enumerate(ids) if sym.get(p) in GENES_SEXO]
    esc = x[idx].mean(0)
    ordem = np.sort(esc)
    k = int(np.argmax(np.diff(ordem)))
    corte = float((ordem[k] + ordem[k + 1]) / 2.0)
    sexo = {g: ("M" if esc[j] > corte else "F") for j, g in enumerate(gsm)}
    tab = {}
    for g in gsm:
        if g == REPLICA:
            continue
        chave = f"{info[g]['condicao']}_{sexo[g]}"
        tab[chave] = tab.get(chave, 0) + 1
    return {"genes_Y": GENES_SEXO, "n_sondas": len(idx), "corte_log2": corte,
            "maior_intervalo_log2": float(ordem[k + 1] - ordem[k]),
            "por_amostra": sexo, "escore_Y_log2": {g: float(esc[j]) for j, g in enumerate(gsm)},
            "contagem_doadores": tab,
            "replica_igual_original": sexo[REPLICA] == sexo[ORIGINAL_REPLICA]}


def grava(out, passam, assin):
    os.makedirs(RES, exist_ok=True)
    with open(os.path.join(RES, "genes_criterio_descritivo.tsv"), "w", encoding="utf-8") as f:
        f.write("gene\tdelta_log2\tq_min\n")
        for g, d, q in passam:
            f.write(f"{g}\t{d:.6f}\t{q:.6g}\n")
    texto = "gene\tdirecao\ttermos_go\tdelta_log2\tq_min\n" + "".join(
        f"{g}\t{dr}\t{t}\t{d:.6f}\t{q:.6g}\n" for g, dr, t, d, q in assin)
    caminhos = [os.path.join(BASE, "assinatura_trafego_vesicular.tsv"),
                os.path.join(RES, "assinatura_congelada.tsv")]
    for c in caminhos:
        if os.path.exists(c) and open(c, encoding="utf-8").read() != texto:
            raise SystemExit(f"assinatura congelada já existe e difere: {c} (não reselecionar)")
        with open(c, "w", encoding="utf-8") as f:
            f.write(texto)
    out["assinatura"]["sha256"] = hashlib.sha256(texto.encode("utf-8")).hexdigest()
    with open(os.path.join(RES, "resultados.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, ensure_ascii=False, sort_keys=True)
        f.write("\n")


if __name__ == "__main__":
    o, pa, a = analisa()
    grava(o, pa, a)
    print(json.dumps({k: o[k] for k in ("primario", "familia", "sensibilidades", "qc", "descritivo", "assinatura")},
                     indent=1, ensure_ascii=False, default=str))
    print(json.dumps(o["sexo_inferido"]["contagem_doadores"]))
