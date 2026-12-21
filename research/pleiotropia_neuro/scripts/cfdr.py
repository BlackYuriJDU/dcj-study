#!/usr/bin/env python3
"""FDR condicional e conjuntivo (PRE_REGISTRO.md, método principal).

condFDR(sCJD | T) no ponto (p, q) = p · N(q' ≤ q) / N(p' ≤ p, q' ≤ q), com as contagens
feitas nas variantes mantidas por uma iteração da poda aleatória (fora de MHC, 8p23.1,
MAPT e APOE). A estimativa é calculada numa grade de -log10 com passo 0,05, no canto
conservador de cada célula, promediada nas iterações e tornada monótona em p
(mínimo sobre limiares maiores, como num q-valor). conjFDR = max dos dois condFDR.

Uso: python3 -I cfdr.py <harm.tsv.gz> <dir_ref> <dir_poda> <saida_prefixo> [r_descorrelacao]
"""
import gzip, json, sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import norm

PASSO, NB = 0.05, 601
MIN_ESTRATO = 100
EXCL = [("6", 25e6, 35e6), ("8", 7.2e6, 12.5e6), ("17", 43.4e6, 44.9e6), ("19", 44.4e6, 46.5e6)]
CONHECIDOS = {"PRNP": ("20", 4_666_797), "STX6": ("1", 180_961_245), "GAL3ST1": ("22", 30_950_000)}
JANELA_NOVO = 500_000

def le_harm(caminho, r=None):
    d = pd.read_csv(caminho, sep="\t", dtype={"chr": str})
    d = d[d["chr"].str.fullmatch(r"\d+")].reset_index(drop=True)
    if r is not None and r != 0:
        z = (d["z_sec"] - r * d["z_scjd"]) / np.sqrt(1 - r * r)
        d["z_sec"] = z
        d["p_sec"] = 2 * norm.sf(np.abs(z))
    for c in ("p_scjd", "p_sec"):
        d[c] = d[c].clip(lower=1e-300)
    exc = np.zeros(len(d), bool)
    for c, a, b in EXCL:
        exc |= (d["chr"].values == c) & (d["pos37"].values >= a) & (d["pos37"].values <= b)
    d["excluida"] = exc
    return d

def conjuntos_podados(d, dref, dpoda):
    """Para cada iteração, os índices de d mantidos pela poda e fora das regiões excluídas."""
    idx_por_rs = pd.Series(np.arange(len(d)), index=d["rsid"].values)
    idx_por_rs = idx_por_rs[~idx_por_rs.index.duplicated()]
    por_it = None
    for ch in range(1, 23):
        ref = np.load(Path(dref) / f"chr{ch}.npz")
        bits = np.load(Path(dpoda) / f"poda_chr{ch}.npy")
        keep = np.unpackbits(bits, axis=1, count=len(ref["rsid"])).astype(bool)
        hit = idx_por_rs.reindex(ref["rsid"]).values
        ok = ~np.isnan(hit)
        hit = hit.astype(float)
        if por_it is None:
            por_it = [[] for _ in range(keep.shape[0])]
        for k in range(keep.shape[0]):
            sel = hit[keep[k] & ok].astype(np.int64)
            sel = sel[~d["excluida"].values[sel]]
            por_it[k].append(sel)
    return [np.concatenate(x) for x in por_it]

def bins(p):
    return np.minimum((-np.log10(p) / PASSO).astype(np.int64), NB - 1)

def grade_fdr(bp, bq, conjuntos):
    """Grade média de condFDR(primário | secundário): eixo 0 = bin do p primário."""
    acc = np.zeros((NB, NB))
    p_borda = 10 ** (-np.arange(NB) * PASSO)
    for s in conjuntos:
        H = np.zeros((NB, NB))
        np.add.at(H, (bp[s], bq[s]), 1)
        C = H[::-1, ::-1].cumsum(0).cumsum(1)[::-1, ::-1]   # p' <= p e q' <= q
        Nq = C[0, :]                                       # q' <= q
        with np.errstate(divide="ignore", invalid="ignore"):
            # max(C, 1): a própria variante satisfaz p' <= p e q' <= q, mesmo quando a poda
            # não a manteve; sem isso, células extremas sem variantes podadas davam F = 1.
            F = p_borda[:, None] * Nq[None, :] / np.maximum(C, 1.0)
        F[~np.isfinite(F)] = 1.0
        # Estratos de q com menos de MIN_ESTRATO variantes podadas não têm estimativa
        # estável (com Nq = 0 a fórmula dava F = 0): usam a coluna do estrato mais
        # extremo que ainda tem MIN_ESTRATO variantes (emenda 2 em EMENDAS.md).
        validos = np.nonzero(Nq >= MIN_ESTRATO)[0]
        bmax = validos[-1] if len(validos) else 0
        F[:, bmax + 1:] = F[:, [bmax]]
        acc += np.minimum(F, 1.0)
    F = acc / len(conjuntos)
    return np.minimum.accumulate(F, axis=0)

def cfdr(d, conjuntos):
    bs, bt = bins(d["p_scjd"].values), bins(d["p_sec"].values)
    Fs = grade_fdr(bs, bt, conjuntos)
    Ft = grade_fdr(bt, bs, conjuntos)
    d = d.copy()
    d["condFDR_scjd"] = Fs[bs, bt]
    d["condFDR_sec"] = Ft[bt, bs]
    d["conjFDR"] = np.maximum(d["condFDR_scjd"], d["condFDR_sec"])
    return d

def perto_de_conhecido(ch, pos):
    for nome, (c, x) in CONHECIDOS.items():
        if ch == c and abs(pos - x) <= JANELA_NOVO:
            return nome
    return ""

def agrupa(d, col, limiar, dref, cache):
    """Agrupamento por LD (r² < 0,1 em 500 kb) entre as variantes com col < limiar.
    Processa um cromossomo por vez para caber na memória."""
    c = d[d[col] < limiar].sort_values([col, "p_scjd"]).copy()
    leads = []
    for ch, sub in c.groupby("chr", sort=False):
        r = np.load(Path(dref) / f"chr{ch}.npz")
        ix = dict(zip(r["rsid"], range(len(r["rsid"]))))
        g = r["geno"].astype(np.float32)
        g = (g - g.mean(1, keepdims=True)) / g.std(1, keepdims=True)
        usados = set()
        for i, row in sub.iterrows():
            if i in usados:
                continue
            leads.append(i)
            usados.add(i)
            a = ix.get(row["rsid"])
            mesmo = sub[(sub["pos37"] - row["pos37"]).abs() <= 500_000]
            for j, o in mesmo.iterrows():
                if j in usados:
                    continue
                b = ix.get(o["rsid"])
                if a is not None and b is not None:
                    if float(np.dot(g[a], g[b]) / g.shape[1]) ** 2 >= 0.1:
                        usados.add(j)
                elif abs(o["pos37"] - row["pos37"]) <= 250_000:
                    usados.add(j)
        del g
    out = d.loc[leads].copy().sort_values(col)
    out["perto_de"] = [perto_de_conhecido(a, b) for a, b in zip(out["chr"], out["pos37"])]
    out["novo"] = (out["perto_de"] == "") & (out["p_scjd"] >= 5e-8)
    return out

def main(harm, dref, dpoda, prefixo, r=None):
    r = float(r) if r is not None else None
    d = le_harm(harm, r)
    conj = conjuntos_podados(d, dref, dpoda)
    d = cfdr(d, conj)
    cache = {}
    res = {"harm": str(harm), "r_descorrelacao": r, "variantes": int(len(d)),
           "variantes_por_iteracao_media": float(np.mean([len(s) for s in conj]))}
    tabs = {}
    for nome, col, lim in [("cond_forte", "condFDR_scjd", 0.01 / 6), ("cond_fraco", "condFDR_scjd", 0.01), ("conj", "conjFDR", 0.05)]:
        t = agrupa(d, col, lim, dref, cache)
        tabs[nome] = t
        res[nome] = {"loci": int(len(t)), "novos": int(t["novo"].sum()) if nome != "conj" else None}
    cols = ["rsid", "chr", "pos37", "p_scjd", "p_sec", "z_scjd", "z_sec", "condFDR_scjd", "condFDR_sec", "conjFDR", "excluida", "perto_de", "novo"]
    with open(f"{prefixo}_loci.tsv", "w") as f:
        for nome, t in tabs.items():
            t = t.assign(criterio=nome)[["criterio"] + cols]
            t.to_csv(f, sep="\t", index=False, header=(nome == "cond_forte"))
    d[["rsid", "chr", "pos37", "condFDR_scjd", "condFDR_sec", "conjFDR"]].to_csv(f"{prefixo}_cfdr.tsv.gz", sep="\t", index=False, float_format="%.4g")
    Path(f"{prefixo}_resumo.json").write_text(json.dumps(res, indent=1))
    print(json.dumps(res), flush=True)

if __name__ == "__main__":
    main(*sys.argv[1:])
