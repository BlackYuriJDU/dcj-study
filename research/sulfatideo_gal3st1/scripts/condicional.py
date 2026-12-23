#!/usr/bin/env python3
"""Analise condicional aproximada num locus, para checar o pressuposto de uma unica variante
causal do coloc ABF (PRE_REGISTRO.md, secao de refutacao).

Todos os z sao reorientados para o alelo ALT do painel europeu do 1000 Genomas antes de
condicionar, de modo que o sinal de r e o sinal de z fiquem na mesma convencao:

    z_cond = (z_j - r_jl * z_l) / sqrt(1 - r_jl^2)

Uso: python3 -I condicional.py <arq_a.tsv> <arq_b.tsv> <janela.npz> <pos_lider_b37> <saida.json>
A janela precisa trazer pos, ref, alt e geno (ver ref_janela.py).
"""
import csv, json, sys
import numpy as np

COMP = str.maketrans("ACGT", "TGCA")


def col(d, *nomes):
    for n in nomes:
        if n in d and d[n] not in ("", None):
            return d[n]
    return None


def le(arq):
    """pos -> (z, ea, oa)"""
    z = {}
    with open(arq) as f:
        for d in csv.DictReader(f, delimiter="\t"):
            p = col(d, "pos37", "base_pair_location", "hm_pos")
            b = col(d, "beta", "beta_scjd")
            s = col(d, "standard_error", "se_scjd")
            ea = col(d, "ea", "effect_allele")
            oa = col(d, "oa", "other_allele")
            if None in (p, b, s, ea, oa):
                continue
            try:
                p, b, s = int(p), float(b), float(s)
            except ValueError:
                continue
            if s > 0:
                z[p] = (b / s, ea.upper(), oa.upper())
    return z


def orienta_alt(z, ea, oa, ref, alt):
    """z na convencao do alelo ALT do painel, ou None se os alelos nao casam."""
    if {ea, oa} == {ref, alt}:
        return z if ea == alt else -z
    fe, fo = ea.translate(COMP), oa.translate(COMP)
    if {fe, fo} == {ref, alt}:
        return z if fe == alt else -z
    return None


def main(a, b, janela, lider, saida):
    lider = int(lider)
    za, zb = le(a), le(b)
    r = np.load(janela, allow_pickle=True)
    pos, ref, alt, geno = r["pos"], r["ref"], r["alt"], r["geno"]
    idx = {int(p): i for i, p in enumerate(pos)}
    if lider not in idx:
        print(json.dumps({"erro": "lider ausente no painel"})); return
    il = idx[lider]
    gl = geno[il].astype(np.float64)
    res = {"lider_pos37": lider, "n_painel": int(len(pos))}
    for nome, zz in (("a", za), ("b", zb)):
        if lider not in zz:
            res[f"erro_{nome}"] = "lider ausente no traco"; continue
        zl = orienta_alt(*zz[lider], ref[il], alt[il])
        if zl is None:
            res[f"erro_{nome}"] = "alelos da lider nao casam com o painel"; continue
        res[f"z_lider_alt_{nome}"] = round(zl, 2)
        piores = []
        for p, (z, ea, oa) in zz.items():
            if p == lider or p not in idx:
                continue
            i = idx[p]
            zo = orienta_alt(z, ea, oa, ref[i], alt[i])
            if zo is None:
                continue
            g = geno[i].astype(np.float64)
            m = (g >= 0) & (gl >= 0)
            if m.sum() < 50 or g[m].std() == 0 or gl[m].std() == 0:
                continue
            rr = float(np.corrcoef(g[m], gl[m])[0, 1])
            if rr * rr > 0.99:
                continue
            zc = (zo - rr * zl) / np.sqrt(1 - rr * rr)
            piores.append((abs(zc), p, round(zc, 2), round(rr, 3), round(zo, 2)))
        piores.sort(reverse=True)
        res[f"n_testadas_{nome}"] = len(piores)
        res[f"max_abs_z_cond_{nome}"] = round(piores[0][0], 2) if piores else None
        res[f"top_condicional_{nome}"] = [
            {"pos37": p, "z_cond": zc, "r_com_lider": rr, "z_alt": z0} for _, p, zc, rr, z0 in piores[:6]]
    __import__("pathlib").Path(saida).write_text(json.dumps(res, indent=1) + "\n")
    print(json.dumps({k: v for k, v in res.items() if not k.startswith("top_")}), flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
