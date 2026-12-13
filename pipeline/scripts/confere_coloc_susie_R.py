#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
confere_coloc_susie_R.py — compara a implementação do projeto
(pipeline/lib/susie_rss.py) com uma execução REAL de susieR + coloc.susie
(`coloc_susie_R.R`), em modo estrito (issue #10).

Falha (código 1) se:
  - os MD5 da entrada e do arquivo de LD gravados pelo R não forem os atuais;
  - o número de variantes, de iterações ou de conjuntos credíveis diferir;
  - os índices dos efeitos com conjunto credível, ou seus tamanhos, diferirem;
  - |Δ| relativo do ELBO > 1e-9; |Δ| de V, pureza, cobertura, PIP, lbf por
    variante, PP.H0–H4 de cada par, λ, condmean ou z padronizado > TOL;
  - o conjunto de variantes suspeitas do kriging (logLR > 2 e |z| > 2)
    diferir, ou |Δ logLR| > TOL_LOGLR (o R usa mixsqp e o projeto EM para os
    pesos da mistura; mesmo problema convexo, solução não idêntica).

Uso (na raiz): python pipeline/scripts/confere_coloc_susie_R.py [gene ...]
              python pipeline/scripts/confere_coloc_susie_R.py --sem-kriging
Sem argumentos confere stx6 e kiaa1614.
"""
import csv
import hashlib
import math
import re
import sys
from pathlib import Path

BASE = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(BASE / "pipeline" / "lib"))
sys.path.insert(0, str(BASE / "pipeline" / "scripts"))
import susie_rss as S  # noqa: E402
import coloc_susie_stx6 as M  # noqa: E402

TOL = 1e-6
TOL_LOGLR = 0.05
DATA = BASE / "pipeline" / "data"


def saida_r(gene):
    return DATA / f"{gene}_coloc_susie_R_output.tsv"


def ler_saida_r(caminho):
    texto = Path(caminho).read_text(encoding="utf-8").splitlines()
    cab = texto[0]
    tab = {}
    for r in csv.DictReader(texto[1:], delimiter="\t"):
        d = tab.setdefault((r["traco"], r["quantidade"]), {})
        i = int(r["indice"])
        if i in d:
            _falhar(f"índice repetido na saída do R: {r['traco']}/{r['quantidade']}[{i}]")
        d[i] = float(r["valor"])
    return cab, tab


def _vet(tab, traco, q):
    """Valores na ordem dos índices; exige exatamente 0, 1, …, n−1."""
    d = tab.get((traco, q), {})
    if sorted(d) != list(range(len(d))):
        _falhar(f"índices fora da sequência 0..{len(d) - 1} em {traco}/{q}")
    return [d[i] for i in range(len(d))]


def _md5(p):
    # mesmo instantâneo que M.carregar analisa (lido uma vez por execução)
    return M.md5(p)


def _inteiros(vals, rot):
    """Inteiros exatos: recusa NaN, ±inf e frações (int(0.5) daria 0)."""
    out = []
    for x in vals:
        if not (math.isfinite(x) and float(x).is_integer()):
            _falhar(f"{rot}: valor não inteiro {x!r}")
        out.append(int(x))
    return out


def _escalar_inteiro(tab, traco, q):
    v = _vet(tab, traco, q)
    if len(v) != 1:
        _falhar(f"{traco}/{q}: esperado 1 valor, há {len(v)}")
    return _inteiros(v, f"{traco}/{q}")[0]


def _falhar(msg):
    raise SystemExit(f"[FALHA] {msg}")


def _perto(a, b, tol, rot):
    if len(a) != len(b):
        _falhar(f"{rot}: tamanhos {len(a)} × {len(b)}")
    if not all(math.isfinite(x) for x in list(a) + list(b)):
        _falhar(f"{rot}: valor não finito")
    dmax = max((abs(x - y) for x, y in zip(a, b)), default=0.0)
    if not dmax <= tol:
        _falhar(f"{rot}: |Δ| máx = {dmax:.3g} > {tol:g}")
    return dmax


def conferir(gene, kriging=True):
    """Devolve dict {quantidade: |Δ| máx}; levanta SystemExit em falha."""
    gene_m = gene.upper()
    cab, tab = ler_saida_r(saida_r(gene))
    m_in = re.search(r"input_md5=([0-9a-f]{32})", cab)
    m_ld = re.search(r"ld_md5=([0-9a-f]{32})", cab)
    if not (m_in and m_ld):
        _falhar("cabeçalho do R sem input_md5/ld_md5")
    if m_in.group(1) != _md5(M.ENTRADAS[gene_m]):
        _falhar(f"{gene}: MD5 da entrada não confere com a saída do R")
    if m_ld.group(1) != _md5(M.LD):
        _falhar(f"{gene}: MD5 do arquivo de LD não confere com a saída do R")
    v = M.carregar(gene_m)
    n = int(re.search(r"nsnps=(\d+)", cab).group(1))
    if n != len(v["chaves"]):
        _falhar(f"{gene}: {n} variantes no R × {len(v['chaves'])} no projeto")
    R = S.ld_de_dosagens(v["dos"])
    f1, f2 = M.ajustar(v, R)
    d = {}
    for nome, f, z, nn in (("gwas", f1, v["z1"], M.N_GWAS),
                           ("eqtl", f2, v["z2"], M.N_EQTL)):
        if _escalar_inteiro(tab, nome, "n_cs") != len(f["sets"]["cs"]):
            _falhar(f"{gene}/{nome}: n_cs do R × {len(f['sets']['cs'])} conjuntos")
        if _escalar_inteiro(tab, nome, "niter") != f["niter"]:
            _falhar(f"{gene}/{nome}: iterações R {_vet(tab, nome, 'niter')} × {f['niter']}")
        e_r = _vet(tab, nome, "elbo_final")[0]
        if not (math.isfinite(e_r) and math.isfinite(f["elbo"][-1])) or \
                abs(e_r - f["elbo"][-1]) > 1e-9 * abs(e_r):
            _falhar(f"{gene}/{nome}: ELBO R {e_r} × {f['elbo'][-1]}")
        d[f"{nome}.V"] = _perto(_vet(tab, nome, "V"), f["V"], TOL, f"{gene}/{nome} V")
        # A ordem dos conjuntos é por pureza decrescente; purezas iguais a
        # menos de arredondamento (ex.: 1 e 0,99999999999999978) podem trocar
        # de lugar. Confere-se por índice do efeito, não pela posição.
        idx_r = _inteiros(_vet(tab, nome, "cs_index"), f"{gene}/{nome} cs_index")
        if sorted(idx_r) != sorted(f["sets"]["cs_index"]):
            _falhar(f"{gene}/{nome}: cs_index R {idx_r} × {f['sets']['cs_index']}")
        py = {l: (len(c), p[0], cob) for l, c, p, cob in zip(
            f["sets"]["cs_index"], f["sets"]["cs"], f["sets"]["purity"],
            f["sets"]["coverage"])}
        tam_r = _inteiros(_vet(tab, nome, "cs_tamanho"), f"{gene}/{nome} cs_tamanho")
        if tam_r != [py[l][0] for l in idx_r]:
            _falhar(f"{gene}/{nome}: tamanhos dos conjuntos diferem")
        d[f"{nome}.pureza"] = _perto(_vet(tab, nome, "cs_pureza_min"),
                                     [py[l][1] for l in idx_r], TOL,
                                     f"{gene}/{nome} pureza")
        d[f"{nome}.cobertura"] = _perto(_vet(tab, nome, "cs_cobertura"),
                                        [py[l][2] for l in idx_r], TOL,
                                        f"{gene}/{nome} cobertura")
        d[f"{nome}.pip"] = _perto(_vet(tab, nome, "pip"), f["pip"], TOL,
                                  f"{gene}/{nome} PIP")
        for l in idx_r:
            d[f"{nome}.lbf_L{l}"] = _perto(_vet(tab, nome, f"lbf_L{l}"),
                                           f["lbf_variable"][l], TOL,
                                           f"{gene}/{nome} lbf L{l}")
        if kriging:
            autos = S.autodecomposicao(R)
            dg = M.diagnostico(z, autos, nn)
            d[f"{nome}.lambda"] = _perto(_vet(tab, nome, "lambda_s"), [dg["s"]],
                                         TOL, f"{gene}/{nome} λ")
            k = dg["k"]
            d[f"{nome}.condmean"] = _perto(_vet(tab, nome, "condmean"),
                                           k["condmean"], TOL, f"{gene}/{nome} condmean")
            d[f"{nome}.z_std_diff"] = _perto(_vet(tab, nome, "z_std_diff"),
                                             k["z_std_diff"], TOL,
                                             f"{gene}/{nome} z_std_diff")
            lr_r = _vet(tab, nome, "logLR")
            d[f"{nome}.logLR"] = _perto(lr_r, k["logLR"], TOL_LOGLR,
                                        f"{gene}/{nome} logLR")
            sus_r = [i for i, (lr, zz) in enumerate(zip(lr_r, k["z"]))
                     if lr > 2 and abs(zz) > 2]
            if sus_r != dg["suspeitas"]:
                _falhar(f"{gene}/{nome}: suspeitas R {sus_r} × {dg['suspeitas']}")
    pares = {(r["idx1"], r["idx2"]): r["pp"] for r in M.coloc_pares(f1, f2)}
    i1 = _inteiros(_vet(tab, "coloc", "idx1"), f"{gene} idx1")
    i2 = _inteiros(_vet(tab, "coloc", "idx2"), f"{gene} idx2")
    if len(i1) != len(pares) or len(i2) != len(pares):
        _falhar(f"{gene}: coloc.susie tem {len(i1)}/{len(i2)} índices "
                f"para {len(pares)} pares")
    chaves = list(zip(i1, i2))
    if sorted(chaves) != sorted(pares):
        _falhar(f"{gene}: pares do coloc.susie diferem")
    for h in range(5):
        d[f"coloc.PP.H{h}"] = _perto(_vet(tab, "coloc", f"PP.H{h}"),
                                     [pares[c][h] for c in chaves], TOL,
                                     f"{gene} PP.H{h}")
    return d


def main(argv):
    kriging = "--sem-kriging" not in argv
    genes = [a for a in argv if not a.startswith("--")] or ["stx6", "kiaa1614"]
    for g in genes:
        d = conferir(g, kriging)
        pior = max(d, key=d.get)
        print(f"[OK] {g}: {len(d)} grupos conferidos; maior |Δ| = "
              f"{d[pior]:.3g} ({pior})")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
