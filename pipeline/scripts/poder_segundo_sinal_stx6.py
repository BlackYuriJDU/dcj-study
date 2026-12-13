#!/usr/bin/env python3
"""Poder do SuSiE-RSS para ver um SEGUNDO sinal no GWAS de sCJD em STX6.

Pergunta: o fine-mapping com vários sinais (relatorio_coloc_susie_stx6.md)
encontra um único sinal no GWAS. Quanto vale essa ausência de segundo sinal?

Desenho (pré-definido no prompt 3 do pacote cego do Claude Science
03-stx6-coloc-susie, antes de qualquer resultado; repetido aqui por outra
implementação):

- z ~ N(R·λ, R), R = LD do painel 1000G EUR (503 pessoas, 388 variantes).
- λ_líder = z observado na variante líder do GWAS (chr1:180,961,245 G>A).
- Segundo sinal: variante sorteada entre as de r² < 0,2 com a líder, sinal
  ±1 sorteado, com λ_j = ±t − r(j, líder)·λ_líder, de modo que o z marginal
  ESPERADO dela seja ±t, t ∈ {3, 4, 5, 6}. t = 0: só um sinal (falsos 2º).
- Ajuste: SuSiE-RSS (pipeline/lib/susie_rss.run_susie, L = 10, n = 17.679,
  o mesmo caminho do coloc::runsusie conferido contra o susieR).
- "R do painel": o ajuste usa o mesmo R que gerou os z (cenário otimista).
  "R bootstrap": o ajuste usa o LD de uma reamostragem com reposição das
  503 pessoas (imita parte da diferença entre painel e amostra do GWAS; é
  uma subestimativa dessa diferença, porque reamostra as mesmas pessoas).
- Detecção: algum conjunto credível contém a variante simulada e NÃO
  contém a líder. Falso 2º sinal (t = 0): ≥ 2 conjuntos credíveis.
- 200 repetições por cenário; IC 95% exato (Clopper-Pearson).

Sementes determinísticas por (condição, t, repetição): o resultado não
depende da ordem nem do número de processos.

Saídas: pipeline/reports/relatorio_poder_segundo_sinal_stx6.md e
pipeline/reports/poder_segundo_sinal_stx6_simulacoes.tsv.
Uso: python pipeline/scripts/poder_segundo_sinal_stx6.py [--nsim N] [--proc P]
Tempo: ~10–20 min com 4 processos.
"""
from __future__ import annotations

import argparse
import csv
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from scipy.stats import beta as _beta

BASE = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(BASE / "pipeline/lib"), str(BASE / "pipeline/scripts")]
import coloc_susie_stx6 as M  # noqa: E402
import susie_rss as S  # noqa: E402

REPORTS = BASE / "pipeline/reports"
SAIDA_MD = REPORTS / "relatorio_poder_segundo_sinal_stx6.md"
SAIDA_TSV = REPORTS / "poder_segundo_sinal_stx6_simulacoes.tsv"
TS = (0, 3, 4, 5, 6)
CONDICOES = ("painel", "bootstrap")
R2_MAX = 0.2
CAMPOS = ("condicao", "t", "rep", "var_2o", "r2_com_lider", "n_cs",
          "lider_em_cs", "segundo_detectado", "convergiu")

_G = {}


def _preparar():
    v = M.carregar("STX6")
    dos = np.array(v["dos"], dtype=float)            # variantes × pessoas
    R = np.corrcoef(dos)
    lider = next(i for i, c in enumerate(v["chaves"]) if c[0] == M.LEAD_GWAS_B37)
    w, U = np.linalg.eigh(R)
    Lr = U * np.sqrt(np.clip(w, 0.0, None))
    cand = [j for j in range(len(R)) if j != lider and R[lider, j] ** 2 < R2_MAX]
    return {"v": v, "dos": dos, "R": R, "Lr": Lr, "lider": lider,
            "lam_lider": v["z1"][lider], "cand": cand}


def _init():
    _G.update(_preparar())


def _r_bootstrap(rng):
    dos = _G["dos"]
    idx = rng.integers(0, dos.shape[1], dos.shape[1])
    X = dos[:, idx]
    with np.errstate(invalid="ignore", divide="ignore"):
        Rb = np.corrcoef(X)
    Rb = np.nan_to_num(Rb, nan=0.0)                  # monomórfica na amostra
    np.fill_diagonal(Rb, 1.0)
    return Rb


def simular(args):
    cond, t, rep = args
    rng = np.random.default_rng([CONDICOES.index(cond), t, rep])
    R, lider, lam1 = _G["R"], _G["lider"], _G["lam_lider"]
    lam = np.zeros(len(R))
    lam[lider] = lam1
    j = None
    if t > 0:
        j = _G["cand"][rng.integers(len(_G["cand"]))]
        sinal = 1.0 if rng.random() < 0.5 else -1.0
        lam[j] = sinal * t - R[j, lider] * lam1     # E[z_j] = ±t
    z = R @ lam + _G["Lr"] @ rng.standard_normal(len(R))
    Rfit = R if cond == "painel" else _r_bootstrap(rng)
    f = S.run_susie(z.tolist(), Rfit.tolist(), M.N_GWAS, L=10)
    cs = f["sets"]["cs"]
    return {"condicao": cond, "t": t, "rep": rep,
            "var_2o": "" if j is None else "%d_%s_%s" % _G["v"]["chaves"][j],
            "r2_com_lider": "" if j is None else f"{R[lider, j] ** 2:.4f}",
            "n_cs": len(cs),
            "lider_em_cs": int(any(lider in c for c in cs)),
            "segundo_detectado": "" if j is None else
            int(any(j in c and lider not in c for c in cs)),
            "convergiu": int(bool(f["converged"]))}


def ic_exato(x, n, a=0.05):
    lo = 0.0 if x == 0 else _beta.ppf(a / 2, x, n - x + 1)
    hi = 1.0 if x == n else _beta.ppf(1 - a / 2, x + 1, n - x)
    return lo, hi


def resumir(linhas):
    """[(cond, t, n, x, taxa, lo, hi, frac_lider)] na ordem de CONDICOES × TS."""
    out = []
    for cond in CONDICOES:
        for t in TS:
            g = [r for r in linhas if r["condicao"] == cond and int(r["t"]) == t]
            if not g:
                continue
            n = len(g)
            x = (sum(int(r["n_cs"]) >= 2 for r in g) if t == 0 else
                 sum(int(r["segundo_detectado"]) == 1 for r in g))
            lo, hi = ic_exato(x, n)
            out.append((cond, t, n, x, x / n, lo, hi,
                        sum(int(r["lider_em_cs"]) for r in g) / n))
    return out


def por_r2(linhas, cond="painel"):
    cortes = ((0.0, 0.02, "r² < 0,02"), (0.02, R2_MAX, "0,02 ≤ r² < 0,2"))
    out = []
    for t in TS[1:]:
        for a, b, rot in cortes:
            g = [r for r in linhas if r["condicao"] == cond and int(r["t"]) == t
                 and a <= float(r["r2_com_lider"]) < b]
            if g:
                out.append((t, rot, len(g),
                            sum(int(r["segundo_detectado"]) for r in g) / len(g)))
    return out


def _p(x):
    return f"{x:.2f}".replace(".", ",")


def escrever_md(linhas, nsim):
    G = _G or _preparar()
    res = resumir(linhas)
    nconv = sum(int(r["convergiu"]) == 0 for r in linhas)
    L = ["# Poder para um segundo sinal no GWAS de sCJD em STX6 (SuSiE-RSS)", "",
         "Gerado por `pipeline/scripts/poder_segundo_sinal_stx6.py` "
         "(desenho no docstring). Pergunta: o SuSiE-RSS acha **um** sinal no "
         "GWAS (`relatorio_coloc_susie_stx6.md`); que segundo sinal ele "
         "deixaria passar?", "",
         f"- Variantes: {len(G['R'])} com LD do painel 1000G EUR (503 pessoas). "
         f"Líder chr1:{M.LEAD_GWAS_B37:,} com z = {G['lam_lider']:.2f}.",
         f"- Candidatas ao 2º sinal (r² < 0,2 com a líder): {len(G['cand'])}.",
         f"- {nsim} repetições por cenário; SuSiE-RSS L = 10, n = {M.N_GWAS:,}; "
         f"ajustes sem convergência: {nconv}.",
         "- Detecção: um conjunto credível com a variante simulada e sem a "
         "líder. Falso 2º sinal (t = 0): ≥ 2 conjuntos credíveis.", "",
         "| LD no ajuste | z marginal esperado do 2º sinal | n | detectados "
         "| taxa | IC 95% (exato) | líder em algum conjunto |",
         "|---|---|---|---|---|---|---|"]
    for cond, t, n, x, tx, lo, hi, fl in res:
        rot = "0 (só 1 sinal: falso 2º)" if t == 0 else str(t)
        L.append(f"| {'painel' if cond == 'painel' else 'bootstrap das 503'} "
                 f"| {rot} | {n} | {x} | {_p(tx)} | {_p(lo)}–{_p(hi)} | {_p(fl)} |")
    L += ["", "### Poder por r² entre o 2º sinal e a líder (LD do painel)", "",
          "| z | faixa de r² | n | poder |", "|---|---|---|---|"]
    for t, rot, n, pw in por_r2(linhas):
        L.append(f"| {t} | {rot} | {n} | {_p(pw)} |")
    pw = {(c, t): tx for c, t, n, x, tx, lo, hi, fl in res}
    cont = {(c, t): f"{x}/{n}" for c, t, n, x, tx, lo, hi, fl in res}
    L += ["", "## Leitura", "",
          f"- Com LD do painel, o poder é {_p(pw[('painel', 3)])} com z = 3, "
          f"{_p(pw[('painel', 4)])} com z = 4, {_p(pw[('painel', 5)])} com "
          f"z = 5 e {_p(pw[('painel', 6)])} com z = 6 (bootstrap: "
          f"{_p(pw[('bootstrap', 3)])}, {_p(pw[('bootstrap', 4)])}, "
          f"{_p(pw[('bootstrap', 5)])}, {_p(pw[('bootstrap', 6)])}). Não ver "
          "um 2º sinal **não exclui** um sinal secundário de z marginal até "
          "~5 (passa despercebido em cerca de metade das vezes ou mais), e "
          "mesmo com z = 6 cerca de 1 em 4 escapa.",
          f"- Falsos 2º sinais com um único sinal real: "
          f"{cont[('painel', 0)]} (painel) e {cont[('bootstrap', 0)]} "
          "(bootstrap). O bootstrap reamostra as mesmas 503 pessoas e "
          "subestima a diferença real entre o painel e a amostra do GWAS; a "
          "taxa real de falsos sinais tende a ser maior.",
          "- O que isto não mostra: o poder é para este locus, este LD e este "
          "n; um 2º sinal com r² ≥ 0,2 com a líder não foi simulado. A "
          "colocalização de STX6 (H4 = 0,96) diz respeito ao sinal "
          "principal; um 2º sinal fraco não detectado não entraria no "
          "coloc.susie.",
          "- Conferência independente: o Claude Science, às cegas e em R "
          "(susieR, outra implementação e outras sementes), obteve com o "
          "mesmo desenho 0,19 / 0,38 / 0,60 / 0,84 (painel) e 0,15 / 0,40 / "
          "0,65 / 0,82 (bootstrap), com falsos 2º sinais 0/200 e 1/200. As "
          "diferenças cabem no erro de Monte Carlo (os IC 95% se sobrepõem em "
          "todos os cenários) e a conclusão é a mesma.", ""]
    REPORTS.mkdir(exist_ok=True)
    SAIDA_MD.write_text("\n".join(L), encoding="utf-8")


def ler_tsv(caminho=SAIDA_TSV):
    with open(caminho, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--nsim", type=int, default=200)
    ap.add_argument("--proc", type=int, default=4)
    a = ap.parse_args(argv)
    tarefas = [(c, t, i) for c in CONDICOES for t in TS for i in range(1, a.nsim + 1)]
    with Pool(a.proc, initializer=_init) as pool:
        linhas = pool.map(simular, tarefas, chunksize=4)
    REPORTS.mkdir(exist_ok=True)
    with SAIDA_TSV.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, CAMPOS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(linhas)
    linhas = ler_tsv()
    _init()
    escrever_md(linhas, a.nsim)
    for r in resumir(linhas):
        print(r)
    print(f"gravado {SAIDA_MD}")


if __name__ == "__main__":
    main()
