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
- 2º sinal detectado (desfecho principal): um conjunto credível contém a
  líder e OUTRO conjunto contém a variante simulada (sem a líder). Quando
  o 2º sinal é forte, o SuSiE às vezes perde o conjunto da líder e só
  recupera a variante simulada: isso não mostra dois sinais e é contado à
  parte ("variante recuperada"). Falso 2º sinal (t = 0): ≥ 2 conjuntos.
  (O prompt 3 e a primeira versão deste script contavam só a variante
  recuperada; o CodeRabbit apontou a diferença no PR #28.)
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
import os
import sys
import tempfile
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
# Execuções com --nsim diferente do perfil canônico (200) não substituem os
# arquivos versionados: vão para este diretório (ignorado pelo git).
EXPERIMENTAL = REPORTS / "poder_experimental"
TS = (0, 3, 4, 5, 6)
CONDICOES = ("painel", "bootstrap")
R2_MAX = 0.2
CAMPOS = ("condicao", "t", "rep", "var_2o", "r2_com_lider", "n_cs",
          "lider_em_cs", "variante_recuperada", "segundo_detectado",
          "convergiu")
# Contagens do Claude Science (às cegas, em R, 200 repetições por cenário;
# p3_simulacoes_individuais.csv do pacote 03): (2º sinal com a líder em
# outro conjunto, variante recuperada em qualquer conjunto sem a líder).
# t = 0: falsos 2º sinais (≥ 2 conjuntos).
CLAUDE_SCIENCE = {
    ("painel", 0): (0, 0), ("painel", 3): (37, 38), ("painel", 4): (67, 75),
    ("painel", 5): (111, 120), ("painel", 6): (149, 168),
    ("bootstrap", 0): (1, 1), ("bootstrap", 3): (29, 30),
    ("bootstrap", 4): (74, 79), ("bootstrap", 5): (114, 129),
    ("bootstrap", 6): (153, 163)}
NSIM_CLAUDE_SCIENCE = 200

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


def _init(estado=None):
    """Sem argumento, lê as entradas; com `estado`, usa o instantâneo que o
    processo pai leu uma vez (todas as simulações e o relatório usam a mesma
    geração do painel de LD)."""
    _G.update(_preparar() if estado is None else estado)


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
    lider_em_cs = any(lider in c for c in cs)
    recuperada = j is not None and any(j in c and lider not in c for c in cs)
    return {"condicao": cond, "t": t, "rep": rep,
            "var_2o": "" if j is None else "%d_%s_%s" % _G["v"]["chaves"][j],
            "r2_com_lider": "" if j is None else f"{R[lider, j] ** 2:.4f}",
            "n_cs": len(cs),
            "lider_em_cs": int(lider_em_cs),
            "variante_recuperada": "" if j is None else int(recuperada),
            "segundo_detectado": "" if j is None else
            int(recuperada and lider_em_cs),
            "convergiu": int(bool(f["converged"]))}


def ic_exato(x, n, a=0.05):
    lo = 0.0 if x == 0 else _beta.ppf(a / 2, x, n - x + 1)
    hi = 1.0 if x == n else _beta.ppf(1 - a / 2, x + 1, n - x)
    return lo, hi


def resumir(linhas):
    """[(cond, t, n, x, taxa, lo, hi, recuperada, frac_lider)] na ordem de
    CONDICOES × TS. x = 2º sinal com a líder em outro conjunto (t > 0) ou
    falsos 2º sinais (t = 0); recuperada = variante simulada em algum
    conjunto sem a líder, com ou sem o conjunto da líder."""
    out = []
    for cond in CONDICOES:
        for t in TS:
            g = [r for r in linhas if r["condicao"] == cond and int(r["t"]) == t]
            if not g:
                continue
            n = len(g)
            if t == 0:
                x = rec = sum(int(r["n_cs"]) >= 2 for r in g)
            else:
                x = sum(int(r["segundo_detectado"]) == 1 for r in g)
                rec = sum(int(r["variante_recuperada"]) == 1 for r in g)
            lo, hi = ic_exato(x, n)
            out.append((cond, t, n, x, x / n, lo, hi, rec,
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


def _pct(x):
    return f"{100 * x:.0f}%"


def comparar_claude_science(res, nsim):
    """Linhas de leitura que comparam com o Claude Science; só fazem sentido
    com o mesmo número de repetições (200). Sobreposição dos IC 95% exatos,
    calculada, não suposta."""
    if nsim != NSIM_CLAUDE_SCIENCE:
        return [f"- Conferência independente: não comparada aqui ({nsim} "
                f"repetições; o Claude Science rodou {NSIM_CLAUDE_SCIENCE})."]
    sem = []
    for cond, t, n, x, tx, lo, hi, rec, fl in res:
        xc = CLAUDE_SCIENCE[(cond, t)][0]
        lo2, hi2 = ic_exato(xc, NSIM_CLAUDE_SCIENCE)
        if hi < lo2 or hi2 < lo:
            sem.append(f"{cond}, z = {t}")
    cs = {k: v[0] / NSIM_CLAUDE_SCIENCE for k, v in CLAUDE_SCIENCE.items()}
    txt = ("- Conferência independente: o Claude Science, às cegas e em R "
           "(susieR, outra implementação e outras sementes), com o mesmo "
           "desenho e o desfecho principal recontado das suas simulações "
           "individuais, deu " + " / ".join(_p(cs[("painel", t)]) for t in TS[1:])
           + " (painel) e " + " / ".join(_p(cs[("bootstrap", t)]) for t in TS[1:])
           + f" (bootstrap), com falsos 2º sinais "
           f"{CLAUDE_SCIENCE[('painel', 0)][0]}/{NSIM_CLAUDE_SCIENCE} e "
           f"{CLAUDE_SCIENCE[('bootstrap', 0)][0]}/{NSIM_CLAUDE_SCIENCE}. ")
    txt += ("Os IC 95% exatos se sobrepõem em todos os cenários."
            if not sem else "Os IC 95% NÃO se sobrepõem em: " + "; ".join(sem) + ".")
    return [txt]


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
         "- **2º sinal detectado**: um conjunto credível contém a líder e "
         "outro contém a variante simulada. **Variante recuperada**: algum "
         "conjunto sem a líder contém a variante simulada, mesmo que o "
         "conjunto da líder tenha sumido (isso não mostra dois sinais). "
         "Falso 2º sinal (t = 0): ≥ 2 conjuntos credíveis.", "",
         "| LD no ajuste | z marginal esperado do 2º sinal | n | 2º sinal "
         "detectado | taxa | IC 95% (exato) | variante recuperada "
         "| líder em algum conjunto |",
         "|---|---|---|---|---|---|---|---|"]
    for cond, t, n, x, tx, lo, hi, rec, fl in res:
        rot = "0 (só 1 sinal: falso 2º)" if t == 0 else str(t)
        L.append(f"| {'painel' if cond == 'painel' else 'bootstrap das 503'} "
                 f"| {rot} | {n} | {x} | {_p(tx)} | {_p(lo)}–{_p(hi)} "
                 f"| {'—' if t == 0 else _p(rec / n)} | {_p(fl)} |")
    L += ["", "### Poder por r² entre o 2º sinal e a líder (LD do painel)", "",
          "| z | faixa de r² | n | poder |", "|---|---|---|---|"]
    for t, rot, n, pw in por_r2(linhas):
        L.append(f"| {t} | {rot} | {n} | {_p(pw)} |")
    pw = {(c, t): tx for c, t, n, x, tx, lo, hi, rec, fl in res}
    cont = {(c, t): f"{x}/{n}" for c, t, n, x, tx, lo, hi, rec, fl in res}
    falha = {t: 1 - pw[("painel", t)] for t in TS[1:]}
    L += ["", "## Leitura", "",
          "- Com LD do painel, o poder é "
          + ", ".join(f"{_p(pw[('painel', t)])} com z = {t}" for t in TS[1:])
          + " (bootstrap: "
          + ", ".join(_p(pw[("bootstrap", t)]) for t in TS[1:])
          + "). Não ver um 2º sinal **não exclui** um sinal secundário: com "
          f"z = 4 ele escapa em {_pct(falha[4])} das vezes, com z = 5 em "
          f"{_pct(falha[5])} e com z = 6 ainda em {_pct(falha[6])}.",
          f"- Falsos 2º sinais com um único sinal real: "
          f"{cont[('painel', 0)]} (painel) e {cont[('bootstrap', 0)]} "
          "(bootstrap). O bootstrap reamostra as mesmas 503 pessoas e "
          "subestima a diferença real entre o painel e a amostra do GWAS; a "
          "taxa real de falsos sinais tende a ser maior.",
          "- O que isto não mostra: o poder é para este locus, este LD e este "
          "n; um 2º sinal com r² ≥ 0,2 com a líder não foi simulado. A "
          "colocalização de STX6 (H4 = 0,96) diz respeito ao sinal "
          "principal; um 2º sinal fraco não detectado não entraria no "
          "coloc.susie."]
    L += comparar_claude_science(res, nsim) + [""]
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
    if a.nsim < 1 or a.proc < 1:
        ap.error("--nsim e --proc devem ser ≥ 1")
    tarefas = [(c, t, i) for c in CONDICOES for t in TS for i in range(1, a.nsim + 1)]
    estado = _preparar()
    with Pool(a.proc, initializer=_init, initargs=(estado,)) as pool:
        linhas = pool.map(simular, tarefas, chunksize=4)
    global SAIDA_MD
    final_md, final_tsv = SAIDA_MD, SAIDA_TSV
    if a.nsim != NSIM_CLAUDE_SCIENCE:
        final_md = EXPERIMENTAL / final_md.name
        final_tsv = EXPERIMENTAL / final_tsv.name
    # TSV e relatório são montados num diretório temporário desta execução e
    # promovidos por dois os.replace seguidos. Uma falha antes da promoção não
    # toca os arquivos publicados; uma interrupção entre as duas trocas (janela
    # de microssegundos) pode deixar TSV novo com relatório velho até a
    # próxima execução bem-sucedida, e o teste de relatório × TSV acusa isso.
    final_md.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=final_md.parent, prefix=".poder.") as tmp:
        tsv = Path(tmp) / final_tsv.name
        with tsv.open("w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, CAMPOS, delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(linhas)
        linhas = ler_tsv(tsv)
        _init(estado)
        SAIDA_MD = Path(tmp) / final_md.name
        try:
            escrever_md(linhas, a.nsim)
        finally:
            md_tmp, SAIDA_MD = SAIDA_MD, final_md
        os.replace(tsv, final_tsv)
        os.replace(md_tmp, final_md)
    for r in resumir(linhas):
        print(r)
    print(f"gravado {final_md}")


if __name__ == "__main__":
    main()
