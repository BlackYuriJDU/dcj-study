"""Plano F (PLANO_F.md): replicação no Kim-Hellmuth 2017 (monócitos, controle, LPS 90 min, LPS 6 h; n 134).

Ordem: (0) checagens de orientação contra o Fairfax; (F1/F3) coloc.susie com os padrões do §5b
(L 10, cobertura 0,95, pureza 0,5, p12 5e-6) e ABF secundário; (F2) z no líder do GWAS orientado para o alelo
de risco; (F4) interação LPS 90 min − controle no líder (regra |z| ≥ 3 com ρ = 0).
Pós-plano (marcado na saída): a grade de 24 configurações da análise A nos três conjuntos do KH.
Saídas: resultados/f_kh.tsv, f_kh_orientacao.tsv, f_kh_interacao.tsv, f_kh_grade.tsv."""
import math
import sys

import numpy as np

import a_grade_sensibilidade as A
import comum as K

S = K.S
sys.path.insert(0, str(K.RAIZ / "pipeline" / "lib"))
import coloc_abf as C  # noqa: E402

P12 = 5e-6


def sd_y(d):
    """SD da expressão estimado dos EP (como sdY.est do coloc): mediana de EP·√(2n·p(1−p)), 0,05 < p < 0,95,
    p = frequência do ALT no painel EUR. Os efeitos do KH estão na escala não padronizada da expressão."""
    fa = freq_alt(d)
    v = sorted(s * math.sqrt(2 * d["n"] * f * (1 - f)) for s, f in zip(d["se"], fa) if 0.05 < f < 0.95)
    return v[len(v) // 2]


def freq_alt(d):
    m = {}
    for l in (K.AQUI.parent / "dados_kh" / f"eqtl_{d['q']}_stx6.tsv").read_text().splitlines():
        f = l.split("\t")
        m[(int(f[0]) + K.OFFSET_B38_B37, f[1], f[2])] = float(f[7])
    return [m[k] for k in d["chaves"]]
KH = {"KH_ctrl": ("Kim-Hellmuth", "monócito controle", "naive", 134),
      "KH_lps90": ("Kim-Hellmuth", "monócito LPS 90 min", "estimulado", 134),
      "KH_lps6h": ("Kim-Hellmuth", "monócito LPS 6 h", "estimulado", 134)}
K.CONJ.update(KH)
K.DIRS.append(K.AQUI.parent / "dados_kh")
PARES_ORIENT = [("KH_ctrl", "QTD000081"), ("KH_lps90", "QTD000083"), ("KH_lps6h", "QTD000083")]
REPOUSO_FX = 180_994_590
fmt = lambda v: "—" if v is None else f"{v:.3f}"  # noqa: E731


def orientacao():
    linhas = ["conjunto_KH\tconjunto_Fairfax\tn_comuns\tcorrelacao_z\tz_KH_em_180994590\tz_Fairfax_em_180994590"]
    ok = True
    for kh, fx in PARES_ORIENT:
        a, b = K.carregar(kh), K.carregar(fx)
        ia = {k: i for i, k in enumerate(a["chaves"])}
        comuns = [(ia[k], j) for j, k in enumerate(b["chaves"]) if k in ia]
        za = np.array([a["z2"][i] for i, _ in comuns])
        zb = np.array([b["z2"][j] for _, j in comuns])
        r = float(np.corrcoef(za, zb)[0, 1])
        pa = next((a["z2"][i] for i, k in enumerate(a["chaves"]) if k[0] == REPOUSO_FX), None)
        pb = next((b["z2"][j] for j, k in enumerate(b["chaves"]) if k[0] == REPOUSO_FX), None)
        ok &= r > 0
        linhas.append(f"{kh}\t{fx}\t{len(comuns)}\t{r:.3f}\t{fmt(pa)}\t{fmt(pb)}")
    return linhas, ok


def coloc(q):
    d = K.carregar(q)
    i = d["i_lider"]
    risco = 1.0 if d["z1"][i] > 0 else -1.0  # z1 > 0: o ALT é o alelo de risco
    f1 = S.run_susie(d["z1"], d["R"], K.N_GWAS)
    try:
        f2 = S.run_susie(d["z2"], d["R"], d["n"])
        falha = ""
    except ValueError as e:  # susie_rss recusa quando z e LD discordam demais
        f2 = {"sets": {"cs": []}}
        falha = f"SuSiE do eQTL falhou: {e}"
    cc = S.coloc_susie(f1, f2, 1e-4, 1e-4, P12) if not falha else []
    melhor = max(cc, key=lambda r: r["pp"][4]) if cc else None
    cs2 = f2["sets"]["cs"]
    lider_cs = ["sim" if any(d["chaves"][j][0] == K.LIDER for j in c) else "não" for c in cs2]
    topo = [d["chaves"][max(c, key=lambda j: abs(d["z2"][j]))][0] for c in cs2]
    sdy = sd_y(d)
    abf = C.coloc(list(zip(d["bg"], d["sg"])), list(zip(d["be"], d["se"])), "cc", "quant", sdY2=sdy * sdy,
                  priors=(1e-4, 1e-4, P12))["pp"]
    imax = max(range(len(d["z2"])), key=lambda k: abs(d["z2"][k]))
    h4, h3 = (melhor["pp"][4], melhor["pp"][3]) if melhor else (None, None)
    if h4 is not None and h4 >= 0.8:
        veredito = "replica" if q == "KH_lps90" else "colocaliza"
    elif h3 is not None and h3 >= 0.8 and "sim" not in lider_cs:
        veredito = "contradiz (H3)"
    else:
        veredito = "sem resposta" + (f" ({falha})" if falha else "")
    return {"q": q, "n_var": len(d["chaves"]), "z_lider_risco": risco * d["z2"][i],
            "b_lider_risco": risco * d["be"][i], "se_lider": d["se"][i], "sdy": sdy,
            "lider_eqtl": d["chaves"][imax][0], "z_lider_eqtl": d["z2"][imax],
            "r_lideres": d["R"][i][imax], "n_cs_gwas": len(f1["sets"]["cs"]), "n_cs_eqtl": len(cs2),
            "cs_eqtl": ";".join(f"{t}({len(c)},{s})" for t, c, s in zip(topo, cs2, lider_cs)) or "—",
            "h3": h3, "h4": h4, "abf_h3": abf[3], "abf_h4": abf[4], "veredito": veredito}


def main():
    out = K.AQUI / "resultados"
    lo, ok = orientacao()
    (out / "f_kh_orientacao.tsv").write_text("\n".join(lo) + "\n")
    print("\n".join(lo))
    if not ok:
        raise SystemExit("orientação: correlação negativa com o Fairfax; parar e investigar (PLANO_F)")
    rs = [coloc(q) for q in KH]
    cab = ["conjunto", "n_var", "z_eqtl_lider_GWAS_alelo_risco", "lider_eQTL_b37", "z_lider_eQTL", "r_lideres",
           "n_CS_GWAS", "CS_eQTL_topo(tamanho,contem_lider_GWAS)", "susie_PP.H3", "susie_PP.H4", "abf_PP.H3",
           "abf_PP.H4", "veredito_plano"]
    linhas = ["\t".join(cab)] + [
        f"{r['q']} {K.rotulo(r['q'])}\t{r['n_var']}\t{r['z_lider_risco']:.2f}\t{r['lider_eqtl']}\t"
        f"{r['z_lider_eqtl']:.2f}\t{r['r_lideres']:.3f}\t{r['n_cs_gwas']}\t{r['cs_eqtl']}\t{fmt(r['h3'])}\t"
        f"{fmt(r['h4'])}\t{r['abf_h3']:.3f}\t{r['abf_h4']:.3f}\t{r['veredito']}" for r in rs]
    (out / "f_kh.tsv").write_text("\n".join(linhas) + "\n")
    print("\n".join(linhas))
    por = {r["q"]: r for r in rs}
    li = ["contraste\tb_estim\tse_estim\tb_ctrl\tse_ctrl\tz_int_rho0\tz_int_rho0.5\tp_rho0\tregra_|z|>=3\t"
          "sdY_estim\tsdY_ctrl\tz_int_padronizado_rho0(pós-plano)"]
    for q in ("KH_lps90", "KH_lps6h"):
        a, b = por[q], por["KH_ctrl"]
        z0 = K.z_interacao(a["b_lider_risco"], a["se_lider"], b["b_lider_risco"], b["se_lider"], 0.0)
        z5 = K.z_interacao(a["b_lider_risco"], a["se_lider"], b["b_lider_risco"], b["se_lider"], 0.5)
        p0 = math.erfc(abs(z0) / math.sqrt(2))
        li.append(f"{q} − ctrl\t{a['b_lider_risco']:.4f}\t{a['se_lider']:.4f}\t{b['b_lider_risco']:.4f}\t"
                  f"{b['se_lider']:.4f}\t{z0:.2f}\t{z5:.2f}\t{p0:.3g}\t{'passa' if abs(z0) >= 3 else 'não passa'}\t"
                  f"{a['sdy']:.4f}\t{b['sdy']:.4f}\t"
                  f"{K.z_interacao(a['b_lider_risco'] / a['sdy'], a['se_lider'] / a['sdy'], b['b_lider_risco'] / b['sdy'], b['se_lider'] / b['sdy'], 0.0):.2f}")
    (out / "f_kh_interacao.tsv").write_text("\n".join(li) + "\n")
    print("\n".join(li))
    # pós-plano (revisão adversária): o z no líder do GWAS sobra depois de tirar o líder do eQTL de repouso?
    lc = ["conjunto\tz_lider_GWAS_alelo_risco\tcondicionado_em\tr\tz_condicional_alelo_risco\t(pós-plano)"]
    for q in KH:
        d = K.carregar(q)
        i = d["i_lider"]
        j = next(k for k, c in enumerate(d["chaves"]) if c[0] == REPOUSO_FX)
        risco = 1.0 if d["z1"][i] > 0 else -1.0
        zc, rr = K.condicional(d["z2"], d["R"], i, j)
        lc.append(f"{q}\t{risco * d['z2'][i]:.2f}\t{REPOUSO_FX}\t{rr:.3f}\t{risco * zc:.2f}\tpós-plano")
    (out / "f_kh_condicional.tsv").write_text("\n".join(lc) + "\n")
    print("\n".join(lc))
    # pós-plano: grade da análise A
    g = ["conjunto\tPP.H4_min\tPP.H4_max\tconfig_sem_CS\tclasse_plano_A\t(pós-plano)"]
    for q in KH:
        try:
            x = A.rodar(q)
        except ValueError as e:
            g.append(f"{q}\t—\t—\t—\tSuSiE falhou ({e})\tpós-plano")
            continue
        h4 = [v["h4"] for v in x if v["h4"] is not None]
        g.append(f"{q}\t{fmt(min(h4) if h4 else None)}\t{fmt(max(h4) if h4 else None)}\t"
                 f"{sum(v['h4'] is None for v in x)}/24\t{A.classe_plano(x)}\tpós-plano")
    (out / "f_kh_grade.tsv").write_text("\n".join(g) + "\n")
    print("\n".join(g))


if __name__ == "__main__":
    main()
