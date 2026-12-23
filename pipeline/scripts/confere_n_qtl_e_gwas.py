#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
confere_n_qtl_e_gwas.py — Duas conferências dos dados de entrada que não mudam
o resultado principal, mas precisavam ser medidas e registradas.

1. Tamanho amostral real dos caches de eQTL (planejado como C1 na onda 2).
   O eQTL Catalogue publica a MAF de cada variante calculada nos próprios
   indivíduos do conjunto, ou seja MAF = k/(2n) com k inteiro. O menor n que
   torna (quase) todas as MAFs múltiplos de 1/(2n) é a estimativa do n que gerou o arquivo.
   Comparamos com o n da metadata r8 (coluna n_amostras da proveniência).
   Para os dois GTEx, a metadata r8 diz "GTEx_v10" com 268 e 263, mas os
   arquivos no FTP com esses IDs são os do release 7 (GTEx v8: 175 e 209). A meta do STX6 é refeita com esses n.
   O n só entra no sdY estimado e no ρ máximo do cenário GLS de doadores em
   comum; o fator de Bayes principal (sdY = 1) não depende de n.

2. Consistência interna do arquivo do GWAS (GCST90001389).
   a) β/EP × p_value × OR/IC95%, no genoma inteiro;
   b) effect_allele_frequency × frequência EUR do 1000 Genomes na janela do
      STX6, com teste de sinal por LD contra o líder (a orientação de β pode
      estar certa mesmo com a coluna de frequência sendo MAF).
   O pipeline usa β e EP (harmoniza.py), nunca OR/IC nem EAF para orientar.

Saída: pipeline/reports/relatorio_conferencia_n_qtl_gwas.md
"""
import datetime
import gzip
import math
import sys
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
RAIZ = BASE.parent
sys.path.insert(0, str(BASE / "lib"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import fontes_qtl as F  # noqa: E402
from gwas_fonte import carregar_regiao, exigir_gwas  # noqa: E402
from harmoniza import p_de_z  # noqa: E402

REPORTS = BASE / "reports"
PAINEL = (RAIZ / "verificacao" / "03-stx6-coloc-susie" / "dados"
          / "eur_1000g_dosagens.tsv.gz")
LEAD_B37 = 180_961_245
N_MIN, N_MAX = 50, 1500
PASSO_AMOSTRA_Z = 100      # 1 a cada 100 linhas para a comparação de z


# ---------------------------------------------------------------- parte 1 --
def ajuste_granularidade(mafs, n, tol=1e-6):
    """Fração das MAFs (0 < MAF ≤ 0,5) que são k/(2n) com k inteiro, dada a
    precisão de arredondamento `tol` da MAF publicada."""
    validas = [m for m in mafs if 0.0 < m <= 0.5]
    if not validas:
        raise ValueError("sem MAFs válidas")
    dois_n = 2 * n
    ok = sum(1 for m in validas
             if abs(m * dois_n - round(m * dois_n)) <= dois_n * tol + 1e-9)
    return ok / len(validas)


def inferir_n(mafs, n_min=N_MIN, n_max=N_MAX, folga=0.005):
    """(n, ajuste): o MENOR n cujo ajuste fica a `folga` do melhor. O menor,
    porque se n serve, 2n também serve (k/(2n) = 2k/(4n))."""
    ajustes = {n: ajuste_granularidade(mafs, n) for n in range(n_min, n_max + 1)}
    melhor = max(ajustes.values())
    n = min(k for k, a in ajustes.items() if a >= melhor - folga)
    return n, ajustes[n]


def conferir_n():
    linhas = []
    for gene in ("STX6", "KIAA1614"):
        for reg in F.datasets("ge", gene):
            mafs = [v[7] for v in F.ler_eqtl(reg)]
            n_inf, aj = inferir_n(mafs)
            linhas.append({"gene": gene, "dataset_id": reg["dataset_id"],
                           "rotulo": reg["rotulo"], "n_meta": reg["n_amostras"],
                           "aj_meta": ajuste_granularidade(mafs, reg["n_amostras"]),
                           "n_inf": n_inf, "aj_inf": aj, "mafs": len(mafs)})
    return linhas


def meta_com_n(n_por_dataset):
    """Refaz coloc_meta_stx6.analisar() trocando só os n_amostras."""
    import coloc_meta_stx6 as M
    original = M.datasets

    def trocado(quant, gene="STX6"):
        regs = original(quant, gene)
        for r in regs:
            if r["dataset_id"] in n_por_dataset:
                r["n_amostras"] = n_por_dataset[r["dataset_id"]]
        return regs
    M.datasets = trocado
    try:
        res = M.analisar()
    finally:
        M.datasets = original
    so = res["sobre"]
    gls_max = next(l for l in so["linhas"] if l[0].startswith("GLS, ρ máximo"))
    return {"h4": res["res"]["pp"][4], "n_var": len(res["pares"]),
            "n_total": sum(r["n_amostras"] for r, _, _ in res["resumo"]),
            "sdy": {r["dataset_id"]: s for r, _, s in res["resumo"]},
            "rho_max": so["rho_max"], "gls_max": gls_max}


# ---------------------------------------------------------------- parte 2 --
def conferir_gwas_genoma():
    """Contagens de β × OR e de z por três rotas, no arquivo inteiro."""
    c = {"linhas": 0, "malformadas": 0, "sinal_diverge": 0, "sinal_ok": 0,
         "sig": 0, "sig_diverge": 0, "amostra": 0, "freq_acima_de_meio": 0}
    dz_p, dz_ic, razao_se, razao_beta = [], [], [], []
    with gzip.open(exigir_gwas(), "rt") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        col = {n: i for i, n in enumerate(hdr)}
        for i, linha in enumerate(fh):
            c["linhas"] += 1
            f = linha.rstrip("\n").split("\t")
            try:
                beta = float(f[col["beta"]])
                se = float(f[col["standard_error"]])
                orr = float(f[col["odds_ratio"]])
                lo = float(f[col["ci_lower"]])
                hi = float(f[col["ci_upper"]])
                p = float(f[col["p_value"]])
                c["freq_acima_de_meio"] += float(f[col["effect_allele_frequency"]]) > 0.5
            except (ValueError, IndexError):
                c["malformadas"] += 1
                continue
            if orr <= 0 or lo <= 0 or hi <= 0 or se <= 0:
                c["malformadas"] += 1
                continue
            lor = math.log(orr)
            if beta == 0 or lor == 0:
                pass
            elif (beta > 0) != (lor > 0):
                c["sinal_diverge"] += 1
            else:
                c["sinal_ok"] += 1
            if p < 1e-5:
                c["sig"] += 1
                if beta != 0 and lor != 0 and (beta > 0) != (lor > 0):
                    c["sig_diverge"] += 1
            if i % PASSO_AMOSTRA_Z == 0 and 1e-300 < p < 1:
                c["amostra"] += 1
                z_be = abs(beta / se)
                z_p = _z_de_p(p)
                se_ic = (math.log(hi) - math.log(lo)) / (2 * 1.959964)
                z_ic = abs(lor / se_ic) if se_ic > 0 else float("nan")
                dz_p.append(abs(z_be - z_p))
                dz_ic.append(abs(z_ic - z_p))
                if se_ic > 0:
                    razao_se.append(se / se_ic)
                if lor != 0:
                    razao_beta.append(abs(beta) / abs(lor))
    return c, {"dz_p": _mediana(dz_p), "dz_ic": _mediana(dz_ic),
               "razao_se": _mediana(razao_se),
               "razao_beta": _mediana(razao_beta)}


def _z_de_p(p):
    """|z| bilateral a partir de p, por bisseção sobre p_de_z."""
    lo, hi = 0.0, 40.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if p_de_z(mid) > p:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def _br(n):
    """Inteiro com ponto de milhar (pt-BR)."""
    return f"{n:,}".replace(",", ".")


def _mediana(xs):
    xs = sorted(x for x in xs if x == x)
    if not xs:
        return float("nan")
    k = len(xs)
    return xs[k // 2] if k % 2 else 0.5 * (xs[k // 2 - 1] + xs[k // 2])


def ler_painel(caminho=PAINEL):
    """{(pos, ref, alt): (freq_alt, [dosagens])} do 1000G EUR (GRCh37)."""
    out = {}
    with gzip.open(caminho, "rt") as fh:
        for linha in fh:
            if linha.startswith("#") or linha.startswith("pos_b37"):
                continue
            pos, ref, alt, _id, fr, dos = linha.rstrip("\n").split("\t")
            out[(int(pos), ref, alt)] = (float(fr), [int(d) for d in dos])
    return out


def _cor(x, y):
    n = len(x)
    mx, my = sum(x) / n, sum(y) / n
    sxy = sum((a - mx) * (b - my) for a, b in zip(x, y))
    sxx = sum((a - mx) ** 2 for a in x)
    syy = sum((b - my) ** 2 for b in y)
    return sxy / math.sqrt(sxx * syy) if sxx > 0 and syy > 0 else float("nan")


def classificar_eaf(eaf, f_efeito, limite=0.15, ambiguo=0.1):
    """'ok' se a EAF bate com a frequência do alelo de efeito no painel,
    'trocada' se bate com a do outro alelo, 'ambigua' perto de 0,5,
    'diverge' se não bate com nenhuma."""
    if abs(f_efeito - 0.5) < ambiguo:
        return "ambigua"
    if abs(eaf - f_efeito) <= limite:
        return "ok"
    if abs(eaf - (1.0 - f_efeito)) <= limite:
        return "trocada"
    return "diverge"


def conferir_eaf_stx6():
    painel = ler_painel()
    regiao = carregar_regiao("1", *F.REGIAO_B37)
    casadas = []
    for g in regiao:
        if (g["pos"], g["outro"], g["efeito"]) in painel:
            fr, dos = painel[(g["pos"], g["outro"], g["efeito"])]
            f_ef, dos_ef = fr, dos
        elif (g["pos"], g["efeito"], g["outro"]) in painel:
            fr, dos = painel[(g["pos"], g["efeito"], g["outro"])]
            f_ef, dos_ef = 1.0 - fr, [2 - d for d in dos]
        else:
            continue
        casadas.append((g, f_ef, dos_ef))
    lead = next(c for c in casadas if c[0]["pos"] == LEAD_B37)
    z_lead = lead[0]["beta"] / lead[0]["se"]
    cont = {"ok": 0, "trocada": 0, "ambigua": 0, "diverge": 0}
    ld = {k: [0, 0] for k in cont}          # [consistente, inconsistente]
    exemplos = []
    for g, f_ef, dos in casadas:
        cls = classificar_eaf(g["eaf"], f_ef)
        cont[cls] += 1
        if cls == "trocada" and len(exemplos) < 3:
            exemplos.append((g["pos"], g["outro"], g["efeito"], g["eaf"], f_ef))
        if g["pos"] == LEAD_B37:
            continue
        r = _cor(dos, lead[2])
        z = g["beta"] / g["se"]
        if r == r and abs(r) >= 0.3 and abs(z) >= 2:
            ld[cls][0 if (z * z_lead > 0) == (r > 0) else 1] += 1
    return {"casadas": len(casadas), "regiao": len(regiao), "cont": cont,
            "ld": ld, "z_lead": z_lead, "exemplos": exemplos}


def _leitura_ld(ea):
    inc = sum(v[1] for v in ea["ld"].values())
    if inc == 0 and ea["ld"]["trocada"][0] > 0:
        t = ea["ld"]["trocada"][0]
        return (f"Nenhuma variante testada é incoerente, inclusive as {t} de "
                f"alelo de efeito comum que passam no filtro (das {ea['cont']['trocada']}; "
                "as demais não são testadas). O teste é relativo ao líder: "
                "inverter todos os β não o mudaria, então ele não prova a "
                "orientação absoluta; "
                "mostra só que as variantes testadas têm sinal coerente com o "
                "líder. "
                "Como a coluna é a MAF, os λ por faixa de MAF não são afetados, e a "
                "colocalização usa só β e EP. No locus PRNP o mesmo acontece em "
                "276 variantes (achado da conferência cega 01).")
    return (f"**Há {inc} variantes com sinal incoerente com o LD**: a "
            "orientação de β precisa ser revista antes de qualquer conclusão.")


# ---------------------------------------------------------------- relatório --
def main() -> None:
    hoje = datetime.date.today().isoformat()
    print("[1/4] n por granularidade da MAF...")
    ns = conferir_n()
    stx6 = [l for l in ns if l["gene"] == "STX6"]
    print("[2/4] meta do STX6 com n da metadata e com n inferido...")
    base = meta_com_n({})
    inferido = meta_com_n({l["dataset_id"]: l["n_inf"] for l in stx6})
    print("[3/4] GWAS no genoma inteiro (β × OR × p)...")
    cg, zg = conferir_gwas_genoma()
    print("[4/4] EAF × 1000G EUR na janela do STX6...")
    ea = conferir_eaf_stx6()

    L = ["# Conferência dos n dos eQTL e da consistência interna do GWAS", "",
         f"Gerado em {hoje} por `pipeline/scripts/confere_n_qtl_e_gwas.py`.",
         "Nenhum dos dois achados muda o PP.H4 principal do STX6; ambos mudam "
         "o que se pode afirmar sobre os dados de entrada.", "",
         "## 1. Quantos indivíduos geraram cada cache de eQTL", "",
         "A MAF publicada pelo eQTL Catalogue é calculada nos indivíduos do "
         "próprio conjunto, então é k/(2n) com k inteiro. *Ajuste* = fração "
         "das MAFs que são múltiplos de 1/(2n). O n inferido é o menor n com "
         "ajuste máximo (se n serve, 2n também serve).", "",
         "| Gene | Conjunto | n (metadata r8) | ajuste com esse n | n inferido | "
         "ajuste | MAFs |", "|---|---|---|---|---|---|---|"]
    for l in ns:
        marca = "" if l["n_inf"] == l["n_meta"] else " **≠**"
        L.append(f"| {l['gene']} | {l['rotulo']} ({l['dataset_id']}) | "
                 f"{l['n_meta']} | {l['aj_meta']:.3f} | {l['n_inf']}{marca} | "
                 f"{l['aj_inf']:.3f} | {l['mafs']} |")
    dif = [l for l in stx6 if l["n_inf"] != l["n_meta"]]
    L += ["", "Os três conjuntos fora do GTEx servem de controle positivo: o n "
          "da metadata é exatamente o n inferido. Nos dois GTEx, o n inferido "
          "é o tamanho amostral do **GTEx v8** (córtex frontal BA9 = 175; "
          "cerebelo = 209; estimativas pela granularidade, que coincidem com "
          "os n publicados do GTEx v8), embora a metadata r8 rotule os conjuntos como "
          "GTEx_v10 com 268 e 263. O erro é nosso, não do eQTL Catalogue: o "
          "r8 reprocessa o GTEx v10 mantendo os mesmos IDs de conjunto do v8, "
          "e, segundo os mantenedores (issue #58 de "
          "eQTL-Catalogue/eQTL-Catalogue-resources), a metadata r8 já é "
          "pública mas as sumstats r8 do GTEx ainda não estavam no FTP. Os "
          "arquivos que baixamos com esses IDs são, portanto, os do release 7 "
          "(GTEx v8), e o n certo para eles é o da metadata r7.", "",
          "### Efeito na meta do STX6", "",
          "| | n da metadata | n inferido |", "|---|---|---|",
          f"| Soma dos n | {_br(base['n_total'])} | {_br(inferido['n_total'])} |",
          f"| PP.H4 principal (sdY = 1) | {base['h4']:.4f} | {inferido['h4']:.4f} |",
          f"| Variantes | {base['n_var']} | {inferido['n_var']} |"]
    for l in dif:
        L.append(f"| sdY estimado, {l['rotulo']} | {base['sdy'][l['dataset_id']]:.2f} | "
                 f"{inferido['sdy'][l['dataset_id']]:.2f} |")
    gb, gi = base["gls_max"], inferido["gls_max"]
    L += [f"| ρ máximo do cenário GLS (doadores em comum) | {base['rho_max']:.3f} | "
          f"{inferido['rho_max']:.3f} |",
          f"| PP.H4 nesse cenário (padrão / p12 = 10⁻⁶) | {gb[1]:.4f} / {gb[2]:.4f} | "
          f"{gi[1]:.4f} / {gi[2]:.4f} |", "",
          "O PP.H4 principal é idêntico porque o fator de Bayes usa β, EP e "
          "sdY = 1, sem n. O n entra em dois diagnósticos: o sdY estimado "
          "(fica mais perto de 0,6–0,9, compatível com expressão normalizada) "
          "e o ρ máximo do cenário de doadores em comum, √(n_menor/n_maior). "
          "Com os n estimados esse cenário extremo deixa de derrubar o PP.H4. O "
          "relatório da meta continua usando o n da metadata, que dá o pior "
          "caso; a melhor estimativa do número de amostras é a segunda coluna.", "",
          "## 2. Consistência interna do arquivo do GWAS", "",
          f"Linhas: {_br(cg['linhas'])} · malformadas ou com OR/IC/EP ≤ 0: "
          f"{_br(cg['malformadas'])}.", "",
          "### β/EP × odds_ratio/IC95% × p_value", "",
          f"- sinal(β) ≠ sinal(log OR) em **{_br(cg['sinal_diverge'])}** variantes "
          f"({100 * cg['sinal_diverge'] / max(1, cg['sinal_diverge'] + cg['sinal_ok']):.1f}%), "
          f"mas em {cg['sig_diverge']} das {cg['sig']} com p < 10⁻⁵.",
          f"- Numa amostra fixa (1 a cada {PASSO_AMOSTRA_Z} linhas; "
          f"{_br(cg['amostra'])} variantes), o |z| de β/EP reproduz o "
          f"p_value (mediana |Δz| = {zg['dz_p']:.1e}); o |z| de log(OR)/EP(IC) "
          f"não (mediana |Δz| = {zg['dz_ic']:.2f}).",
          f"- Medianas: EP / EP(IC) = {zg['razao_se']:.2f}; |β| / |log OR| = "
          f"{zg['razao_beta']:.2f}.", "",
          "Leitura: β, EP e p vêm de um mesmo modelo; OR e IC vêm de outro "
          "(provavelmente de outra etapa ou ajuste da meta-análise original). "
          "Nos sinais fortes as duas rotas concordam em direção. O pipeline "
          "usa só β e EP, então nenhuma análise do repositório é afetada; "
          "quem usar OR/IC deste arquivo deve saber que eles não reproduzem o "
          "p_value.", "",
          "### effect_allele_frequency é a MAF", "",
          f"No arquivo inteiro, {_br(cg['freq_acima_de_meio'])} das "
          f"{_br(cg['linhas'])} variantes têm valor acima de 0,5: a coluna traz a "
          "frequência do alelo menos comum, não a do alelo de efeito. Até "
          "23/12/2026 este relatório chamava isso de \"EAF trocada\" em parte das "
          "variantes. Conferência com o 1000 Genomes EUR na janela do STX6:", "",
          f"Variantes do GWAS na janela: {ea['regiao']}; casadas com o painel "
          f"(503 EUR, GRCh37) pelos dois alelos: {ea['casadas']}.", "",
          "| Valor comparado à frequência do alelo de efeito no painel | "
          "variantes | sinal de z coerente com o LD do líder | incoerente |",
          "|---|---|---|---|"]
    nomes = {"ok": "bate", "trocada": "bate com a do OUTRO alelo",
             "ambigua": "ambígua (alelo de efeito com frequência 0,4–0,6 no painel)",
             "diverge": "não bate com nenhum"}
    for k in ("ok", "trocada", "ambigua", "diverge"):
        L.append(f"| {nomes[k]} | {ea['cont'][k]} | {ea['ld'][k][0]} | {ea['ld'][k][1]} |")
    ex = "; ".join(f"{_br(p)} {o}>{e}: coluna {f:.3f}, painel {pf:.3f}"
                   for p, o, e, f, pf in ea["exemplos"])
    L += ["", f"Exemplos em que o alelo de efeito é o mais comum: {ex}.", "",
          f"Teste de sinal: para variantes com |r| ≥ 0,3 com o líder "
          f"(chr1:{_br(LEAD_B37)}, z = {ea['z_lead']:.2f}) e |z| ≥ 2, o sinal "
          "de z × z_líder deve ser o sinal de r (r calculado com as dosagens "
          "do alelo de efeito). " + _leitura_ld(ea),
          "", "## O que fazer com isso", "",
          f"- Citar a meta cerebral do STX6 como {_br(inferido['n_total'])} "
          f"amostras estimadas pela MAF dos arquivos ({_br(base['n_total'])} pela metadata r8).",
          "- Não usar OR/IC nem EAF deste GWAS para orientar alelos ou "
          "calcular z; usar β e EP.",
          "- Quando as sumstats r8 (GTEx v10) do GTEx forem publicadas, baixar "
          "de novo e refazer a meta: os SHA-256 da proveniência denunciam a "
          "troca.",
          "- Avisar os mantenedores do GWAS Catalog (a coluna de EAF traz a MAF; OR/IC "
          "inconsistentes com p) — só com aprovação do Arthur, que envia.", ""]
    saida = REPORTS / "relatorio_conferencia_n_qtl_gwas.md"
    saida.write_text("\n".join(L), encoding="utf-8")
    print(f"[OK] {saida.relative_to(RAIZ)}")


if __name__ == "__main__":
    main()
