#!/usr/bin/env python3
"""Colocalização entre o risco de sCJD e o nível medido da proteína do gene de cada locus.

Executa o `PRE_REGISTRO.md` desta pasta: P1 (GAL3ST1 no líquor), P2 (GAL3ST1 no soro),
P3 (calibração em STX6 e PRNP), P4 (direção por alelo de risco), P5 (qual das duas variantes do
GAL3ST1) e P6 (menor efeito detectável).

Entradas: `dados/*.tsv` (recortes gravados por `obter_pqtl.py`, com md5 do arquivo de origem
conferido) e `../sulfatideo_gal3st1/dados/pares_{locus}.tsv.gz` (risco de sCJD e sulfatídeo total,
já versionados e orientados pelo alelo de efeito da sCJD).

Saída: `resultados/resumo.json`. Uso (na raiz do repositório):
  .venv/bin/python -I research/proteina_gal3st1/scripts/analise.py
"""
import csv
import gzip
import json
import math
import sys
from pathlib import Path
from statistics import NormalDist

RAIZ = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(RAIZ / "pipeline" / "lib"))
import coloc_abf as CA  # noqa: E402

AQUI = RAIZ / "research" / "proteina_gal3st1"
PARES = RAIZ / "research" / "sulfatideo_gal3st1" / "dados"
COMP = str.maketrans("ACGT", "TGCA")
Z95 = NormalDist().inv_cdf(0.975)

# Âncoras de build, conferidas no Ensembl (REST GRCh37 e GRCh38) em 29/12/2026: rsID -> (b37, b38).
# Quatro por janela, duas no centro e duas nas bordas, para a conferência cobrir a largura toda e não
# só a vizinhança do líder. O que o arquivo harmonizado traz como verdade é `pos38`. O `pos37` gravado
# por `obter_pqtl.py` vem de um deslocamento único por janela, que NÃO é constante (emenda 5): aqui ele
# é descartado e recalculado por variante com os blocos da cadeia oficial do Ensembl (emenda 7).
ANCORAS = {
    "gal3st1": {"rs2267158": (30_950_360, 30_554_373), "rs2267161": (30_953_295, 30_557_308),
                "rs4823089": (30_700_607, 30_304_618), "rs136260": (31_200_051, 30_804_064)},
    "stx6": {"rs11586493": (180_961_245, 180_992_109), "rs3747957": (180_953_853, 180_984_717),
             "rs2331753": (180_711_938, 180_742_802), "rs72727325": (181_211_080, 181_241_944)},
    "prnp": {"rs2093390": (4_672_307, 4_691_661), "rs1799990": (4_680_251, 4_699_605),
             "rs6076676": (4_422_540, 4_441_893), "rs13037855": (4_921_733, 4_941_087)},
}
BLOCOS = AQUI / "dados" / "liftover_b38_b37.tsv"
CROMOSSOMO = {"gal3st1": "22", "stx6": "1", "prnp": "20"}
# As duas candidatas de P5 no GAL3ST1 (não confundir com as âncoras de build acima).
CANDIDATAS = ("rs2267158", "rs2267161")
# Líder do risco da sCJD em cada janela (já publicado no repositório) e janela de coloc (±250 kb).
LIDER = {"gal3st1": 30_950_360, "stx6": 180_961_245, "prnp": 4_672_307}
JANELA = 250_000
# Efeitos de referência para o poder, em desvios-padrão da proteína. Pós-hoc: o pré-registro pediu
# só o MDE (P6). 0,1214 é o efeito que de fato apareceu na sintaxina-6 do líquor, que dá a escala
# do que o mesmo painel detecta; 0,05 e 0,10 são marcas redondas abaixo e em torno dele.
EFEITOS_DE_REFERENCIA = (0.05, 0.10, 0.1214)

ARQUIVOS = [
    # (chave, locus, rótulo, arquivo, n publicado, papel)
    ("liquor_GAL3ST1", "gal3st1", "GAL3ST1 no líquor (Western 2024, GCST90427447)",
     "liquor_GAL3ST1_GCST90427447.tsv", 3506, "primaria"),
    ("soro_GAL3ST1", "gal3st1", "GAL3ST1 no soro (Gudjonsson 2022, GCST90090264)",
     "soro_GAL3ST1_GCST90090264.tsv", 5353, "secundaria"),
    ("liquor_STX6", "stx6", "Sintaxina-6 no líquor (Western 2024, GCST90421275)",
     "liquor_STX6_GCST90421275.tsv", 3506, "calibracao"),
    ("soro_STX6", "stx6", "STX6 no soro (Gudjonsson 2022, GCST90086509)",
     "soro_STX6_GCST90086509.tsv", 5346, "calibracao"),
    ("liquor_PRNP", "prnp", "Proteína priônica no líquor (Western 2024, GCST90426756)",
     "liquor_PRNP_GCST90426756.tsv", 3506, "calibracao"),
    ("soro_PRNP", "prnp", "PRNP no soro (Gudjonsson 2022, GCST90089487)",
     "soro_PRNP_GCST90089487.tsv", 5351, "calibracao"),
    ("plasma_aask_GAL3ST1", "gal3st1", "GAL3ST1 no plasma, afro-americanos (Surapaneni 2022, GCST90238999)",
     "plasma_aask_GAL3ST1_GCST90238999.tsv", 466, "direcao"),
    ("soro_viking_GAL3ST1", "gal3st1", "GAL3ST1 no soro, Shetland (Kuliesius 2025, GCST90444010)",
     "soro_viking_GAL3ST1_GCST90444010.tsv", 200, "direcao"),
]


def tsv(caminho):
    abre = gzip.open if str(caminho).endswith(".gz") else open
    with abre(caminho, "rt", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def palindromica(a, b):
    return {a, b} in ({"A", "T"}, {"C", "G"})


def ea_oa(d):
    return d["ea"].upper(), d["oa"].upper()


def orienta(ea, oa, pea, poa):
    """+1/-1 para levar o beta da proteína ao alelo de efeito da sCJD; None se não casa.
    Variante palindrômica só casa sem troca de fita (mesma regra do resto do projeto)."""
    if len(pea) != 1 or len(poa) != 1 or len(ea) != 1 or len(oa) != 1:
        return None
    if (pea, poa) == (ea, oa):
        return 1
    if (pea, poa) == (oa, ea):
        return -1
    if palindromica(ea, oa):
        return None
    if (pea.translate(COMP), poa.translate(COMP)) == (ea, oa):
        return 1
    if (pea.translate(COMP), poa.translate(COMP)) == (oa, ea):
        return -1
    return None


def corrige_pos37(locus, linhas):
    """Troca o `pos37` aproximado do recorte pela posição GRCh37 exata da cadeia oficial.
    Devolve quantas variantes tinham cada desvio (gravado menos exato). Sem bloco, a variante sai."""
    blocos = [(int(b["ini_b38"]), int(b["fim_b38"]), int(b["desloc_b37_menos_b38"]))
              for b in tsv(BLOCOS) if b["chr"] == CROMOSSOMO[locus]]
    desvios, saida = {}, []
    for d in linhas:
        p38 = int(d["pos38"])
        desloc = next((x for i, f, x in blocos if i <= p38 <= f), None)
        if desloc is None:
            desvios["sem_bloco"] = desvios.get("sem_bloco", 0) + 1
            continue
        k = str(int(d["pos37"]) - (p38 + desloc))
        desvios[k] = desvios.get(k, 0) + 1
        saida.append({**d, "pos37": str(p38 + desloc), "_desvio": k})
    return saida, dict(sorted(desvios.items()))


def le_proteina(locus, arquivo):
    return corrige_pos37(locus, tsv(AQUI / "dados" / arquivo))


def confere_build(locus, linhas):
    """Cada âncora tem de estar no arquivo e bater com o Ensembl nas DUAS builds, senão aborta."""
    achadas = {d["rsid"]: (int(d["pos37"]), int(d["pos38"])) for d in linhas if d["rsid"] in ANCORAS[locus]}
    if achadas != ANCORAS[locus]:
        raise SystemExit(f"{locus}: âncoras {achadas}, esperado {ANCORAS[locus]}")
    return achadas


def junta(locus, prot, janela=JANELA):
    """Pareia risco de sCJD (e sulfatídeo, quando houver) com a proteína, na janela de ±250 kb."""
    scjd = tsv(PARES / f"pares_{locus}.tsv.gz")
    ini, fim = LIDER[locus] - janela, LIDER[locus] + janela
    por_pos = {}
    for d in prot:
        por_pos.setdefault(int(d["pos37"]), []).append(d)
    pares, desc = [], {"sem_par": 0, "alelo_incompativel": 0, "sem_beta": 0, "fora_da_janela": 0}
    desvios = {}
    for d in scjd:
        pos = int(d["pos37"])
        if not (ini <= pos <= fim):
            desc["fora_da_janela"] += 1
            continue
        cand = por_pos.get(pos)
        if not cand:
            desc["sem_par"] += 1
            continue
        casou = next(((p, s) for p in cand
                      if (s := orienta(*ea_oa(d), p["effect_allele"], p["other_allele"])) is not None), None)
        if casou is None:
            desc["alelo_incompativel"] += 1
            continue
        p, s = casou
        desvios[p["_desvio"]] = desvios.get(p["_desvio"], 0) + 1
        ea, oa = ea_oa(d)
        try:
            bp, sp = float(p["beta"]), float(p["standard_error"])
            bs, ss = float(d["beta_scjd"]), float(d["se_scjd"])
        except (ValueError, KeyError):
            desc["sem_beta"] += 1
            continue
        if not (sp > 0 and ss > 0) or not math.isfinite(bp):
            desc["sem_beta"] += 1
            continue
        freq = p.get("effect_allele_frequency") or ""
        f = float(freq) if freq else float("nan")
        linha = {"rsid": p["rsid"], "pos37": pos, "ea": ea, "oa": oa,
                 "beta_scjd": bs, "se_scjd": ss, "beta_prot": s * bp, "se_prot": sp,
                 "freq_ea_prot": (f if s > 0 else 1 - f), "n_prot": p.get("n") or ""}
        for t in ("total",):                                   # sulfatídeo total, só no GAL3ST1
            if f"beta_{t}" in d and d[f"beta_{t}"]:
                linha[f"beta_{t}"] = float(d[f"beta_{t}"])
                linha[f"se_{t}"] = float(d[f"se_{t}"])
        pares.append(linha)
    # pares por desvio do pos37 gravado: tudo que não é "0" se perdia no pareamento sem correção
    desc["pares_por_desvio_corrigido"] = dict(sorted(desvios.items()))
    return pares, desc


def sensibilidade_janela(locus, prot, janelas=(100_000, 50_000)):
    """Exploratório, decidido depois de ver os dados: PP.H4 em janelas menores que a pré-registrada.
    O coloc supõe um sinal por traço na janela; encolher mostra se o posterior vem da vizinhança
    do líder ou de variantes distantes."""
    saida = {}
    for j in janelas:
        pares, _ = junta(locus, prot, j)
        if len(pares) < 50:
            saida[f"{j // 1000}kb"] = {"n_pares": len(pares), "PP.H4": None}
            continue
        r = CA.coloc([(p["beta_scjd"], p["se_scjd"]) for p in pares],
                     [(p["beta_prot"], p["se_prot"]) for p in pares], "cc", "quant", sdY2=1.0)
        saida[f"{j // 1000}kb"] = {"n_pares": r["n"], "PP.H4": round(r["pp"][4], 4),
                                   "PP.H3": round(r["pp"][3], 4)}
    return saida


def analisa(chave, locus, rotulo, arquivo, n_pub, papel):
    caminho = AQUI / "dados" / arquivo
    if not caminho.exists():
        return {"chave": chave, "erro": "arquivo ausente"}
    prot, desvios_pos37 = le_proteina(locus, arquivo)
    ancoras = confere_build(locus, prot)
    pares, desc = junta(locus, prot)
    if len(pares) < 50:
        return {"chave": chave, "rotulo": rotulo, "erro": f"só {len(pares)} pares", **desc}

    # P3 e P1/P2 falam do maior |z| "na janela do próprio gene": isso é sobre TODAS as variantes do
    # recorte, não só as que pareiam com a sCJD. As duas medidas entram no resumo.
    ini, fim = LIDER[locus] - JANELA, LIDER[locus] + JANELA
    zj, rs_max = 0.0, None
    for d in prot:
        try:
            b, se = float(d["beta"]), float(d["standard_error"])
        except (ValueError, KeyError):
            continue
        if se > 0 and ini <= int(d["pos37"]) <= fim:
            if abs(b / se) > zj:
                zj, rs_max = abs(b / se), d["rsid"]

    # Erro-padrão da janela inteira, para dizer quanto o líder é melhor medido que a variante
    # típica. Nome próprio: `ses` é reusado mais abaixo pelo estimador de sdY.
    ses_janela = sorted(float(d["standard_error"]) for d in prot
                        if ini <= int(d["pos37"]) <= fim
                        and d.get("standard_error") not in (None, "", "NA")
                        and float(d["standard_error"]) > 0)
    se_mediano = ses_janela[len(ses_janela) // 2]

    t1 = [(p["beta_scjd"], p["se_scjd"]) for p in pares]
    t2 = [(p["beta_prot"], p["se_prot"]) for p in pares]
    r = CA.coloc(t1, t2, "cc", "quant", sdY2=1.0)
    pp = r["pp"]
    sens = {f"{p12:g}": CA.combinar(r["l1"], r["l2"], 1e-4, 1e-4, p12)
            for p12 in CA.P12_SENSIBILIDADE}

    z_s = [p["beta_scjd"] / p["se_scjd"] for p in pares]
    z_p = [p["beta_prot"] / p["se_prot"] for p in pares]
    i_s = max(range(len(pares)), key=lambda i: abs(z_s[i]))
    i_p = max(range(len(pares)), key=lambda i: abs(z_p[i]))
    i_j = max(range(len(pares)), key=lambda i: r["l1"][i] + r["l2"][i])
    lider_scjd = next((i for i, p in enumerate(pares) if p["pos37"] == LIDER[locus]), i_s)

    def retrato(i):
        """Tudo orientado ao alelo que AUMENTA o risco de sCJD nesta variante, que nem sempre é o
        alelo de efeito do arquivo da sCJD (no líder dos três loci, o alelo de efeito é o protetor).
        A orientação é por variante, pelo sinal do beta da sCJD ali; onde o |z| da sCJD é pequeno,
        esse sinal é ruído, e a leitura só vale como descrição."""
        p = pares[i]
        s = 1 if p["beta_scjd"] > 0 else -1
        ar, outro = (p["ea"], p["oa"]) if s > 0 else (p["oa"], p["ea"])
        b, se = s * p["beta_prot"], p["se_prot"]
        f = p["freq_ea_prot"]
        return {"rsid": p["rsid"], "pos37": p["pos37"], "alelo_de_risco": ar, "outro": outro,
                "alelo_de_efeito_do_arquivo_scjd": p["ea"],
                "z_scjd": round(z_s[i], 2), "z_proteina": round(s * z_p[i], 2),
                "beta_proteina_por_alelo_de_risco": round(b, 4),
                "ic95": [round(b - Z95 * se, 4), round(b + Z95 * se, 4)],
                "se_proteina": round(se, 4),
                "freq_alelo_de_risco": (None if math.isnan(f) else round(f if s > 0 else 1 - f, 4)),
                "mde_z4_dp": round(4 * se, 4),
                "poder_z4_pos_hoc": {f"{e:g}": round(_poder(e, se), 3) for e in EFEITOS_DE_REFERENCIA},
                "poder_z_genomico_pos_hoc":
                    {f"{e:g}": round(_poder(e, se, Z_GW), 3) for e in EFEITOS_DE_REFERENCIA},
                "p_proteina": _p_de_z(z_p[i]),
                "beta_sulfatideo_por_alelo_de_risco": (round(s * p["beta_total"], 4) if "beta_total" in p else None)}

    # sdY declarado como 1: confere pelo estimador do coloc, onde há frequência e n
    ns = [int(p["n_prot"]) for p in pares if str(p["n_prot"]).isdigit()]
    n_usado = round(sum(ns) / len(ns)) if ns else n_pub
    ses = [p["se_prot"] for p in pares if not math.isnan(p["freq_ea_prot"]) and 0 < p["freq_ea_prot"] < 1]
    mafs = [min(p["freq_ea_prot"], 1 - p["freq_ea_prot"]) for p in pares
            if not math.isnan(p["freq_ea_prot"]) and 0 < p["freq_ea_prot"] < 1]
    sdy = round(CA.estimar_sdY(ses, mafs, n_usado), 3) if len(ses) > 20 else None

    out = {"chave": chave, "rotulo": rotulo, "papel": papel, "locus": locus,
           "n_publicado": n_pub, "n_mediano_no_arquivo": n_usado, "sdY_estimado": sdy,
           "ancoras_de_build_conferidas": {k: list(v) for k, v in sorted(ancoras.items())},
           "variantes_por_desvio_corrigido": desvios_pos37,
           "n_pares": r["n"], "descartes": desc,
           "pp": {f"H{i}": round(pp[i], 4) for i in range(5)},
           "pp_H4_por_p12": {k: round(v[4], 4) for k, v in sens.items()},
           "pp_H3_por_p12": {k: round(v[3], 4) for k, v in sens.items()},
           "pp_H4_com_W_quantitativo_0_2": _pp_h4_w02(pares),
           "h4_dado_sinal": round(CA.h4_condicional(pp), 4),
           "veredito": veredito(pp),
           "poder_na_variante_mediana_da_janela":
               {"se_mediano": round(se_mediano, 4), "n_variantes": len(ses_janela),
                "poder_z4": {f"{e:g}": round(_poder(e, se_mediano), 3) for e in EFEITOS_DE_REFERENCIA}},
           "sinal_cis": {"max_abs_z_proteina": round(max(abs(z) for z in z_p), 2),
                         "max_abs_z_na_janela_inteira": round(zj, 2), "rsid_do_max": rs_max,
                         "p_do_max": _p_de_z(zj),
                         "passa_z4": bool(max(max(abs(z) for z in z_p), zj) >= 4)},
           "lider_scjd": retrato(lider_scjd), "lider_proteina": retrato(i_p),
           "top_conjunto": retrato(i_j),
           "tamanho_conjunto_credivel_h4": len(CA.conjunto_credivel(r["snp_pp_h4"])),
           "sensibilidade_janela": sensibilidade_janela(locus, prot),
           }
    if locus == "gal3st1":
        out["candidatas"] = {}
        for rs in CANDIDATAS:
            p37 = ANCORAS["gal3st1"][rs][0]
            i = next((k for k, p in enumerate(pares) if p["pos37"] == p37), None)
            if i is not None:
                out["candidatas"][rs] = {**retrato(i), "snp_pp_h4": round(r["snp_pp_h4"][i], 4)}
    return out


def _pp_h4_w02(pares):
    """PP.H4 com o prior de efeito que o artigo do sulfatídeo usa nos traços quantitativos (0,2²), no
    lugar do 0,15² pré-registrado aqui. Sensibilidade pós-hoc (emenda 8)."""
    r = CA.coloc([(p["beta_scjd"], p["se_scjd"]) for p in pares], [(p["beta_prot"], p["se_prot"]) for p in pares],
                 "cc", "quant", w2=0.2 ** 2)
    return round(r["pp"][4], 4)


def decode_aproximado(res):
    """O que a ausência de cis-pQTL na Tabela Suplementar 2 do deCODE (n = 35.559) deixa dizer. Pós-hoc.

    A tabela só lista o que passou p < 1,8e-9 (o menor -log10 p dela é 8,74). O erro-padrão no líder sai do
    arquivo de soro, escalado por raiz de n e pela razão mediana entre o erro-padrão que a própria tabela
    implica (beta/z) e o esperado para um traço de variância 1, nas variantes com MAF >= 5%."""
    nd, n = NormalDist(), 35_559
    linhas = tsv(AQUI / "dados" / "decode_pqtl_st2.tsv")
    razoes = []
    for d in linhas:
        maf, logp = float(d["maf_pct"]) / 100, float(d["menos_log10_p"])
        if maf >= 0.05 and logp < 300:                    # acima disso 10**-logp não cabe em ponto flutuante
            z = -nd.inv_cdf(10 ** -logp / 2)
            razoes.append(abs(float(d["beta"])) / z * math.sqrt(2 * maf * (1 - maf) * n))
    razoes.sort()
    meio = len(razoes) // 2
    fator = razoes[meio] if len(razoes) % 2 else (razoes[meio - 1] + razoes[meio]) / 2
    z_limiar = -nd.inv_cdf(10 ** -8.74 / 2)
    out = {"n": n, "linhas_por_gene": {}, "cis_nos_tres_genes": sum(d["cis_trans"] == "cis" for d in linhas),
           "variantes_na_razao": len(razoes), "razao_mediana_do_ep": round(fator, 3), "z_do_limiar": round(z_limiar, 2)}
    for d in linhas:
        out["linhas_por_gene"][d["gene"]] = out["linhas_por_gene"].get(d["gene"], 0) + 1
    soro = res["soro_GAL3ST1"]
    ep = soro["lider_scjd"]["se_proteina"] * math.sqrt(soro["n_publicado"] / n) * fator
    out["GAL3ST1_no_lider"] = {"ep_previsto": round(ep, 4),
                               "efeito_com_80pc_de_poder": round((z_limiar + nd.inv_cdf(0.8)) * ep, 3)}
    return out


def _p_de_z(z):
    p = 2 * NormalDist().cdf(-abs(z))
    return float(f"{p:.3g}")


Z_GW = 5.4513     # |z| de p = 5e-8 bilateral: o limiar que os estudos-fonte usam para chamar pQTL


def _poder(beta, se, z=4.0):
    """Probabilidade de |z| >= z se o efeito verdadeiro for `beta`, com este erro-padrão."""
    nd = NormalDist()
    return nd.cdf(beta / se - z) + nd.cdf(-beta / se - z)


def veredito(pp):
    if pp[4] >= 0.8:
        return "compartilhado"
    if pp[3] >= 0.8:
        return "variantes distintas"
    return "indeterminado"


def exporta_pares():
    """Grava `dados/pares_proteina.tsv.gz`: as variantes harmonizadas de cada par, com os alelos
    orientados pelo alelo de efeito da sCJD, para que o R (coloc 5.2.3) refaça tudo do mesmo insumo."""
    linhas = [["conjunto", "rsid", "pos37", "ea", "oa", "beta_scjd", "se_scjd", "beta_prot", "se_prot",
               "freq_ea_prot"]]
    for chave, locus, _r, arquivo, _n, _p in ARQUIVOS:
        caminho = AQUI / "dados" / arquivo
        if not caminho.exists():
            continue
        pares, _ = junta(locus, le_proteina(locus, arquivo)[0])
        for p in pares:
            linhas.append([chave, p["rsid"], str(p["pos37"]), p["ea"], p["oa"],
                           repr(p["beta_scjd"]), repr(p["se_scjd"]), repr(p["beta_prot"]),
                           repr(p["se_prot"]),
                           ("" if math.isnan(p["freq_ea_prot"]) else f"{p['freq_ea_prot']:.6g}")])
    destino = AQUI / "dados" / "pares_proteina.tsv.gz"
    with open(destino, "wb") as bruto, gzip.GzipFile(filename="", mode="wb", fileobj=bruto, mtime=0) as gz:
        gz.write(("\n".join("\t".join(x) for x in linhas) + "\n").encode())
    return destino, len(linhas) - 1


def tudo():
    res = {a[0]: analisa(*a) for a in ARQUIVOS}
    fluidos = [k for k, v in res.items() if v.get("papel") in ("primaria", "secundaria", "calibracao")]
    com_sinal = [k for k in fluidos if res[k].get("sinal_cis", {}).get("passa_z4")]
    res["_calibracao"] = {
        "arquivos_de_fluido": len(fluidos),
        "com_sinal_cis_z4": sorted(com_sinal),
        "painel_cego": len(com_sinal) == 0,
        "regra": "se nenhum dos seis arquivos de fluido tiver |z| >= 4 na janela do proprio gene, "
                 "todo nulo sai como indeterminado por falta de sinal (PRE_REGISTRO.md, P3)",
    }
    res["_decode"] = decode_aproximado(res)
    return res


def main():
    res = tudo()
    print("pares exportados para o R: %s (%d linhas)" % exporta_pares())
    saida = AQUI / "resultados" / "resumo.json"
    saida.parent.mkdir(exist_ok=True)
    saida.write_text(json.dumps(res, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    for k, v in res.items():
        if k.startswith("_"):
            continue
        if "erro" in v:
            print(f"{k}: ERRO {v['erro']}")
            continue
        print(f"{k:22s} pares={v['n_pares']:5d} maxZ={v['sinal_cis']['max_abs_z_proteina']:7.2f} "
              f"H3={v['pp']['H3']:.4f} H4={v['pp']['H4']:.4f} -> {v['veredito']:20s} "
              f"| no lider da sCJD: beta={v['lider_scjd']['beta_proteina_por_alelo_de_risco']:+.3f} "
              f"({v['lider_scjd']['ic95'][0]:+.3f} a {v['lider_scjd']['ic95'][1]:+.3f}) z={v['lider_scjd']['z_proteina']:+.2f}")
    print("calibração:", json.dumps(res["_calibracao"]["com_sinal_cis_z4"], ensure_ascii=False))
    print(saida)


if __name__ == "__main__":
    main()
