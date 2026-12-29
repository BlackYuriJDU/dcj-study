#!/usr/bin/env python3
"""Compara as respostas cegas do Claude Science com os resultados do repositório.

Uso (da raiz do repositório):
    t=$(mktemp) && python3 -I verificacao/scripts/concordancia.py > "$t" && mv "$t" verificacao/CONCORDANCIA.md

(o relatório só é substituído se a conferência passar; numa falha, "$t"
guarda o diagnóstico)

Só biblioteca padrão. Lê:
  - verificacao/02-stx6/resultados/coloc_stx6_sCJD.csv  x  research/onda2_stx6/resultado.tsv
  - verificacao/01-prnp/resultados/p2_eqtl_by_dataset.csv  x  valores do GABARITO.md (PR #27)
  - verificacao/03-stx6-coloc-susie/resultados/*.csv  x  valores do GABARITO.md (PR #28)
  - verificacao/04-stx6-susie-estimulados/resultados/*.csv  x  research/onda2_stx6/resultado_susie.tsv (PR #31)
  - verificacao/05-stx6-fairfax-condicional/resultados/*.csv  x  research/onda2_stx6/resultado_condicional.tsv (PR #35)
  - verificacao/07-stx6-kim-hellmuth/resultados/*.csv  x  research/onda2_stx6/nota/resultados/f_*.tsv (PR #39)
O pacote 07 lê f_kh.tsv, f_kh_diag_alelos.tsv, f_kh_interacao.tsv, f_poder_kh.tsv e e_sonda.tsv.
  - verificacao/08-stx6-tipos-celulares/resultados/resultados_coloc.csv  x  research/onda2_stx6_tipos_celulares/resultado_n192.tsv (PR #63)
  - verificacao/09-poder-preclinico/resultados/*.csv  x  research/poder_preclinico/resultados/poder.json (PR #42)
  - verificacao/10-sulfatideo-gal3st1/resultados/*.csv  x  research/sulfatideo_gal3st1/resultados/{reanalise.json,coloc_susie.tsv}
  - verificacao/11-simulacao-metodos/resultados/*.csv  x  GABARITO.md da pasta (PR #97; o gabarito vem de research/simulacao_metodos/resultados/)
Sai com código 1 se algum valor passar da tolerância declarada no gabarito.
"""
import csv
import json
import math
import re
import sys
from pathlib import Path

RAIZ = Path(__file__).resolve().parents[2]
V = RAIZ / "verificacao"
falhas = []


def linha(nome, nosso, deles, tol):
    d = abs(nosso - deles)
    ok = d <= tol
    if not ok:
        falhas.append(nome)
    return f"| {nome} | {nosso:.4g} | {deles:.4g} | {d:.2g} | {tol:g} | {'sim' if ok else '**não**'} |"


CAB = "| Valor | Repositório | Claude Science | Diferença | Tolerância | Dentro |\n|---|---|---|---|---|---|"

# ---------------------------------------------------------------- pacote 02
repo = {}
with open(RAIZ / "research/onda2_stx6/resultado.tsv", encoding="utf-8") as f:
    for ln in f:
        c = ln.rstrip("\n").split("\t")
        if not c[0].startswith("QTD") or c[2] == "—":
            continue
        repo[c[0].split()[0]] = (float(c[2]), float(c[3]), float(c[4]), float(c[6]))
cs = {}
with open(V / "02-stx6/resultados/coloc_stx6_sCJD.csv", encoding="utf-8") as f:
    for r in csv.DictReader(f):
        if r["PP_H4"]:
            cs[r["QTD"]] = (float(r["PP_H3"]), float(r["PP_H4"]),
                            float(r["PP_H4_p12_5e6"]), float(r["z_eqtl_lead_risk"]))
print("# Concordância entre as conferências cegas e o repositório\n")
print("Gerado por `verificacao/scripts/concordancia.py`. Tolerâncias tiradas de cada `GABARITO.md`.\n")
print("## 02 · STX6 em células mieloides × cérebro (E4b)\n")
print(f"{len(set(repo) & set(cs))} conjuntos em comum; {len(repo)} no repositório, {len(cs)} na conferência. "
      "O repositório arredonda a 3 casas (PP) e 2 casas (z), por isso a tolerância é 0,001 e 0,01.\n")
print(CAB)
for q in sorted(set(repo) & set(cs)):
    for i, (nome, tol) in enumerate([("PP.H3", 0.0011), ("PP.H4", 0.0011),
                                      ("PP.H4 p12=5e-6", 0.0011), ("z no líder", 0.011)]):
        print(linha(f"{q} {nome}", repo[q][i], cs[q][i], tol))
faltam = sorted(set(repo) ^ set(cs))
if faltam:
    falhas.append("conjuntos diferentes: " + ", ".join(faltam))

# ---------------------------------------------------------------- pacote 01
GAB01_Z129 = {"QTD000216": 6.73, "QTD000141": 4.59, "QTD000176": 0.11, "QTD000075": 0.86,
              "QTD000434": 1.12, "QTD000051": 2.20, "QTD000166": -1.27}
GAB01_LIDER = {"QTD000216": ("rs35519959", 6.83), "QTD000141": ("rs6052771", 4.89),
               "QTD000166": ("rs17327121", -11.18), "QTD000051": ("rs159795", -3.68)}
print("\n## 01 · PRNP: eQTL e códon 129 (prompt 2)\n")
print("Tolerância de ±0,3 nos z (GABARITO.md). Líderes conferidos onde o gabarito os fixa.\n")
print(CAB)
with open(V / "01-prnp/resultados/p2_eqtl_by_dataset.csv", encoding="utf-8") as f:
    p2_01 = list(csv.DictReader(f))
ausentes = sorted(set(GAB01_Z129) - {r["set"] for r in p2_01})
if ausentes:
    falhas.append("01: conjuntos ausentes: " + ", ".join(ausentes))
for r in p2_01:
        q = r["set"]
        if q in GAB01_Z129:
            print(linha(f"{q} z no 129", GAB01_Z129[q], float(r["z_129"]), 0.3))
        if q in GAB01_LIDER:
            rs, z = GAB01_LIDER[q]
            if r["lead"] != rs:
                falhas.append(f"{q} líder {r['lead']} ≠ {rs}")
            print(linha(f"{q} z do líder ({rs}; CS: {r['lead']})", z, float(r["z_lead"]), 0.3))

# ---------------------------------------------------------------- pacote 03
print("\n## 03 · SuSiE-RSS e coloc.susie, STX6 × KIAA1614 (prompts 1 e 2)\n")
print("Tolerâncias do GABARITO.md: ±0,02 em H4 > 0,5; ±20% em λ; mesmo número de sinais.\n")
print(CAB)
with open(V / "03-stx6-coloc-susie/resultados/p1_conjuntos_crediveis_susie.csv", encoding="utf-8") as f:
    cs3 = list(csv.DictReader(f))
nsin = {t: sum(r["trait"] == t for r in cs3) for t in ("GWAS", "STX6", "KIAA1614")}
for t, esperado in (("GWAS", 1), ("STX6", 1), ("KIAA1614", 4)):
    print(linha(f"{t}: número de sinais", esperado, nsin[t], 0))
for t, tam in (("GWAS", 22), ("STX6", 18)):
    r = next((r for r in cs3 if r["trait"] == t), None)
    if r is None:
        falhas.append(f"03: sem conjunto credível para {t}")
        continue
    print(linha(f"{t}: variantes no conjunto credível", tam, int(r["size"]), 0))
with open(V / "03-stx6-coloc-susie/resultados/p1_diagnostico_LD_lambda_kriging.csv", encoding="utf-8") as f:
    lam = list(csv.DictReader(f))
ausentes = sorted({"GWAS", "STX6", "KIAA1614"} - {r["trait"] for r in lam})
if ausentes:
    falhas.append("03: λ ausente para " + ", ".join(ausentes))
for r in lam:
        ref = {"GWAS": 0.0037, "STX6": 0.095, "KIAA1614": 0.061}[r["trait"]]
        print(linha(f"λ {r['trait']}", ref, float(r["lambda"]), 0.2 * ref))
with open(V / "03-stx6-coloc-susie/resultados/p2_coloc_susie_e_abf_robustez.csv", encoding="utf-8") as f:
    p2 = [r for r in csv.DictReader(f) if r["analysis"].startswith("principal")]
for p12, ref in (("5e-06", 0.960), ("1e-05", 0.980), ("1e-06", 0.827)):
    r = next((r for r in p2 if r["gene"] == "STX6" and r["method"] == "coloc.susie" and r["p12"] == p12), None)
    if r is None:
        falhas.append(f"03: sem coloc.susie STX6 com p12 {p12}")
        continue
    print(linha(f"STX6 coloc.susie H4 (p12 {p12})", ref, float(r["PP.H4"]), 0.02))
# H4 pequenos: o gabarito pede a mesma ordem de grandeza, não ±0,02.
# Critério: |log10(deles/nosso)| ≤ 0,5 (fator de ~3).
for p12, ref in (("5e-06", 0.0101), ("1e-05", 0.020)):
    h4s = [float(r["PP.H4"]) for r in p2
           if r["gene"] == "KIAA1614" and r["method"] == "coloc.susie" and r["p12"] == p12]
    if len(h4s) != 4:
        falhas.append(f"03: KIAA1614 com {len(h4s)} pares coloc.susie (p12 {p12}), esperado 4")
        continue
    h4k = max(h4s)
    dlog = abs(math.log10(h4k / ref)) if h4k > 0 else float("inf")
    ok = dlog <= 0.5
    if not ok:
        falhas.append(f"KIAA1614 maior H4 (p12 {p12})")
    print(f"| KIAA1614 coloc.susie maior H4 (p12 {p12}) | {ref:.4g} | {h4k:.4g} | "
          f"{dlog:.2g} (log10) | 0,5 (log10) | {'sim' if ok else '**não**'} |")

# Prompt 3 (sem gabarito): recontagem do poder com a regra estrita.
# O notebook contou como "2º sinal detectado" qualquer ajuste com um conjunto
# credível que contém a variante simulada e não o líder, mesmo quando o líder
# não foi recuperado. A regra estrita (a do PR #28) exige as duas coisas.
print("\n## 03 · prompt 3: poder para um segundo sinal, recontado\n")
print("Sem gabarito. Regra do notebook: um conjunto credível com a variante simulada e sem o líder. "
      "Regra estrita (PR #28): isso e, além disso, um conjunto credível com o líder. "
      "IC 95% de Wilson.\n")
print("| LD no ajuste | z do 2º sinal | n | regra do notebook | regra estrita | IC 95% (estrita) | ajustes falhos |")
print("|---|---|---|---|---|---|---|")
cont = {}
with open(V / "03-stx6-coloc-susie/resultados/p3_simulacoes_individuais.csv", encoding="utf-8") as f:
    for r in csv.DictReader(f):
        k = (r["LD_no_ajuste"], int(r["z_marginal_2o"]))
        c = cont.setdefault(k, [0, 0, 0, 0])
        c[0] += 1
        c[1] += r["segundo_detectado"] == "1"
        c[2] += r["segundo_detectado"] == "1" and r["lead_em_CS"] == "1"
        c[3] += r["convergiu"] != "1"


def wilson(x, n, z=1.959964):
    p = x / n
    d = 1 + z * z / n
    m = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return max(0.0, m - h), min(1.0, m + h)


for (ld, z), (n, solto, estrito, falho) in sorted(cont.items()):
    if z == 0:
        continue
    lo, hi = wilson(estrito, n)
    print(f"| {ld} | {z} | {n} | {solto} ({solto / n:.1%}) | {estrito} ({estrito / n:.1%}) | "
          f"{lo:.2f}–{hi:.2f} | {falho} |")
esperados = {(ld, z) for ld in ("R do painel", "R bootstrap") for z in (0, 3, 4, 5, 6)}
if set(cont) != esperados or any(c[0] != 200 for c in cont.values()):
    falhas.append("03 prompt 3: cenários ausentes ou com n ≠ 200")

# ---------------------------------------------------------------- pacote 04
print("\n## 04 · coloc.susie nos mieloides estimulados (STX6)\n")
print("Repositório: `research/onda2_stx6/resultado_susie.tsv`. Tolerâncias do GABARITO.md: ±0,05 em PP; "
      "mesma variante líder do conjunto credível do eQTL e mesmo tamanho; λ ±20% (mínimo 0,01). "
      "O ABF usa p12 = 5×10⁻⁶ dos dois lados.\n")
print(CAB)
NOMES4 = {"QTD000075": "CommonMind DLPFC", "QTD000434": "ROSMAP DLPFC", "QTD000051": "BrainSeq DLPFC",
          "QTD000081": "Fairfax monócito repouso", "QTD000083": "Fairfax LPS 2 h",
          "QTD000082": "Fairfax IFNγ 24 h", "QTD000379": "Nedelec Listeria",
          "QTD000389": "Nedelec Salmonella"}
with open(RAIZ / "research/onda2_stx6/resultado_susie.tsv", encoding="utf-8") as f:
    nosso4 = {r["conjunto"].split()[0]: r for r in csv.DictReader(f, delimiter="\t")}
with open(V / "04-stx6-susie-estimulados/resultados/coloc_susie_e_abf.csv", encoding="utf-8") as f:
    deles4 = list(csv.DictReader(f))
with open(V / "04-stx6-susie-estimulados/resultados/conjuntos_crediveis_susie.csv", encoding="utf-8") as f:
    cs4 = list(csv.DictReader(f))
with open(V / "04-stx6-susie-estimulados/resultados/diagnostico_LD_lambda_kriging.csv", encoding="utf-8") as f:
    lam4 = {r["traco"]: float(r["lambda"]) for r in csv.DictReader(f)}
if set(nosso4) != set(NOMES4):
    falhas.append("04: conjuntos do resultado_susie.tsv diferentes dos 8 esperados")
for q, nome in NOMES4.items():
    r = nosso4.get(q)
    linhas = [d for d in deles4 if d["dataset"] == nome]
    if r is None or not linhas:
        falhas.append(f"04: {nome} ausente")
        continue
    print(linha(f"{nome}: ABF H4", float(r["PP.H4_ABF_mesmas_variantes"]), float(linhas[0]["abf_H4"]), 0.05))
    ref_l = float(r["lambda_LD_eQTL"])
    if nome in lam4:
        print(linha(f"{nome}: λ do eQTL", ref_l, lam4[nome], max(0.2 * ref_l, 0.01)))
    else:
        falhas.append(f"04: λ ausente para {nome}")
    nossos_cs = [] if r["CS_eQTL(lead_b37,tam,contém_líder)"] == "nenhum" else [
        c.split(",") for c in r["CS_eQTL(lead_b37,tam,contém_líder)"].split(";")]
    deles_cs = [c for c in cs4 if c["trait"] == nome and c["cs"]]
    print(linha(f"{nome}: conjuntos credíveis do eQTL", len(nossos_cs), len(deles_cs), 0))
    for pos, tam, _ in nossos_cs:
        d = next((c for c in deles_cs if c["top"].split("_")[0] == pos), None)
        if d is None:
            falhas.append(f"04: {nome}, conjunto com líder {pos} ausente")
            continue
        print(linha(f"{nome}: tamanho do conjunto {pos}", int(tam), int(d["size"]), 0))
    pares = [] if r["pares(PP.H3,PP.H4,hit_GWAS,hit_eQTL)"] == "—" else [
        x.split(",") for x in r["pares(PP.H3,PP.H4,hit_GWAS,hit_eQTL)"].split(";")]
    deles_pares = [d for d in linhas if d["hit_eqtl"]]
    print(linha(f"{nome}: pares coloc.susie", len(pares), len(deles_pares), 0))
    for h3, h4, hit_g, hit in pares:
        cand = [d for d in deles_pares if d["hit_eqtl"].split("_")[0] == hit
                and d["hit_gwas"].split("_")[0] == hit_g]
        # Um par cego casa com um só par do repositório; com hits repetidos, o de H4 mais próximo.
        d = min(cand, key=lambda d: abs(float(d["susie_H4"]) - float(h4)), default=None)
        if d is not None:
            deles_pares.remove(d)
        if d is None:
            falhas.append(f"04: {nome}, par com {hit} ausente")
            continue
        print(linha(f"{nome}: coloc.susie H3 (eQTL {hit})", float(h3), float(d["susie_H3"]), 0.05))
        print(linha(f"{nome}: coloc.susie H4 (eQTL {hit})", float(h4), float(d["susie_H4"]), 0.05))

# ---------------------------------------------------------------- pacote 05
print("\n## 05 · Fairfax condicional e efeito por estímulo (STX6)\n")
print("Compara o coloc ABF condicionado (H4, dois p12), o beta no líder sem condicionar e condicionado, "
      "e o teste padronizado com condicionamento comum (z da diferença). Tolerância: 0,02 em PP e z, 0,002 em beta.\n")
print(CAB)
secoes = {}
atual = None
with open(RAIZ / "research/onda2_stx6/resultado_condicional.tsv", encoding="utf-8") as f:
    for ln in f:
        ln = ln.rstrip("\n")
        if ln.startswith("## "):
            atual = ln.split(":")[0][3:]
            secoes[atual] = []
        elif ln and atual:
            secoes[atual].append(ln.split("\t"))
# Parte A: (conjunto, condicionado_em) -> (H4 5e-6, H4 1e-5)
nossoA = {}
for r in secoes["Parte A"][1:]:
    nossoA[(r[0], r[1])] = (float(r[9]), float(r[11]))
CHAVE05 = {"Fairfax repouso": "Fairfax repouso", "Fairfax LPS 2 h": "Fairfax LPS 2 h",
           "Fairfax IFNγ 24 h": "Fairfax IFNγ 24 h", "Fairfax LPS 24 h": "Fairfax LPS 24 h"}
with open(V / "05-stx6-fairfax-condicional/resultados/04_coloc_abf_condicional.csv", encoding="utf-8") as f:
    vistos = set()
    for d in csv.DictReader(f):
        if d["conjunto"] not in CHAVE05:
            continue  # Nedelec: LD não serve, os dois lados concordam que não se interpreta
        em = "nada" if d["condicionado_em"] == "—" else "+".join(x.split("_")[0] for x in d["condicionado_em"].split("+"))
        k = (d["conjunto"], em)
        if k not in nossoA or k in vistos:
            continue
        vistos.add(k)
        h5, h1 = nossoA[k]
        print(linha(f"{k[0]}, cond. {em}: H4 (p12 5e-6)", h5, float(d["H4_p12_5e6"]), 0.02))
        print(linha(f"{k[0]}, cond. {em}: H4 (p12 1e-5)", h1, float(d["H4_p12_1e5"]), 0.02))
    for k in [("Fairfax repouso", "nada"), ("Fairfax repouso", "180994590"),
              ("Fairfax LPS 2 h", "nada"),
              ("Fairfax IFNγ 24 h", "nada"), ("Fairfax IFNγ 24 h", "181012797"),
              ("Fairfax IFNγ 24 h", "181012797+180994590"),
              ("Fairfax LPS 24 h", "nada")]:
        if k not in vistos:
            falhas.append(f"05: {k} ausente")
# Parte B: beta no líder
ROT05 = {"repouso": "Fairfax repouso", "LPS 2 h": "Fairfax LPS 2 h", "IFNγ 24 h": "Fairfax IFNγ 24 h",
         "LPS 24 h": "Fairfax LPS 24 h"}
nossoB = {r[0]: float(r[1]) for r in secoes["Parte B"][1:5]}
nossoB2 = {r[0]: float(r[2]) for r in secoes["Parte B2"][1:5]}
VERS_B = {"sem condicionar": (nossoB, "beta no líder"),
          "condicionado (primário)": (nossoB2, "beta no líder, condicionado")}
deles_b = {}
with open(V / "05-stx6-fairfax-condicional/resultados/06_efeito_no_lider_por_condicao.csv", encoding="utf-8") as f:
    for d in csv.DictReader(f):
        if d["versao"] in VERS_B and d["condicao"] in ROT05:
            k = (d["condicao"], d["versao"])
            if k in deles_b:
                falhas.append(f"05: beta repetido {k}")
            deles_b[k] = float(d["beta"])
for cond, rot in ROT05.items():
    for versao, (nosso, nome) in VERS_B.items():
        if (cond, versao) not in deles_b:
            falhas.append(f"05: beta ausente ({cond}, {versao})")
            continue
        print(linha(f"{rot}: {nome}", nosso[rot], deles_b[(cond, versao)], 0.002))
# Parte C: teste padronizado
nossoC = {(r[0], r[1].replace("Fairfax ", "").replace(" − repouso", "")): float(r[4]) for r in secoes["Parte C"][6:]}
VERS = {"sem condicionar": "sem condicionar", "condicionado (comum: 180994590+181012797)": "comum"}
with open(V / "05-stx6-fairfax-condicional/resultados/11_teste_padronizado_rho0.csv", encoding="utf-8") as f:
    deles_c = {}
    for d in csv.DictReader(f):
        k = (VERS.get(d["versao"]), d["comparacao"].replace(" vs repouso", ""))
        if k in deles_c:
            falhas.append(f"05: contraste repetido {k}")
        deles_c[k] = float(d["z"])
for k in sorted(nossoC):
    if k not in deles_c:
        falhas.append(f"05: contraste ausente {k}")
        continue
    print(linha(f"{k[1]} − repouso ({k[0]}): z padronizado", nossoC[k], deles_c[k], 0.02))
if len(nossoC) != 6:
    falhas.append("05: o repositório não tem os 6 contrastes padronizados")

# ---------------------------------------------------------------- pacote 07
print("\n## 07 · Replicação no Kim-Hellmuth 2017 (STX6, monócitos com LPS)\n")
print("Compara o z no líder do GWAS (alelo de risco), o λ do SuSiE com a codificação por alelo menor, o coloc.abf "
      "com sdY estimado, a correlação com estudos em repouso, o z da interação LPS − repouso e o poder. "
      "Tolerâncias do GABARITO.md: ±0,05 em z, λ e PP; ±0,07 no poder (Monte Carlo).\n")
print(CAB)
NOTA07 = RAIZ / "research/onda2_stx6/nota/resultados"


def tsv07(nome):
    with open(NOTA07 / nome, encoding="utf-8") as f:
        return [ln.rstrip("\n").split("\t") for ln in f if ln.strip()]


def csv07(nome):
    with open(V / "07-stx6-kim-hellmuth/resultados" / nome, encoding="utf-8") as f:
        return list(csv.DictReader(f))


COND07 = {"KH_ctrl": "ctrl", "KH_lps90": "lps90", "KH_lps6h": "lps6h"}
kh = {r[0].split()[0]: r for r in tsv07("f_kh.tsv")[1:]}
d06 = {d["condicao"]: d for d in csv07("06_susie_coloc_por_condicao.csv") if d["sem_ambiguas"] == "FALSE"}
d06b = {d["condicao"]: d for d in csv07("06b_coloc_abf_sensibilidade_sdY.csv") if d["sdY_usado"] != "1"}
lam = {r[0]: float(r[2]) for r in tsv07("f_kh_diag_alelos.tsv")[1:10] if r[1] == "MENOR"}
for q, c in COND07.items():
    if c not in d06 or c not in d06b or q not in kh:
        falhas.append(f"07: {q} ausente")
        continue
    print(linha(f"{q}: z no líder (alelo de risco)", float(kh[q][2]), float(d06[c]["z_lider_alelo_risco"]), 0.05))
    print(linha(f"{q}: λ (codificação alelo menor)", lam[q], float(d06[c]["lambda"]), 0.05))
    print(linha(f"{q}: coloc.abf H4 (sdY estimado)", float(kh[q][11]), float(d06b[c]["H4"]), 0.05))
# correlação com estudos em repouso, depois de recodificar
diag = tsv07("f_kh_diag_alelos.tsv")
quach = next(float(r[2]) for r in diag if len(r) > 2 and r[1].startswith("correlacao_z_com_QTD000409"))
fx = next(float(r[4]) for r in diag[1:10] if r[0] == "KH_ctrl" and r[1] == "MENOR")
d05b = {(d["condicao_KH"], d["estudo"]): float(d["r_z_apos_recodificar"]) for d in csv07("05b_sinal_global_apos_recodificar.csv")}
print(linha("KH_ctrl: r com Quach repouso (QTD000409)", quach, d05b[("ctrl", "QTD000409")], 0.05))
print(linha("KH_ctrl: r com Fairfax repouso (QTD000081)", fx, d05b[("ctrl", "QTD000081")], 0.05))
# interação
inter = {r[0].split()[0]: float(r[5]) for r in tsv07("f_kh_interacao.tsv")[1:]}
d08 = {d["comparacao"].split()[0]: float(d["z"]) for d in csv07("08_teste_LPS_vs_repouso_no_lider.csv")}
for q, c in (("KH_lps90", "lps90"), ("KH_lps6h", "lps6h")):
    print(linha(f"{q} − repouso: z da interação (ρ = 0)", inter[q], d08[c], 0.05))
# poder
pod = tsv07("f_poder_kh.tsv")[1]
d07 = csv07("07_poder_simulacao_n134.csv")[0]
print(linha("Poder coloc.susie (H4 ≥ 0,8; n 134)", float(pod[4]), float(d07["poder_susie_H4_0_8"]), 0.07))
print(linha("Poder coloc.abf (H4 ≥ 0,8; n 134)", float(pod[6]), float(d07["poder_abf_H4_0_8"]), 0.07))
# sonda: nenhuma variante comum
d02 = csv07("02_variantes_dbSNP_na_sonda.csv")
comuns = [d for d in d02 if (d["MAF_global"] and float(d["MAF_global"]) >= 0.01)
          or (d["max_MAF_europeu"] and float(d["max_MAF_europeu"]) >= 0.01)]
tab_sonda = [r for r in tsv07("e_sonda.tsv") if not r[0].startswith("#")]  # sem a linha de comentário
cab_sonda, nossa = tab_sonda[0], tab_sonda[1:]


def _maf(v):
    try:
        return float(v)
    except ValueError:  # campo vazio ou "NA": sem frequência relatada
        return None


i_eur, i_all = cab_sonda.index("maf_1000g_eur"), cab_sonda.index("maf_1000g_all")
nossas_comuns = [r for r in nossa
                 if any(m is not None and m >= 0.01 for m in (_maf(r[i_eur]), _maf(r[i_all])))]
print(linha("Sonda: variantes catalogadas nos 50 pb", len(nossa), len(d02), 0))
print(linha("Sonda: variantes com MAF ≥ 0,01", len(nossas_comuns), len(comuns), 0))

# ---------------------------------------------------------------- pacote 08
print("\n## 08 · STX6 por tipo celular do cérebro (Bryois 2022)\n")
print("Compara PP.H3 e PP.H4 do coloc.abf (p12 1e-5 e 5e-6), o PP.H4 do coloc.susie, o número de conjuntos "
      "credíveis do eQTL, o z no líder (alelo de risco) e a classe, para STX6 e KIAA1614. O repositório arredonda "
      "a 3 casas (PP) e 2 (z). Tolerâncias do GABARITO.md: ±0,03 em PP, ±0,05 em z.\n")
print(CAB)
rep08 = {}
with open(RAIZ / "research/onda2_stx6_tipos_celulares/resultado_n192.tsv", encoding="utf-8") as f:
    for d in csv.DictReader(f, delimiter="\t"):
        if d["n_var"] != "0":
            rep08[(d["gene"], d["tipo"])] = d
cs08 = {}
with open(V / "08-stx6-tipos-celulares/resultados/resultados_coloc.csv", encoding="utf-8") as f:
    for d in csv.DictReader(f):
        cs08[(d["gene"], d["tipo"])] = d
CLASSE08 = {"colocaliza": "colocaliza", "discordante": "discordante", "indeterminado": "indeterminado",
            "nao colocaliza": "não colocaliza (H3)"}
for k in sorted(rep08):
    if k not in cs08:
        falhas.append(f"08: {k} ausente")
        continue
    r, d = rep08[k], cs08[k]
    rot = f"{k[0].upper()} {k[1]}"
    print(linha(f"{rot}: PP.H3", float(r["PP.H3_ABF"]), float(d["H3"]), 0.03))
    print(linha(f"{rot}: PP.H4", float(r["PP.H4_ABF"]), float(d["H4"]), 0.03))
    print(linha(f"{rot}: PP.H4 p12=5e-6", float(r["PP.H4_ABF(p12=5e-6)"]), float(d["H4_5e6"]), 0.03))
    print(linha(f"{rot}: conjuntos credíveis do eQTL", float(r["CS_eQTL"]), float(d["nCS"]), 0))
    if r["PP.H4_susie_max"] != "sem CS":
        print(linha(f"{rot}: PP.H4 coloc.susie", float(r["PP.H4_susie_max"]), float(d["sH4"]), 0.03))
    elif d["sH4"]:
        falhas.append(f"08: {k} sem CS no repositório e com coloc.susie na conferência")
    print(linha(f"{rot}: z no líder (alelo de risco)", float(r["z_lider(alelo_risco)"]), float(d["z_lider"]), 0.05))
    if CLASSE08.get(d["classe"]) != r["classe"]:
        falhas.append(f"08: classe de {k}: {r['classe']} × {d['classe']}")
if set(cs08) - set(rep08):
    falhas.append("08: pares a mais na conferência: " + ", ".join(map(str, sorted(set(cs08) - set(rep08)))))
print("\nAs classes coincidem nos 14 pares testados. O PP.H4 do coloc.susie em oligodendrócitos só bate depois da "
      "correção de 23/12/2026 (variantes com alelos trocados em relação ao painel; ver `CORRECOES.md`): antes o "
      "repositório dava 0,996.")

# ---------------------------------------------------------------- pacote 09
print("\n## 09 · Poder pré-clínico: casos de sCJD com amostra antes do início\n")
print("Compara casos esperados por coorte e janela, o esperado no UK Biobank contra os 52 óbitos A81.0 "
      "e as pessoas a amostrar para 20 casos. Tolerância: 2% do valor do repositório (GABARITO.md).\n")
print(CAB)
g = json.load(open(RAIZ / "research/poder_preclinico/resultados/poder.json", encoding="utf-8"))
COL09 = {"UKB": "UK Biobank", "CKB_linha_base": "China Kadoorie Biobank",
         "CKB_ressurvey": "CKB ressurvey 2008", "total_com_ressurvey": "total"}
n09 = 0
with open(V / "09-poder-preclinico/resultados/p1_casos_esperados_por_janela.csv", encoding="utf-8") as f:
    for d in csv.DictReader(f):
        jn = d["janela_anos"]
        for col, chave in COL09.items():
            nosso = g["janelas"][jn][chave]
            print(linha(f"janela {jn} anos: {chave}", nosso, float(d[col]), 0.02 * nosso))
            n09 += 1
        if (d["abaixo_de_20"] == "True") != (g["janelas"][jn]["total"] < 20):
            falhas.append(f"09: decisão <20 difere na janela {jn}")
with open(V / "09-poder-preclinico/resultados/p2_obitos_esperados_vs_observados_UKB.csv", encoding="utf-8") as f:
    d = next(csv.DictReader(f))
    cu = g["conferencia_ukb"]
    print(linha("UK Biobank: óbitos sCJD esperados até 31/08/2024", cu["esperado_scjd"],
                float(d["esperado_sCJD"]), 0.02 * cu["esperado_scjd"]))
    print(linha("UK Biobank: observado/esperado", cu["razao_obs_esp"], float(d["O_sobre_E"]),
                0.02 * cu["razao_obs_esp"]))
    if int(d["observado_A810"]) != cu["observado_cid_A81_0"]:
        falhas.append("09: observado A81.0 difere")
    n09 += 2
with open(V / "09-poder-preclinico/resultados/p3a_tamanho_amostral_por_idade.csv", encoding="utf-8") as f:
    for d in csv.DictReader(f):
        nosso = g["escala"][d["idade"]][d["janela"]]
        print(linha(f"idade {d['idade']}, janela {d['janela']} anos: pessoas para 20 casos (mi)",
                    nosso / 1e6, float(d["N_para_20_casos"]) / 1e6, 0.02 * nosso / 1e6))
        n09 += 1
if n09 != 16:
    falhas.append(f"09: esperava 16 comparações, houve {n09}")
print(f"\nA sensibilidade de 10 anos ({g['sensibilidade_janela_10']['total']:.1f} casos) foi sugerida pela conferência e não tem gabarito; "
      "o repositório a recalcula em `poder.json` (`sensibilidade_janela_10`).")

# ---------------------------------------------------------------- pacote 10
print("\n## 10 · Risco de sCJD e sulfatídeo do sangue no GAL3ST1\n")
print("Compara o coloc.abf de 12 pares e o do cérebro, os conjuntos credíveis e o coloc.susie, as razões de Wald dos dois sinais e a "
      "randomização mendeliana nas duas podas. Tolerâncias do GABARITO.md: ±0,01 em PP; ±0,02 em betas da MR e razões de Wald; "
      "±10% em p; instrumentos e conjuntos credíveis exatos.\n")
print(CAB)
S10, R10 = RAIZ / "research/sulfatideo_gal3st1/resultados", V / "10-sulfatideo-gal3st1/resultados"
g10 = json.loads((S10 / "reanalise.json").read_text(encoding="utf-8"))


def csv10(nome):
    with open(R10 / nome, encoding="utf-8") as f:
        return list(csv.DictReader(f))


n10 = 0


def l10(nome, nosso, deles, tol):
    global n10
    n10 += 1
    print(linha(nome, float(nosso), float(deles), tol))


abf10 = {(r["locus"].lower(), r["lip"], float(r["p12"]), r["modo"]): r for r in csv10("p1_coloc_abf.csv")}
for par, v in g10["coloc"].items():
    locus, lip = par.split(":")
    if locus == "cerebro":
        continue
    a5, a6 = (abf10[locus, lip, q, "arredondado"] for q in (1e-5, 1e-6))
    for h in ("H1", "H3", "H4"):
        l10(f"{locus.upper()} × {lip}: PP.{h}", v["publicado"][f"PP.{h}"], a5[h], 0.01)
    l10(f"{locus.upper()} × {lip}: PP.H4 p12=1e-6", v["publicado"]["PP.H4_p12_1e-6"], a6["H4"], 0.01)
    if "z_do_p" in v:
        l10(f"{locus.upper()} × {lip}: PP.H4 com o z do p", v["z_do_p"]["PP.H4"], abf10[locus, lip, 1e-5, "z_do_p (b=z*EP)"]["H4"], 0.01)
cer = {float(r["p12"]): r for r in csv10("p1_cerebro_abf.csv") if r["modo"] == "z"}
nosso_cer = g10["coloc"]["cerebro:cerebro"]
for h in ("H1", "H3", "H4"):
    l10(f"cérebro: PP.{h}", nosso_cer["em_desvios_padrao"][f"PP.{h}"], cer[1e-5][h], 0.01)
l10("cérebro: PP.H4 p12=1e-6", nosso_cer["em_desvios_padrao"]["PP.H4_p12_1e-6"], cer[1e-6]["H4"], 0.01)

with open(S10 / "coloc_susie.tsv", encoding="utf-8") as f:
    nosso_s = list(csv.DictReader(f, delimiter="\t"))


def pos10(x):
    return x.split("@")[-1].split(":")[-1]


deles_cs = {}
for r in csv10("p1_susie_conjuntos.csv"):
    deles_cs.setdefault(r["traco"], set())
    if r["n"]:
        deles_cs[r["traco"]].add((pos10(r["topo"]), int(r["n"])))
for traco in dict.fromkeys(r["traco"] for r in nosso_s):
    texto = next(r["conjuntos"] for r in nosso_s if r["traco"] == traco)
    nossos = set() if texto == "nenhum" else {(c.split("(")[0], int(c.split("n=")[1].split(",")[0])) for c in texto.split(";")}
    l10(f"{traco}: conjuntos credíveis", len(nossos), len(deles_cs[traco]), 0)
    if nossos != deles_cs[traco]:
        falhas.append(f"10: conjuntos credíveis de {traco} diferentes")
deles_p = {(r["lip"], float(r["p12"]), pos10(r["hit_scjd"]), pos10(r["hit_lip"])): r for r in csv10("p1_coloc_susie.csv")}
pares10 = [r for r in nosso_s if r["PP.H4"]]
chaves10 = [(r["traco"], q, r["hit_scjd"], r["hit_traco"]) for r in pares10 for q in (1e-5, 1e-6)]
if len(chaves10) != len(set(chaves10)) or set(chaves10) != set(deles_p):
    falhas.append("10: pares do coloc.susie diferentes ou repetidos")
for r in pares10:
    k = (r["hit_scjd"], r["hit_traco"])
    l10(f"coloc.susie {r['traco']}, {k[0]} × {k[1]}: PP.H3", r["PP.H3"], deles_p[(r["traco"], 1e-5, *k)]["H3"], 0.01)
    l10(f"coloc.susie {r['traco']}, {k[0]} × {k[1]}: PP.H4", r["PP.H4"], deles_p[(r["traco"], 1e-5, *k)]["H4"], 0.01)
    l10(f"coloc.susie {r['traco']}, {k[0]} × {k[1]}: PP.H4 p12=1e-6", r["PP.H4_p12_1e6"], deles_p[(r["traco"], 1e-6, *k)]["H4"], 0.01)

w10 = next(r for r in csv10("p1_razao_wald.csv") if r["lip"] == "total")
aj = g10["wald_cis"]["ajustados_um_pelo_outro"]
for i, nome in ((0, "líder"), (1, "segundo sinal")):
    l10(f"Wald do sulfatídeo total, {nome}, sinais ajustados um pelo outro", aj["wald"][i], w10[f"wald{i + 1}"], 0.02)
    l10(f"erro-padrão, {nome}", aj["wald_se"][i], w10[f"ep{i + 1}"], 0.02)
l10("p da diferença entre as razões", aj["p"], w10["p_dif_delta"], 0.1 * aj["p"])

deles_mr = {(r["poda"], r["sem"]): r for r in csv10("p2_mr_ivw_exclusoes.csv")}
for poda in ("0.001", "0.01"):
    v = g10["mr"][f"r2<{poda}"]
    inst = {f"{r['chr']}:{r['pos37']}" for r in csv10(f"p2_instrumentos_r2_{poda}.csv")}
    l10(f"MR r²<{poda}: instrumentos", v["todos"]["n"], len(inst), 0)
    if inst != set(v["instrumentos"]):
        falhas.append(f"10: instrumentos diferentes na poda {poda}")
    casos = {"nenhum": v["todos"], **v["sem_um_cromossomo"], **v["sem_dois_cromossomos"]}
    for sem, nosso in casos.items():
        d = deles_mr[poda, sem]
        l10(f"MR r²<{poda}, sem {sem}: IVW", nosso["beta"], d["b"], 0.02)
        l10(f"MR r²<{poda}, sem {sem}: p", nosso["p"], d["p"], 0.1 * nosso["p"])
    d = deles_mr[poda, "nenhum"]
    l10(f"MR r²<{poda}: Q", v["todos"]["Q"], d["Q"], 0.02)
    l10(f"MR r²<{poda}: inclinação de Egger", v["egger"]["beta"], d["egger_incl"], 0.02)
if n10 != 193:
    falhas.append(f"10: esperava 193 comparações, houve {n10}")
gab = g10["wald_cis"]["rs1040422_segundo_sinal"]["wald"]
print(f"\nDois valores do gabarito ficaram fora da tolerância, e a comparação acima usa o que o repositório passou a dar depois. "
      f"No cérebro, o gabarito dizia PP.H4 {nosso_cer['publicado']['PP.H4']:.4f} e a conferência deu {float(cer[1e-5]['H4']):.4f}: o erro era nosso, "
      f"porque o beta do cérebro não está em desvios-padrão (o desvio-padrão implícito é {nosso_cer['dp_implicito']:.2f}). "
      f"No segundo sinal do sulfatídeo, o gabarito dizia razão de Wald {gab:.2f} e a conferência deu {float(w10['wald2']):.2f}, porque ela ajusta um sinal "
      "pelo outro e o gabarito não ajustava; as duas contas estão certas, e o repositório agora dá as duas. Nenhuma conclusão muda (`CORRECOES.md`).")

# ---------------------------------------------------------------- pacote 11 (simulação de métodos)
D11 = V / "11-simulacao-metodos"
n11 = 0


def csv11(nome):
    with open(D11 / "resultados" / nome, encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def l11(nome, nosso, deles, tol):
    global n11
    n11 += 1
    print(linha(nome, nosso, deles, tol))


def tol11(p, n, q, m):
    """Tolerância do gabarito para proporções: 1,96 erro-padrão da diferença + 1 ponto percentual."""
    return round(1.96 * math.sqrt(p * (1 - p) / n + q * (1 - q) / m) + 0.01, 4)


def num11(s):
    return float(s.split(" ")[0].replace("−", "-").replace(",", "."))


def tab11(texto):
    """Linhas de dados da primeira tabela Markdown do trecho."""
    t = re.search(r"(?:^\|.*\n)+", texto, flags=re.M).group()
    return [[c.strip() for c in x.strip("| ").split("|")] for x in t.splitlines()[2:]]


FX11 = {"0": "[0;0.01)", "0,2": "[0.15;0.25)", "0,5": "[0.45;0.55)", "0,8": "[0.75;0.85)", "0,95": "[0.93;0.97)"}


def caso11(c):
    return ("H4", "") if c == "H4" else ("H3", FX11[c.split("r² ")[1]])


g11 = dict((s[0], s) for s in re.split(r"^## Prompt ", (D11 / "GABARITO.md").read_text(encoding="utf-8"), flags=re.M)[1:])
print("\n## 11 · Simulação de métodos: coloc.abf e coloc.susie com verdade conhecida (fase 1)\n")
print("Dados 100% sintéticos; fala do método. As sementes e o código são diferentes, então a tolerância é a do gabarito: "
      "1,96 erro-padrão da diferença mais 1 ponto nas proporções (2.000 ou 650 regiões aqui, 10.000 ou 5.000 na conferência).\n")
print(CAB)
d11 = {(float(r["p12"]), r["lambda1"], r["caso"], r["faixa_r2"]): r for r in csv11("p1_abf.csv")}
for p12, trecho in zip((1e-5, 1e-6), g11["1"].split("\np12 = ")[1:]):
    for c in tab11(trecho):
        r = d11[(p12, c[0], *caso11(c[1]))]
        for k, col in ((2, "08"), (3, "09")):
            p, q = num11(c[k]) / 100, float(r[f"freq_{col}"])
            l11(f"coloc.abf p12={p12:g}, λ {c[0]}, {c[1]}: PP.H4 > 0,{col[1]}", p, q, tol11(p, 2000, q, int(r["n"])))
d11 = {(r["lambda1"], r["caso"], r["faixa_r2"]): r for r in csv11("p2_susie.csv")}
for c in tab11(g11["2"]):
    r = d11[(c[0], *caso11(c[1]))]
    for k, col in enumerate(("susie_08", "susie_09", "abf_08", "abf_09", "conjunto_nos_dois"), 2):
        p, q = num11(c[k]) / 100, float(r[col])
        l11(f"λ {c[0]}, {c[1]}: {col}", p, q, tol11(p, 650, q, int(r["n"])))
    nossa, dela = num11(c[7]) / 100, float(r["dif_08"])
    if (c[0] == "6" and not (nossa < 0 and dela < 0 and 0.5 < dela / nossa < 2)) or (c[0] == "8" and abs(dela) > 0.01):
        falhas.append(f"11: diferença entre os métodos, λ {c[0]}, {c[1]}")
c11 = {m: [r for r in csv11("p3_calibracao.csv") if float(r["p12_mistura"]) == m] for m in (1e-5, 1e-6)}
erro11 = [abs(float(r["fracao_h4"]) - float(r["pp_h4_medio"])) for r in c11[1e-5]
          if (float(r["ic_sup"]) - float(r["ic_inf"])) / 2 <= 0.05]
if len(erro11) != 10 or max(erro11) > 0.05:
    falhas.append("11: calibração sob o próprio prior")
ult11 = tab11(g11["3"].split("\n(b) mistura")[1])[-1]
l11("p12 verdadeiro 10 vezes menor, última faixa: fração H4", num11(ult11[1]), float(c11[1e-6][-1]["fracao_h4"]), 0.06)
d11 = {(r["erro"], r["caso"]): r for r in csv11("p4_erros.csv")}
for c in tab11(g11["4"]):
    for k, h in ((1, "H4"), (3, "H3")):
        r, m = d11[c[0], h], num11(c[k])
        l11(f"erro {c[0]}, {h}: mediana de Δ PP.H4", m, float(r["delta_mediana"]), 0.08 if abs(m) > 0.05 else 0.03)
        l11(f"erro {c[0]}, {h}: fração com mudança > 0,01", num11(c[k + 1]), float(r["fracao_acima_001"]), 0.06)
if n11 != 133:
    falhas.append(f"11: esperava 133 comparações, houve {n11}")
print(f"\nCalibração com o p12 certo: as {len(erro11)} faixas da conferência têm precisão para julgar, e a maior distância entre "
      f"PP.H4 médio e fração H4 é {max(erro11):.3f} (tolerância 0,05). A diferença entre os métodos tem o mesmo sinal e a mesma ordem de grandeza. "
      "Os prompts 4.2 e 5 são abertos e foram julgados por leitura (`verificacao/README.md`).")

print("\n## Resultado\n")
if falhas:
    print("Fora da tolerância: " + "; ".join(falhas))
else:
    print("Todos os valores comparados estão dentro da tolerância declarada no gabarito.")
print("\nO prompt 3 do pacote 03 (poder para um segundo sinal) não tem gabarito: é um resultado novo. "
      "Os números válidos são os da regra estrita acima; a tabela de `03-stx6-coloc-susie/RESPOSTA.md` "
      "usa a regra do notebook e superestima o poder.")
sys.exit(1 if falhas else 0)
