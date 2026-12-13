#!/usr/bin/env python3
"""Compara as respostas cegas do Claude Science com os resultados do repositório.

Uso (da raiz do repositório):
    python3 -I verificacao/scripts/concordancia.py > verificacao/CONCORDANCIA.md

Só biblioteca padrão. Lê:
  - verificacao/02-stx6/resultados/coloc_stx6_sCJD.csv  x  research/onda2_stx6/resultado.tsv
  - verificacao/01-prnp/resultados/p2_eqtl_by_dataset.csv  x  valores do GABARITO.md (PR #27)
  - verificacao/03-stx6-coloc-susie/resultados/*.csv  x  valores do GABARITO.md (PR #28)
Sai com código 1 se algum valor passar da tolerância declarada no gabarito.
"""
import csv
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
    for r in csv.DictReader(f):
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
    r = next(r for r in cs3 if r["trait"] == t)
    print(linha(f"{t}: variantes no conjunto credível", tam, int(r["size"]), 0))
with open(V / "03-stx6-coloc-susie/resultados/p1_diagnostico_LD_lambda_kriging.csv", encoding="utf-8") as f:
    for r in csv.DictReader(f):
        ref = {"GWAS": 0.0037, "STX6": 0.095, "KIAA1614": 0.061}[r["trait"]]
        print(linha(f"λ {r['trait']}", ref, float(r["lambda"]), 0.2 * ref))
with open(V / "03-stx6-coloc-susie/resultados/p2_coloc_susie_e_abf_robustez.csv", encoding="utf-8") as f:
    p2 = [r for r in csv.DictReader(f) if r["analysis"].startswith("principal")]
for p12, ref in (("5e-06", 0.960), ("1e-05", 0.980), ("1e-06", 0.827)):
    r = next(r for r in p2 if r["gene"] == "STX6" and r["method"] == "coloc.susie" and r["p12"] == p12)
    print(linha(f"STX6 coloc.susie H4 (p12 {p12})", ref, float(r["PP.H4"]), 0.02))
h4k = max(float(r["PP.H4"]) for r in p2
          if r["gene"] == "KIAA1614" and r["method"] == "coloc.susie" and r["p12"] == "5e-06")
print(linha("KIAA1614 coloc.susie maior H4 (p12 5e-6)", 0.0101, h4k, 0.02))

print("\n## Resultado\n")
if falhas:
    print("Fora da tolerância: " + "; ".join(falhas))
else:
    print("Todos os valores comparados estão dentro da tolerância declarada no gabarito.")
print("\nO prompt 3 do pacote 03 (poder para um segundo sinal) não tem gabarito: é um resultado novo, "
      "descrito em `03-stx6-coloc-susie/RESPOSTA.md`.")
sys.exit(1 if falhas else 0)
