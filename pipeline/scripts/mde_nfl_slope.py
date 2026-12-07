#!/usr/bin/env python3
"""
mde_nfl_slope.py — MDE de NfL em sCJD como função da correlação intra-sujeito.

Fecha o item R2 do relatório de biomarcadores (2026-08-29) SEM inventar dados:
usa a dispersão transversal publicada e torna explícita a suposição de
correlação baseline->follow-up que o cálculo original deixava implícita.

Fontes verificadas (2026-10-28):
- Thompson 2018, JNNP, PMID 29487167 / PMC6109239: soro (Simoa), 45 sCJD vs 24
  controles; NfL mediana 296.6 (IQR 193-436) pg/mL. Sub-estudo longitudinal:
  6 pacientes, 16 amostras, 49-685 dias, publicado APENAS como Figura 4, sem
  valores por paciente, sem slope e sem tempo de duplicação.
- Busca PubMed: autor "Millesi" + CJD/prion/neurofilament = ZERO resultados.
  A referência "Millesi 2024 Sci Transl Med" do relatório anterior não existe.

O que este script NÃO faz: estimar o slope real de NfL em sCJD. Ele não é
publicado. O que ele faz é mostrar quanto a decisão de desenho depende desse
número ausente.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT_MD = ROOT / "pipeline" / "reports" / "relatorio_mde_nfl_slope.md"
OUT_JSON = ROOT / "pipeline" / "data" / "mde_nfl_slope.json"

# --- Parâmetros de entrada, todos com fonte ---------------------------------
Q1_PG_ML = 193.0   # Thompson 2018, IQR inferior (casos sCJD)
Q3_PG_ML = 436.0   # Thompson 2018, IQR superior
IQR_TO_SD = 1.349  # fator normal: IQR = 1.349 * sigma

ALPHA = 0.05
POWER = 0.80
Z_ALPHA = 1.959963985   # bilateral
Z_BETA = 0.841621234    # potencia 80%
Z_SUM = Z_ALPHA + Z_BETA

RHOS = [0.0, 0.25, 0.50, 0.75, 0.90]
NS = [25, 50, 100]
TARGET_REDUCTIONS = [0.30, 0.50]   # redução relativa de NfL a detectar


def sigma_log() -> float:
    """Dispersão de log-NfL derivada do IQR publicado."""
    return math.log(Q3_PG_ML / Q1_PG_ML) / IQR_TO_SD


def sigma_delta(sigma: float, rho: float) -> float:
    """SD da mudança intra-sujeito: sigma*sqrt(2(1-rho))."""
    return sigma * math.sqrt(2.0 * (1.0 - rho))


def mde_log(sigma_d: float, n: int) -> float:
    """MDE em escala ln, dois braços paralelos, alocação 1:1."""
    return Z_SUM * sigma_d * math.sqrt(2.0 / n)


def n_required(sigma_d: float, reduction: float) -> int:
    """n por braço para detectar `reduction` (ex. 0.30 = -30%)."""
    effect = abs(math.log(1.0 - reduction))
    n = 2.0 * ((Z_SUM * sigma_d) / effect) ** 2
    return int(math.ceil(n))


def pct(x: float) -> str:
    return f"{x * 100:.0f}%"


def build() -> dict:
    s = sigma_log()
    rows_rho = []
    for rho in RHOS:
        sd_ = sigma_delta(s, rho)
        row = {"rho": rho, "sigma_delta": round(sd_, 4), "mde_ratio": {}}
        for n in NS:
            r = math.exp(mde_log(sd_, n))
            row["mde_ratio"][str(n)] = round(r, 4)
        for red in TARGET_REDUCTIONS:
            row[f"n_for_{int(red*100)}pct"] = n_required(sd_, red)
        rows_rho.append(row)

    # Reproduz o cálculo antigo: MDE = 2.80*sigma*sqrt(2/n) equivale a rho=0.5
    rho_implicito = 0.5
    check = {
        "sigma_log": round(s, 4),
        "rho_que_reproduz_calculo_antigo": rho_implicito,
        "mde_ratio_antigo_n25": round(math.exp(mde_log(s, 25)), 4),
        "mde_ratio_novo_rho050_n25": round(math.exp(mde_log(sigma_delta(s, 0.5), 25)), 4),
    }
    return {"sigma_log": round(s, 4), "rows": rows_rho, "check": check}


def render_md(data: dict) -> str:
    s = data["sigma_log"]
    L = []
    L.append("# MDE do NfL em sCJD como função da correlação intra-sujeito")
    L.append("")
    L.append("*`relatorio_mde_nfl_slope.md` — gerado por `pipeline/scripts/mde_nfl_slope.py` "
             "em 2026-10-28. Reprocessa o item R2 do relatório de biomarcadores sem "
             "adicionar nenhum dado novo.*")
    L.append("")
    L.append("## 1. O que foi resolvido e o que não foi")
    L.append("")
    L.append("**Resolvido (negativo):** a referência *Millesi 2024, Sci Transl Med* — "
             "citada como alvo da v2 do relatório anterior — **não existe**. Busca no "
             "PubMed por autor `Millesi` combinado a CJD, príon ou neurofilamento "
             "retorna 0 resultados. O item é encerrado como referência fantasma, "
             "não como pendência.")
    L.append("")
    L.append("**Resolvido (positivo):** o Thompson 2018 publica o sub-estudo "
             "longitudinal (6 pacientes, 16 amostras, 49–685 dias) **apenas como "
             "Figura 4**, sem valores por paciente, sem slope e sem tempo de "
             "duplicação. Não há, portanto, o que extrair do texto — a lacuna é "
             "tipográfica, não de acesso.")
    L.append("")
    L.append("**Não resolvido, e agora com nome:** o SD do slope de NfL em sCJD "
             "continua sem publicação. O que segue mostra quanto essa ausência custa.")
    L.append("")
    L.append("## 2. Dispersão de base")
    L.append("")
    L.append(f"Da mediana e do IQR de Thompson (296,6 pg/mL; IQR 193–436), "
             f"assumindo log-normalidade:")
    L.append("")
    L.append("```")
    L.append(f"sigma_log(NfL) = ln({Q3_PG_ML:.0f}/{Q1_PG_ML:.0f}) / {IQR_TO_SD} = {s:.4f}")
    L.append("```")
    L.append("")
    L.append("## 3. A suposição que estava implícita")
    L.append("")
    L.append("O cálculo anterior usava `MDE = 2,80 · sigma · sqrt(2/n)` com "
             f"sigma = {s:.3f}. Para um desenho longitudinal, a dispersão que importa "
             "é a da **mudança intra-sujeito**:")
    L.append("")
    L.append("```")
    L.append("sigma_delta = sigma_log * sqrt(2(1 - rho))")
    L.append("```")
    L.append("")
    L.append("onde `rho` é a correlação entre baseline e follow-up. Igualar "
             "`sigma_delta = sigma_log` exige **rho = 0,5**. Ou seja: o número "
             "anterior (+61% com n=25) vale *se e somente se* a correlação "
             "intra-sujeito for 0,50 — e isso nunca foi dito.")
    L.append("")
    c = data["check"]
    L.append(f"Verificação: com rho=0,50, o MDE em n=25 reproduz "
             f"{c['mde_ratio_novo_rho050_n25']:.3f} — idêntico ao antigo "
             f"({c['mde_ratio_antigo_n25']:.3f}). A conta antiga estava certa para "
             "rho=0,5, e só para rho=0,5.")
    L.append("")
    L.append("## 4. Sensibilidade")
    L.append("")
    L.append("Razão de NfL detectável (α=0,05 bilateral, poder 80%, 1:1):")
    L.append("")
    header = "| rho | sigma_delta | n=25 | n=50 | n=100 | n/braço p/ −30% | n/braço p/ −50% |"
    sep = "|---|---|---|---|---|---|---|"
    L.append(header)
    L.append(sep)
    for row in data["rows"]:
        cells = [
            f"{row['rho']:.2f}",
            f"{row['sigma_delta']:.3f}",
            pct(row["mde_ratio"]["25"] - 1),
            pct(row["mde_ratio"]["50"] - 1),
            pct(row["mde_ratio"]["100"] - 1),
            str(row["n_for_30pct"]),
            str(row["n_for_50pct"]),
        ]
        L.append("| " + " | ".join(cells) + " |")
    L.append("")
    n30 = {row["rho"]: row["n_for_30pct"] for row in data["rows"]}
    lo, hi = min(n30.values()), max(n30.values())
    L.append(f"Leitura: a escolha de rho move o n necessário para detectar −30% de "
             f"**{lo} a {hi} por braço** — um fator de {hi / lo:.0f}. É esse intervalo, "
             "e não um número único, que a literatura atual não permite fechar.")
    L.append("")
    L.append("## 5. O que isso implica para ION717 / PRiSM")
    L.append("")
    L.append(f"- Com rho=0,5 (a suposição antiga, agora explícita), −30% de NfL é "
             f"detectável com ~{n30[0.50]} por braço.")
    L.append(f"- Se a correlação for baixa (rho=0), sobe para ~{n30[0.0]} por braço.")
    L.append(f"- Se for alta (rho=0,9, plausível num biomarcador de curso lento), "
             f"cai para ~{n30[0.90]}.")
    L.append("")
    L.append("O campo não pode escolher entre esses cenários com dados públicos. "
             "Enquanto não houver SD de slope publicado, qualquer cálculo de poder "
             "para NfL como endpoint farmacodinâmico carrega essa incerteza — e "
             "declará-la é mais útil do que fingir um número.")
    L.append("")
    L.append("## 6. O que fecharia a lacuna")
    L.append("")
    L.append("1. **Digitalização da Figura 4 de Thompson 2018** — 6 trajetórias, "
             "16 pontos. Dá um SD de slope com n=6: grosseiro, mas é o único "
             "público, e seria honestamente rotulado como tal.")
    L.append("2. **Release público de `mgh_prnp_freeze2`** (Minikel) — dados "
             "longitudinais reais, hoje sob pedido a investigadores qualificados.")
    L.append("3. **Coorte longitudinal ≥50 pacientes** com NfL seriado (R2 original).")
    L.append("")
    L.append("## 7. Repro")
    L.append("")
    L.append("```bash")
    L.append("python3 pipeline/scripts/mde_nfl_slope.py")
    L.append("```")
    L.append("")
    L.append("Saída: este arquivo + `pipeline/data/mde_nfl_slope.json`.")
    L.append("")
    L.append("## 8. Fontes")
    L.append("")
    L.append("- Thompson AGB et al. *Neurofilament light chain and tau concentrations "
             "are increased in sporadic Creutzfeldt-Jakob disease and reflect rate of "
             "disease progression.* J Neurol Neurosurg Psychiatry 2018. "
             "PMID [29487167](https://pubmed.ncbi.nlm.nih.gov/29487167/) · "
             "[PMC6109239](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC6109239/)")
    L.append("- Busca de verificação: PubMed, autor `Millesi` × "
             "{Creutzfeldt-Jakob, prion, neurofilament} → 0 resultados (2026-10-28).")
    L.append("")
    return "\n".join(L)


def main() -> None:
    data = build()
    OUT_MD.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    # newline="\n" explicito: no Windows, write_text traduz para CRLF e o hash
    # do alvo de aceite (calculado sobre LF) deixa de bater.
    with OUT_MD.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write(render_md(data))
    with OUT_JSON.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write(json.dumps(data, indent=2, ensure_ascii=False) + "\n")
    print(f"sigma_log = {data['sigma_log']}")
    for row in data["rows"]:
        print(f"rho={row['rho']:.2f}  sigma_delta={row['sigma_delta']:.3f}  "
              f"MDE n25={row['mde_ratio']['25']:.2f}x  n(-30%)={row['n_for_30pct']}")
    print(f"escrito: {OUT_MD}")
    print(f"escrito: {OUT_JSON}")


if __name__ == "__main__":
    main()
