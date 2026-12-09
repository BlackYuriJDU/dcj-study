#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
ancestralidade_eas.py — os três loci europeus de sCJD no primeiro GWAS de
sCJD em ancestralidade do Leste Asiático (issue #14).

Fonte: A R, Liang DL, Cao RD et al. Genome-wide association and multi-omics
analysis of sporadic Creutzfeldt-Jakob disease in a Chinese population.
Alzheimer's & Dementia 2026;22(11):e71999. doi:10.1002/alz.71999, PMID
43040576, PMC13774030. 143 casos e 301 controles.

O artigo não traz declaração de depósito das estatísticas-resumo no texto do
PMC (conferido em 2026-12-09); os valores abaixo são os que o próprio artigo
reporta para os loci europeus. O script só calcula o poder que essa amostra
tinha para os efeitos estimados no GWAS europeu (GCST90001389).

Uso:  python pipeline/scripts/ancestralidade_eas.py
Saída: pipeline/reports/relatorio_gwas_chines.md
"""
import datetime
import math
from pathlib import Path
from statistics import NormalDist

BASE = Path(__file__).resolve().parents[1]
REPORTS = BASE / "reports"
N_CASOS, N_CONTROLES = 143, 301
Z = NormalDist()

# Valores reportados pelo artigo (seção de resultados, PMC13774030).
REPORTADO = {
    "PRNP": "rs1799990 (códon 129): p = 0,078; variante do sinal europeu: "
            "p = 0,14. 140 dos 143 casos são MM.",
    "STX6": "variante líder europeia: p = 0,58",
    "GAL3ST1": "variante líder europeia: p = 0,58",
}
# Efeito europeu (beta do lead no GCST90001389, relatorio_finemap_loci.md) e
# frequência usada: STX6 com a MAF da entrada da colocalização; GAL3ST1 sem
# frequência no repositório, então uma faixa (o artigo diz que as frequências
# são parecidas nas duas ancestralidades).
LOCI = [("STX6", "chr1:180,961,245", -0.149, [0.419624]),
        ("GAL3ST1", "chr22:30,950,360", -0.169, [0.2, 0.3, 0.4, 0.5])]


def poder(beta, f0, n_casos=N_CASOS, n_controles=N_CONTROLES, alfa=0.05):
    """Teste alélico bilateral: f0 = frequência do alelo nos controles, f1
    nos casos pelo OR; SE do log OR pelo método de Woolf com 2N alelos.
    Devolve (z esperado, poder)."""
    oddsr = math.exp(abs(beta))
    o1 = oddsr * f0 / (1 - f0)
    f1 = o1 / (1 + o1)
    se = math.sqrt(1 / (2 * n_casos * f1 * (1 - f1))
                   + 1 / (2 * n_controles * f0 * (1 - f0)))
    z = abs(math.log(oddsr)) / se
    zc = Z.inv_cdf(1 - alfa / 2)
    return z, Z.cdf(z - zc) + Z.cdf(-z - zc)


def linhas_de_poder():
    out = []
    for gene, pos, beta, freqs in LOCI:
        for f in freqs:
            z, pw = poder(beta, f)
            _, pw_enc = poder(0.7 * beta, f)
            out.append((gene, pos, math.exp(beta), f, z, pw, pw_enc))
    return out


def main() -> None:
    hoje = datetime.date.today().isoformat()
    L = ["# Loci europeus de sCJD no GWAS chinês (issue #14)", "",
         f"*`ancestralidade_eas.py` em {hoje}. Fonte: A R et al., Alzheimer's "
         "& Dementia 2026;22(11):e71999, doi:10.1002/alz.71999 (PMID "
         f"43040576), {N_CASOS} casos e {N_CONTROLES} controles.*", "",
         "## Disponibilidade dos dados", "",
         "O texto do artigo no PubMed Central (PMC13774030) não traz "
         "declaração de depósito das estatísticas-resumo (conferido em "
         "2026-12-09). Sem elas não há comparação variante a variante; esta "
         "página registra o que o artigo reporta e o poder da amostra.", "",
         "## O que o artigo reporta para os loci europeus", ""]
    for gene, texto in REPORTADO.items():
        L.append(f"- **{gene}:** {texto}")
    L += ["", "## Poder para os efeitos europeus", "",
          "Teste alélico bilateral, α = 0,05; efeito = beta do lead no GWAS "
          "europeu (GCST90001389); a última coluna encolhe o log OR em 30% "
          "(maldição do vencedor).", "",
          "| Locus | Lead europeu (b37) | OR europeu | Frequência usada | "
          "z esperado | Poder | Poder com encolhimento |",
          "|---|---|---|---|---|---|---|"]
    for gene, pos, orr, f, z, pw, pwe in linhas_de_poder():
        L.append(f"| {gene} | {pos} | {orr:.3f} | {f:.3f} | {z:.2f} | "
                 f"{pw:.3f} | {pwe:.3f} |")
    L += ["", "## Leitura", "",
          "Com 143 casos, o poder para os efeitos do STX6 e do GAL3ST1 fica "
          "entre 0,16 e 0,22 (0,11 a 0,13 com encolhimento). O p = 0,58 nos "
          "dois loci é o resultado mais provável mesmo que o efeito seja o "
          "mesmo das populações europeias: a amostra não confirma nem "
          "contradiz o STX6 e o GAL3ST1. No PRNP o códon 129 quase não varia "
          "nessa coorte (140 dos 143 casos MM), o que tira poder por outro "
          "motivo. Frequência do STX6: MAF da entrada da colocalização, "
          "europeia; frequências do Leste Asiático não estão no repositório.",
          ""]
    REPORTS.mkdir(exist_ok=True)
    saida = REPORTS / "relatorio_gwas_chines.md"
    saida.write_text("\n".join(L), encoding="utf-8")
    print(f"[ok] {saida}")


if __name__ == "__main__":
    main()
