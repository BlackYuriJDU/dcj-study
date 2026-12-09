#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
ancestralidade_eas.py — os três loci europeus de sCJD no primeiro GWAS de
sCJD em ancestralidade do Leste Asiático (issue #14).

Fonte: A R, Liang DL, Cao RD et al. Genome-wide association and multi-omics
analysis of sporadic Creutzfeldt-Jakob disease in a Chinese population.
Alzheimer's & Dementia 2026;22(11):e71999. doi:10.1002/alz.71999, PMID
43040576, PMC13774030. 143 casos e 301 controles.

A declaração de disponibilidade do artigo informa que as estatísticas-resumo
do GWAS foram depositadas no Genome Variation Map (GVM), accession GVP000095.
Este registro confirma o depósito declarado pelos autores; o acesso para
download e o conteúdo dos arquivos depositados ainda não foram verificados.
Os valores abaixo reproduzem o que o artigo reporta para os loci europeus. O
script só calcula o poder que essa amostra tinha para os efeitos estimados no
GWAS europeu (GCST90001389).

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
# Efeito europeu: beta do lead no GCST90001389 (relatorio_finemap_loci.md),
# com sinal. A frequência é a do ALELO DE EFEITO nos controles, que não está
# no repositório para a coorte chinesa: no STX6, a MAF europeia da entrada da
# colocalização (0,42) nas duas orientações, porque não se sabe qual alelo ela
# descreve; no GAL3ST1, uma faixa de 0,2 a 0,8 (o artigo diz que as
# frequências são parecidas nas duas ancestralidades).
LOCI = [("STX6", "chr1:180,961,245", -0.149, [0.419624, 1 - 0.419624]),
        ("GAL3ST1", "chr22:30,950,360", -0.169,
         [0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8])]


def poder(beta, f0, n_casos=N_CASOS, n_controles=N_CONTROLES, alfa=0.05):
    """Teste alélico bilateral: f0 = frequência do ALELO DE EFEITO nos
    controles, OR = exp(beta) com o sinal (o mesmo OR mostrado no
    relatório), f1 nos casos pelo OR; SE do log OR pelo método de Woolf com
    2N alelos. Devolve (|z| esperado, poder = P(p < alfa))."""
    oddsr = math.exp(beta)
    o1 = oddsr * f0 / (1 - f0)
    f1 = o1 / (1 + o1)
    se = math.sqrt(1 / (2 * n_casos * f1 * (1 - f1))
                   + 1 / (2 * n_controles * f0 * (1 - f0)))
    z = math.log(oddsr) / se
    zc = Z.inv_cdf(1 - alfa / 2)
    return abs(z), Z.cdf(z - zc) + Z.cdf(-z - zc)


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
         "A declaração de disponibilidade do artigo no PubMed Central "
         "(PMC13774030) informa que as estatísticas-resumo do GWAS foram "
         "depositadas no Genome Variation Map (GVM), accession GVP000095. "
         "Este é o depósito declarado pelos autores; o acesso para download "
         "e o conteúdo dos arquivos ainda não foram verificados. Por isso, "
         "esta página não faz comparação variante a variante: registra o que "
         "o artigo reporta e o poder da amostra.", "",
         "## O que o artigo reporta para os loci europeus", ""]
    for gene, texto in REPORTADO.items():
        L.append(f"- **{gene}:** {texto}")
    L += ["", "## Poder para os efeitos europeus", "",
          "Teste alélico bilateral, α = 0,05; efeito = beta do lead no GWAS "
          "europeu (GCST90001389), com sinal; a frequência é a suposta para o "
          "alelo de efeito nos controles chineses (não há frequências do Leste "
          "Asiático no repositório); a última coluna encolhe o log OR em 30% "
          "(maldição do vencedor).", "",
          "| Locus | Lead europeu (b37) | OR europeu | Freq. do alelo de efeito (suposta) | "
          "z esperado | Poder | Poder com encolhimento |",
          "|---|---|---|---|---|---|---|"]
    for gene, pos, orr, f, z, pw, pwe in linhas_de_poder():
        L.append(f"| {gene} | {pos} | {orr:.3f} | {f:.3f} | {z:.2f} | "
                 f"{pw:.3f} | {pwe:.3f} |")
    virg = lambda x: f"{x:.2f}".replace(".", ",")
    pws = [pw for *_, pw, _ in linhas_de_poder()]
    pes = [pe for *_, pe in linhas_de_poder()]
    L += ["", "## Leitura", "",
          f"Com {N_CASOS} casos, o poder para os efeitos europeus do STX6 e do "
          f"GAL3ST1 fica entre {virg(min(pws))} e {virg(max(pws))} "
          f"({virg(min(pes))} a {virg(max(pes))} com encolhimento), conforme a "
          "frequência suposta. Mesmo que o efeito seja o mesmo das populações "
          "europeias, um resultado não significativo era o mais provável; o "
          "p = 0,58 nos dois loci não confirma nem contradiz o STX6 e o "
          f"GAL3ST1. No PRNP o códon 129 quase não varia nessa coorte (140 dos "
          f"{N_CASOS} casos MM), o que tira poder por outro motivo.", ""]
    REPORTS.mkdir(exist_ok=True)
    saida = REPORTS / "relatorio_gwas_chines.md"
    saida.write_text("\n".join(L), encoding="utf-8")
    print(f"[ok] {saida}")


if __name__ == "__main__":
    main()
