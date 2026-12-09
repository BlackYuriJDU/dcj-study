# Loci europeus de sCJD no GWAS chinês (issue #14)

*`ancestralidade_eas.py` em 2026-12-09. Fonte: A R et al., Alzheimer's & Dementia 2026;22(11):e71999, doi:10.1002/alz.71999 (PMID 43040576), 143 casos e 301 controles.*

## Disponibilidade dos dados

A declaração de disponibilidade do artigo no PubMed Central (PMC13774030) informa que as estatísticas-resumo do GWAS foram depositadas no Genome Variation Map (GVM), accession GVP000095. Este é o depósito declarado pelos autores; o acesso para download e o conteúdo dos arquivos ainda não foram verificados. Por isso, esta página não faz comparação variante a variante: registra o que o artigo reporta e o poder da amostra.

## O que o artigo reporta para os loci europeus

- **PRNP:** rs1799990 (códon 129): p = 0,078; variante do sinal europeu: p = 0,14. 140 dos 143 casos são MM.
- **STX6:** variante líder europeia: p = 0,58
- **GAL3ST1:** variante líder europeia: p = 0,58

## Poder para os efeitos europeus

Teste alélico bilateral, α = 0,05; efeito = beta do lead no GWAS europeu (GCST90001389), com sinal; a frequência é a suposta para o alelo de efeito nos controles chineses (não há frequências do Leste Asiático no repositório); a última coluna encolhe o log OR em 30% (maldição do vencedor).

| Locus | Lead europeu (b37) | OR europeu | Freq. do alelo de efeito (suposta) | z esperado | Poder | Poder com encolhimento |
|---|---|---|---|---|---|---|
| STX6 | chr1:180,961,245 | 0.862 | 0.420 | 1.01 | 0.173 | 0.110 |
| STX6 | chr1:180,961,245 | 0.862 | 0.580 | 1.03 | 0.178 | 0.111 |
| GAL3ST1 | chr22:30,950,360 | 0.845 | 0.200 | 0.91 | 0.148 | 0.098 |
| GAL3ST1 | chr22:30,950,360 | 0.845 | 0.300 | 1.05 | 0.183 | 0.115 |
| GAL3ST1 | chr22:30,950,360 | 0.845 | 0.400 | 1.14 | 0.206 | 0.126 |
| GAL3ST1 | chr22:30,950,360 | 0.845 | 0.500 | 1.17 | 0.217 | 0.130 |
| GAL3ST1 | chr22:30,950,360 | 0.845 | 0.600 | 1.16 | 0.214 | 0.128 |
| GAL3ST1 | chr22:30,950,360 | 0.845 | 0.700 | 1.10 | 0.196 | 0.119 |
| GAL3ST1 | chr22:30,950,360 | 0.845 | 0.800 | 0.97 | 0.163 | 0.103 |

## Leitura

Com 143 casos, o poder para os efeitos europeus do STX6 e do GAL3ST1 fica entre 0,15 e 0,22 (0,10 a 0,13 com encolhimento), conforme a frequência suposta. Mesmo que o efeito seja o mesmo das populações europeias, um resultado não significativo era o mais provável; o p = 0,58 nos dois loci não confirma nem contradiz o STX6 e o GAL3ST1. No PRNP o códon 129 quase não varia nessa coorte (140 dos 143 casos MM), o que tira poder por outro motivo.
