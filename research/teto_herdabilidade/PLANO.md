# Plano — o teto da estratificação genética da sCJD sob herdabilidade comum arbitrária

Escrito em 28/12/2026, **antes de qualquer cálculo em escala de responsabilidade (liability)**.
Congelado pelo sha256 em `CONGELAMENTO.md`, conferido por `tests/test_teto_herdabilidade.py`.

Rótulo: **extensão (cálculo de limite; não é descoberta biológica)**. Nada aqui é aconselhamento clínico.

## Pergunta

`research/teto_prevencao/` mostrou que, **com os loci conhecidos** (códon 129 do *PRNP*, *STX6*,
*GAL3ST1*), o 1% de maior risco genético tem cerca de 2 vezes o risco médio e um ensaio de prevenção
de 5 anos recrutado por genótipo precisaria de mais de um milhão de participantes. O próprio
relatório declara o limite dessa conta: *"Estes loci não limitam o efeito de SNPs comuns ainda não
descobertos"*.

Este plano fecha exatamente essa lacuna: **qual é o teto da estratificação se TODA a variação comum
fosse descoberta e usada num preditor perfeito da responsabilidade genética?** O resultado é um
limite que não depende de quais loci já foram achados — ele depende só da herdabilidade comum h² e
da prevalência.

## Por que a resposta muda decisão

- Se, numa herdabilidade plausível, o 1% de maior risco já bastasse para um ensaio de tamanho
  viável, a conclusão estratégica publicada em `teto_prevencao` ("a prevenção na sCJD depende de
  biomarcador pré-clínico ou de intervenção muito segura") estaria superdimensionada como
  afirmação sobre genética comum em geral, e o caminho seria **aumentar o GWAS**.
- Se nem o teto absoluto (h² = 1, preditor perfeito) viabilizar o recrutamento, a conclusão
  publicada deixa de depender de descoberta de loci e passa a ser um limite estrutural.

## Modelo (fixado antes de rodar)

Modelo de limiar de responsabilidade (Falconer): responsabilidade = g + e, com
g ~ N(0, h²) e e ~ N(0, 1 − h²), total N(0,1); doente se responsabilidade > T, com
T = Φ⁻¹(1 − K). Preditor **perfeito** de g (teto: nenhum preditor real chega lá).

- K (risco de vida de sCJD) = 1/7.000, com sensibilidade 1/5.000 e 1/10.000 — os mesmos valores e a
  mesma origem de `teto_prevencao` (Maddox 2020, PMID 31757870; aproximação do próprio repositório).
- Estratos do topo: q ∈ {0,1%, 1%, 5%, 10%, 25%}.
- Para cada (h², q): risco relativo médio do estrato contra a população, fração dos casos capturada,
  risco de vida absoluto e **tamanho do ensaio** pela mesma fórmula de Schoenfeld, mesma incidência
  em 65+ (5,9 por milhão/ano × 0,85), 5 anos, HR 0,5, α 0,05, poder 80%, 1:1, usadas em
  `teto_prevencao/scripts/teto_genetico.py`.
- Grade de h²: 0,02 a 1,00.

## Desfechos pré-especificados

- **E1 (principal).** Número de participantes no estrato de 1%, como função de h²; e a inversão
  **h\*** = menor h² em que esse número cai a 100.000 ou menos (limiar fixado aqui, antes de
  qualquer cálculo, como ordem de grandeza de um ensaio de prevenção grande mas concebível).
- **E2.** h² em escala de responsabilidade **já explicado pelos três loci conhecidos**, derivado do
  arquivo do GWAS, por duas rotas: (a) variância do log-risco dos 27 genótipos convertida para a
  escala de responsabilidade; (b) casamento numérico — o h² cujo modelo de limiar reproduz o RR
  observado no 1% de `teto_prevencao`. As duas rotas têm de ser comparadas entre si e com
  `teto_prevencao/resultados/teto.json`.
- **E3.** Teto da AUC como função de h², e a AUC do cenário principal de `teto_prevencao` reproduzida
  dentro de ±0,01 pelo modelo de limiar com o h² de E2.

## Regra de decisão (fixada antes do resultado)

1. Se, com **h² = 0,30** (cenário declarado, não estimativa: as buscas no PubMed de 28/12/2026 —
   "heritability sporadic Creutzfeldt-Jakob disease common variants" e
   "heritability prion disease" — não acharam nenhuma estimativa publicada de herdabilidade
   por SNP para sCJD), o estrato de 1% exigir **≤ 100.000** participantes, então a conclusão de
   `teto_prevencao` é qualificada no relatório, no `FINDINGS.md` e no `README`: o teto depende da
   descoberta de loci, não é estrutural.
2. Se nem com h² = 1,00 o estrato de 1% exigir ≤ 100.000, a conclusão publicada é **reforçada** e
   passa a valer como limite independente de descoberta.
3. Entre os dois casos, o relatório publica a curva e o h\* e não escolhe lado.

## Refutações planejadas

1. **Monte Carlo independente** (≥ 10 milhões de pessoas simuladas) para RR do topo e AUC, contra as
   fórmulas fechadas; tolerância declarada antes.
2. **Reprodução cruzada**: o modelo de limiar com o h² de E2 tem de reproduzir AUC e RR do 1% de
   `teto_prevencao`, que vêm de um modelo totalmente diferente (enumeração de 27 genótipos com RR
   multiplicativo). Divergência acima de 10% no RR é erro de um dos dois e vai para `CORRECOES.md`.
3. **Sensibilidade a K** (1/5.000 e 1/10.000) e à duração do ensaio (5 e 10 anos) e ao HR (0,5 e 0,7).
4. **Preditor imperfeito**: repetir com um preditor que capta só uma fração ρ² da responsabilidade
   genética (ρ² = 0,25 e 0,5), porque nenhum escore real explica todo o g.
5. **Checagem de borda**: h² → 0 tem de dar RR 1 e AUC 0,5; q → 1 tem de dar RR 1.

## O que eu já tinha visto quando escrevi este plano

- Todos os resultados de `research/teto_prevencao/` (AUC 0,63, RR 2,07 no 1%, 1,7 milhão de
  participantes, `var_log_rr` 0,270 do cenário principal) e os betas/frequências dos três loci no
  GWAS.
- As duas buscas no PubMed citadas acima, sem estimativa publicada de h² para sCJD.
- **Não** calculei nada em escala de responsabilidade, nenhum RR de topo sob h², nenhuma AUC-teto,
  nenhum h\*.

## O que isto não prova

h² da sCJD é desconhecido: a curva é um mapa, não uma estimativa. Preditor perfeito não existe.
O modelo de limiar é um modelo (aditividade na responsabilidade, normalidade, sem interação).
Variantes raras do *PRNP* ficam fora. K e a incidência são aproximações dos EUA herdadas de
`teto_prevencao`. Nada aqui é indicação clínica nem recomendação de rastreio.
