# STX6 por tipo celular cerebral — plano de análise (fixado antes de qualquer execução)

**Data:** 14/12/2026 · **Base:** `main` em 552ad74 · **Estado:** plano escrito e commitado **antes** de baixar
os dados de análise e antes de rodar qualquer colocalização. Nenhum número de Bryois 2022 ou do SingleBrain
foi visto até aqui, exceto a verificação de formato descrita em §5.

## 0. Pergunta e por que ela importa agora

A direção de risco do STX6 no cérebro foi atribuída a **oligodendrócitos** por Küçükali et al. 2025
(Brain 148:3350–3363, [10.1093/brain/awaf032](https://doi.org/10.1093/brain/awaf032)), que reportam
regulação risco-associada específica desse tipo celular. O DCJ Study mostrou, em `../onda2_stx6/`, que o
mesmo sinal de risco colocaliza com o eQTL de STX6 em **monócitos estimulados com LPS por 2 h** (Fairfax),
com o alelo de risco **baixando** STX6 nessas células, ao contrário do cérebro.

Essas duas leituras não foram confrontadas, e a confrontação importa porque Sangar et al. 2024
(eLife 13:e83320, [10.7554/eLife.83320](https://doi.org/10.7554/eLife.83320)) mostram que a sintaxina-6
**inibe** a formação de fibrilas de PrP e, ao fazê-lo, **prolonga** intermediários tóxicos. Logo, "menos STX6"
não é trivialmente protetor, e qualquer proposta terapêutica precisa dizer **em qual célula** e **em que
direção**.

**Pergunta:** em quais tipos celulares cerebrais o sinal de risco de sCJD colocaliza com o eQTL de STX6,
e qual é o sinal do efeito em cada um?

Esta é uma **extensão** com um componente de **auditoria**: testa de forma independente uma alegação
publicada. Não é um teste de causalidade e não estabelece mediação.

## 1. Dados

| Papel | Fonte | Licença | Observação |
|---|---|---|---|
| GWAS de sCJD | GCST90001389, cache já versionado no repo | — | Mesmas ressalvas de `CORRECOES.md` (OR/beta discordantes em 18,9%; EAF invertida em 47/388 SNPs da janela) |
| eQTL por tipo celular (primário) | Bryois et al. 2022, [Zenodo 6104982](https://zenodo.org/records/6104982) | CC-BY-4.0 | 8 tipos celulares × cromossomo; ~192 doadores (ROSMAP + Columbia) |
| eQTL por tipo celular (replicação) | SingleBrain, [Zenodo 14908182](https://zenodo.org/records/14908182) | CC-BY-4.0 | Arquivos `*_full_assoc` de ~4 GB cada; entra só na 2ª rodada |
| LD de referência | 1000G EUR, 503 pessoas, cache do repo | — | **Não** é o LD da amostra. Mesma limitação de E4a/E4b |

O eQTL Catalogue r8 **não possui** nenhum conjunto de oligodendrócitos (verificado em
`data_tables/dataset_metadata_r8.tsv`, commit `7a5b65b`): os 21 conjuntos já usados no repo são incapazes de
responder a esta pergunta. É isso que obriga a usar Bryois.

## 2. Problema conhecido do dado primário, e como ele é tratado

Os arquivos de Bryois trazem `gene_ENSG`, `rsID`, distância ao TSS, **p** e **beta**, e **não trazem erro
padrão**. O SE será derivado por `se = |beta| / |z|`, com `z` obtido de `p` bicaudal.

Essa derivação é uma fonte de erro, não uma formalidade. Antes de qualquer colocalização:

- **V1 (validação obrigatória):** aplicar a mesma derivação a um conjunto do eQTL Catalogue em que `se` é
  publicado (p. ex. QTD000051), comparando `se` derivado com `se` real na mesma janela. Critério de aceite:
  erro relativo mediano ≤ 5% e máximo ≤ 20% entre variantes com `p` > 10⁻¹⁰.
- Se V1 falhar, a análise **não roda** com Bryois e o plano passa ao SingleBrain, que publica SE.
- Variantes com `p` arredondado a 0 ou abaixo do limite de precisão do arquivo ficam de fora, e o número
  excluído é reportado.

## 3. Análises e regras de decisão (fixadas aqui)

| # | Pergunta | Análise | Regra |
|---|---|---|---|
| Q1 | Em quais tipos celulares há colocalização? | `coloc` ABF e `coloc.susie` (`pipeline/lib/susie_rss.py`) entre o GWAS e o eQTL de STX6 em cada um dos 8 tipos celulares | **Colocaliza** se PP.H4 ≥ 0,8 nas duas abordagens; **discordante** se só numa; **não colocaliza** se PP.H3 ≥ 0,8; **indeterminado** nos demais casos |
| Q2 | A alegação de especificidade de oligodendrócitos se sustenta? | Comparar o PP.H4 de oligodendrócitos com o dos outros 7 tipos | **Sustenta-se** só se oligodendrócitos colocalizam **e** nenhum outro tipo colocaliza **e** Q4 mostrar poder adequado nos tipos negativos. Caso contrário: "não específico" ou "indeterminado por poder" |
| Q3 | A direção do efeito é consistente? | Sinal do beta no alelo de risco, por tipo celular, com os alelos harmonizados por `pipeline/lib/harmoniza.py` | Reportado como sinal, nunca como magnitude comparável entre conjuntos (escalas de normalização diferentes) |
| Q4 | Um resultado negativo é ausência de efeito ou falta de poder? | Simulação com LD do painel e o `n` real de cada tipo celular, como em `../onda2_stx6/` §C: variante causal do eQTL sorteada pela PIP do conjunto credível do GWAS | Poder = fração de réplicas com PP.H4 ≥ 0,8. Negativo só é **informativo** com poder ≥ 0,8; com poder < 0,5 o resultado é **indeterminado**, não refutação |
| Q5 | Controle negativo | Repetir Q1 para KIAA1614, que em `../onda2_stx6/` é H3 com PP.H4 ≤ 0,01 | Se KIAA1614 colocalizar em algum tipo celular, há erro de pipeline e nada é reportado antes de achá-lo |

Correção para testes múltiplos: 8 tipos celulares × 2 genes. O desfecho primário é PP.H4, que é bayesiano e
não leva correção de p; os testes de direção de Q3 e qualquer contraste entre tipos recebem Benjamini-Hochberg
sobre os 8 tipos, e isso é declarado no relatório.

## 4. O que este plano NÃO pode concluir

- Nada sobre causalidade: colocalização indica variante causal compartilhada, não mediação.
- Nada sobre magnitude de efeito entre tipos celulares: as escalas de normalização diferem.
- Nada sobre direção terapêutica: mesmo que oligodendrócitos se confirmem, a eLife 2024 impede concluir que
  reduzir STX6 seja protetor.
- Nada que dependa de LD da amostra, que não temos.
- Qualquer análise não listada aqui e feita depois entra no relatório marcada como **pós-plano**.

## 5. O que já foi verificado antes deste commit

Em 14/12/2026, apenas para confirmar que o plano é executável, sem olhar resultado:

- `Oligodendrocytes.1.gz` (44,2 MB) baixa do Zenodo 6104982, abre, e contém 3.762 linhas cujo campo de gene
  casa com `STX6`. As colunas são as descritas em §2. **Nenhum valor de p ou beta de STX6 foi inspecionado.**
- A API v2 do eQTL Catalogue (`www.ebi.ac.uk/eqtl/api/v2`) responde HTTP 410; o acesso continua pelo
  FTP/tabix, como no resto do repo.

## 6. Relato e conferência

- Itens STREGA aplicáveis a reanálise de estatística resumida: fontes, build, alelos, LD, QC, `n`, testes
  múltiplos.
- Cada alegação com tipo (reprodução, reanálise, extensão, hipótese) e certeza estilo GRADE, com as razões de
  rebaixamento declaradas.
- Proveniência de cada arquivo baixado registrada com URL, data e SHA-256, no padrão de
  `pipeline/data/proveniencia_qtl.tsv`.
- Pacote cego para conferência independente no Claude Science, **sem gabarito**, em
  `/mnt/project-files/dcj-study/claude-science/`, e resultado em `verificacao/`.
- Entrada em `FINDINGS.md` classificada como extensão ou hipótese. Nunca como descoberta.
- Nada é publicado fora do repositório sem o Arthur aprovar.
