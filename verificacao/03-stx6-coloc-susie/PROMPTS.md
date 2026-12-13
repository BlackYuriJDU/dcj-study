# Conferência cega no Claude Science: STX6 × KIAA1614 com vários sinais por traço (issue #10)

**Como usar.** Abra uma conversa nova no Claude Science, anexe a pasta `dados/` inteira e cole um prompt por vez. Os prompts não trazem os nossos resultados de propósito: a conferência só vale se for cega. Depois de cada resposta, compare com `GABARITO.md` (abra só depois). Se algum número divergir além da tolerância indicada lá, me mande a resposta do Claude Science e eu investigo. O prompt 3 não tem gabarito: é um teste novo, e a resposta vai para o projeto como resultado.

## Arquivos em `dados/`

| Arquivo | O que é |
|---|---|
| `stx6_gwas_eqtl.tsv` | 390 variantes da região de STX6 (chr1, GRCh37) já harmonizadas: `beta_gwas`, `se_gwas`, `p_gwas` do GWAS de sCJD GCST90001389 (Jones et al. 2020; 4.110 casos, 13.569 controles; n = 17.679) e `beta_eqtl_meta`, `se_eqtl_meta`, `p_eqtl_meta` de uma meta-análise de efeito fixo de 5 conjuntos de eQTL cerebral de STX6 (eQTL Catalogue r8: CommonMind, ROSMAP, BrainSeq, GTEx DLPFC e GTEx cerebelo; 2.156 amostras pela metadata). Os dois efeitos estão no alelo `alt`. `n_datasets` = quantos conjuntos entraram na meta (3–5); `maf` vem do GWAS |
| `kiaa1614_gwas_eqtl.tsv` | Mesmas 390 variantes e mesmo GWAS; o eQTL é do gene vizinho KIAA1614, com os mesmos 5 conjuntos |
| `eur_1000g_dosagens.tsv.gz` | Dosagens (0/1/2 do alelo `alt` dos arquivos acima) de 503 europeus do 1000 Genomes phase 3 (GRCh37) para 388 das 390 variantes. Três linhas de comentário (`#`) com a fonte e a lista de amostras; depois `pos_b37 ref alt id_1000g freq_alt_eur dosagens`, em que `dosagens` é uma cadeia de 503 dígitos |

---

## Prompt 1: quantos sinais causais há em cada traço?

```
Você é um geneticista estatístico cético. Trabalhe só com os arquivos anexados e mostre o código.

Dados: stx6_gwas_eqtl.tsv e kiaa1614_gwas_eqtl.tsv (estatísticas-resumo harmonizadas no alelo alt, chr1 GRCh37, região de STX6) e eur_1000g_dosagens.tsv.gz (dosagens do alelo alt em 503 europeus do 1000 Genomes; sirvam de LD de referência, porque o GWAS não deposita LD da própria amostra).

Tarefas:
1. Monte a matriz de LD (correlação das dosagens) para as variantes que estão nos dois arquivos. Diga quantas ficam e confira se as frequências do painel batem com a coluna maf.
2. Rode fine-mapping que admita vários sinais causais (SuSiE-RSS, L = 10, conjuntos credíveis de 95% com pureza mínima |r| >= 0,5) em três traços: o GWAS de sCJD (n = 17.679), o eQTL de STX6 e o eQTL de KIAA1614 (decida e justifique o n da meta-eQTL). Para cada traço, diga quantos conjuntos credíveis há, o tamanho, a pureza e a variante de maior posterior de cada um, com o p marginal dela.
3. Meça a discordância entre os z e o LD de referência em cada traço (por exemplo o lambda e o diagnóstico de kriging do susieR) e diga se alguma variante parece ter alelo trocado.
4. Algum sinal parece artefato do LD de referência? Justifique.

Aponte qualquer problema que encontrar nos dados ou no método.
```

---

## Prompt 2: o sinal do GWAS colocaliza com STX6 ou com KIAA1614?

```
Você é um geneticista estatístico cético. Trabalhe só com os arquivos anexados e mostre o código.

Use os mesmos arquivos e, se já os tiver, os ajustes de fine-mapping com vários sinais da conversa anterior.

Tarefas:
1. Rode colocalização admitindo vários sinais por traço (coloc.susie: cada par de conjuntos credíveis, um do GWAS e um do eQTL), para GWAS × STX6 e GWAS × KIAA1614. Reporte H3 e H4 de cada par com os priors p1 = p2 = 1e-4 e p12 = 5e-6, e também com p12 = 1e-5 e 1e-6.
2. Compare com a colocalização de uma única variante causal por traço (coloc.abf, prior de efeito sd 0,2 para o GWAS caso-controle e 0,15 para o eQTL com sdY = 1) nas mesmas variantes.
3. Teste a robustez: sem variantes palindrômicas (A/T, C/G); só variantes com n_datasets = 5; n da meta-eQTL bem menor (por exemplo 1.000).
4. Conclua: qual gene, se algum, compartilha a variante causal com o risco de sCJD nestes dados? O que este resultado não permite concluir?
```

---

## Prompt 3 (sem gabarito): o SuSiE-RSS veria um segundo sinal fraco no GWAS?

```
Você é um geneticista estatístico cético. Trabalhe só com os arquivos anexados e mostre o código.

Contexto: com estes dados e este LD de referência, o fine-mapping com vários sinais encontra um único sinal no GWAS de sCJD na região de STX6. Quero saber quanto vale essa ausência de segundo sinal.

Tarefas:
1. Simule z-scores do GWAS sob um modelo com dois sinais causais: o primeiro com o tamanho do sinal observado na variante líder (chr1:180961245), e um segundo, em outra variante com r² < 0,2 com a líder, com efeito tal que o z marginal esperado dele seja 3, 4, 5 e 6. Use z ~ N(R·λ, R) com R do painel. Repita pelo menos 200 vezes por cenário, sorteando a variante do segundo sinal.
2. Em cada simulação rode SuSiE-RSS (L = 10, n = 17.679) e registre se aparece um segundo conjunto credível que contenha a variante simulada.
3. Repita com R "ruidoso": LD de um subconjunto bootstrap das 503 pessoas, para imitar a diferença entre o painel e a amostra do GWAS.
4. Dê o poder por cenário com IC 95% e a taxa de falsos segundos sinais quando só há um sinal. Conclua: a partir de que z marginal um segundo sinal seria detectado?
```
