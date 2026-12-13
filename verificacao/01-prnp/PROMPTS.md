# Conferência independente no Claude Science: frente PRNP (onda 2)

**Como usar.** Abra uma conversa nova no Claude Science, anexe a pasta `dados/` inteira e cole um prompt por vez. Os prompts não trazem os nossos resultados de propósito: a conferência só vale se for cega. Depois de cada resposta, compare com `GABARITO.md` (abra só depois). Se algum número divergir além da tolerância indicada lá, me mande a resposta do Claude Science e eu investigo.

## Arquivos em `dados/`

| Arquivo | O que é |
|---|---|
| `gwas_prnp.tsv` | Sumstats do GWAS de sCJD GCST90001389 (Jones et al. 2020, Lancet Neurol; 4.110 casos, 13.569 controles; GRCh37), janela chr20:4,40–4,95 Mb. Use `beta` e `standard_error`; a coluna `odds_ratio` não é exp(beta) neste arquivo |
| `eur_prnp_1000g_hap.tsv.gz` | Haplótipos faseados do 1000 Genomes fase 3, 503 pessoas EUR, SNVs bialélicos na mesma janela (GRCh37). Colunas `pos id ref alt` e depois duas colunas 0/1 por pessoa (`_a`, `_b`) |
| `QTD000216_prnp.tsv` … | eQTL de PRNP (ENSG00000171867) do eQTL Catalogue r8, **GRCh38**, sem cabeçalho. Colunas: molecular_trait_id, chromosome, position, ref, alt, variant, ma_samples, maf, pvalue, beta, se, type, ac, an, r2, molecular_trait_object_id, gene_id, median_tpm, rsid. Conjuntos: QTD000216 GTEx fibroblasto; QTD000141 GTEx artéria tibial; QTD000176 GTEx DLPFC; QTD000166 GTEx cerebelo; QTD000075 CommonMind; QTD000434 ROSMAP; QTD000051 BrainSeq |

O códon 129 do PRNP é rs1799990: GRCh37 chr20:4.680.251 A>G (G = Val), GRCh38 4.699.605.

---

## Prompt 1: o sinal do locus PRNP é só o códon 129?

```
Você é um geneticista estatístico cético. Trabalhe só com os arquivos anexados e mostre o código.

Dados: gwas_prnp.tsv (GWAS de doença de Creutzfeldt-Jakob esporádica, GRCh37, 4.110 casos e 13.569 controles) e eur_prnp_1000g_hap.tsv.gz (haplótipos 1000G EUR, 503 pessoas, GRCh37).

Fato publicado (Jones et al. 2020): no códon 129 (rs1799990, chr20:4680251, A>G), o modelo heterozigoto tem p = 1,01e-135, e há proteção forte do heterozigoto MV.

Pergunta: o perfil de z aditivos de todos os SNPs da janela se explica só por um efeito genotípico do códon 129 (riscos relativos r_MM e r_VV contra MV = 1)?

Passos mínimos:
1. Harmonize o GWAS com os alelos do painel por posição e alelos; descarte palindrômicos com MAF > 0,4 e MAF < 0,01. Diga quantos SNPs ficam.
2. Ajuste r_MM e r_VV para reproduzir o z aditivo observado no rs1799990 e o z do modelo heterozigoto (converta p = 1,01e-135 em z). Use o painel para projetar, em cada SNP, o z aditivo esperado sob esse modelo.
3. Compare observado e esperado: correlação, soma de quadrados dos resíduos e maior resíduo padronizado. Estime a incerteza do esperado com bootstrap das pessoas do painel.
4. Teste se acrescentar um segundo SNP livre melhora o ajuste além do acaso (gere uma distribuição nula por simulação).
5. Compare com um modelo aditivo simples projetado por LD a partir do 129.
6. Diga qual SNP lidera o GWAS e se isso indica um segundo sinal.

Reporte r_MM, r_VV, as proporções de genótipos do 129 implícitas nos casos, as métricas de ajuste e o p empírico do item 4. Aponte qualquer problema nos dados ou no método que você encontrar.
```

---

## Prompt 2: a colocalização com eQTL de PRNP é o próprio 129?

```
Você é um geneticista estatístico cético. Trabalhe só com os arquivos anexados e mostre o código.

Arquivos: sete conjuntos de eQTL de PRNP (QTD*_prnp.tsv, GRCh38, sem cabeçalho; colunas descritas abaixo), haplótipos 1000G EUR em GRCh37 (eur_prnp_1000g_hap.tsv.gz) e o GWAS de sCJD em GRCh37 (gwas_prnp.tsv).
Colunas do eQTL: molecular_trait_id, chromosome, position, ref, alt, variant, ma_samples, maf, pvalue, beta, se, type, ac, an, r2, molecular_trait_object_id, gene_id, median_tpm, rsid.
Conjuntos: QTD000216 fibroblasto (GTEx), QTD000141 artéria tibial (GTEx), QTD000176 DLPFC (GTEx), QTD000166 cerebelo (GTEx), QTD000075 CommonMind, QTD000434 ROSMAP, QTD000051 BrainSeq.

Contexto: o Open Targets relata colocalização entre o sinal de sCJD em PRNP e eQTL de PRNP em tecidos não cerebrais. O sinal de sCJD é dominado pelo códon 129 (rs1799990; GRCh38 chr20:4699605, GRCh37 4680251).

Tarefas:
1. Converta GRCh38 para GRCh37 na janela e confira a conversão no rs1799990.
2. Para cada conjunto: líder do eQTL (rsid, z = beta/se), z do eQTL no 129, r² entre líder e 129 no painel EUR, e z condicionais aproximados nos dois sentidos, z_a|b = (z_a − r z_b)/√(1 − r²).
3. O 129 é eQTL de PRNP no cérebro?
4. Há algum eQTL cerebral de PRNP forte e independente do 129? Se houver, dê rsid, posições nos dois builds, alelos, frequência EUR e r² com o 129, e diga se ele está no GWAS.
5. Conclua: a colocalização periférica permite dizer que expressão de PRNP medeia o risco?

Tabela final por conjunto. Liste as limitações, incluindo os n amostrais (confira o campo `an`).
```

---

## Prompt 3: mais expressão cerebral de PRNP muda o risco?

```
Você é um geneticista estatístico cético. Trabalhe só com os arquivos anexados e mostre o código.

Alvo: o eQTL líder de PRNP no cerebelo do GTEx (arquivo QTD000166_prnp.tsv; GRCh38; converta para GRCh37 com o mesmo deslocamento que leva o rs1799990 de 4699605 para 4680251). Esse SNP não está no GWAS (gwas_prnp.tsv, GRCh37).

Tarefas:
1. Impute o z do GWAS nesse SNP por imputação de estatísticas resumidas (ImpG, Pasaniuc et al. 2014) com LD do painel EUR anexado. Use regularização ridge. Atenção à escala: reporte o z bruto, a precisão da imputação (r²_pred), o z padronizado para teste e a estimativa na escala do efeito verdadeiro com o erro-padrão correto. Explique as fórmulas.
2. Calibre a imputação deixando de fora SNPs observados e comparando imputado com observado.
3. Mostre a sensibilidade a janela (±50, ±150, ±250 kb) e ao parâmetro de regularização (de 0,01 a 0,5).
4. Calcule a razão de Wald (efeito no risco por DP de expressão de PRNP no cerebelo) com IC 95% e p. Para levar o z ao log-OR, use o erro-padrão do GWAS típico para SNPs de MAF parecida na janela, e diga qual valor usou.
4b. O códon 129 (GRCh37 4680251) tem sinal forte e fica dentro de parte das janelas. Diga se e como isso afeta a estimativa do alvo, e trate isso.
5. Interprete o sentido (mais expressão, mais ou menos risco?) e diga se o resultado sobrevive a correção pelas escolhas analíticas. Diga o que ele não permite concluir.

Aponte qualquer problema que encontrar.
```
