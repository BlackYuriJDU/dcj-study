---
id: sangue-metilacao
title: "Especificidade da assinatura de metilação do sangue da sCJD (AIM2 e 38 CpGs)"
track: public
status: done
question: "A assinatura de metilação do sangue da sCJD (Dabin et al. 2020; AIM2 cg10636246 e 38 CpGs) é específica de doença priônica ou aparece em outras doenças graves e inflamatórias?"
data:
  - "GSE156994 (450K; 114 sCJD, 105 controles; IDATs do GEO)"
  - "GSE179325 (COVID-19, EPIC; negativo, leve e grave; n=574)"
  - "GSE229738 (doença de Still do adulto, sepse, linfoma T, reação a droga; saudáveis no arquivo do Still)"
  - "GSE184047 (pré e pós-operatório, PBMC), GSE53740 (FTD, PSP, Alzheimer), GSE153712 (Alzheimer, CCL)"
  - "Sem coleta nova; sem dado de paciente além do publicado no GEO"
methods:
  - "Pré-registros com SHA-256 antes de abrir as coortes (research/teste_covid_aim2/PRE_REGISTRO.md; research/mapa_especificidade/PRE_REGISTRO.md)"
  - "OLS por contraste com idade, sexo e frações celulares EpiDISH RPC (com intercepto)"
  - "Classificador logístico L2 congelado nos 38 CpGs, treinado só no GSE156994, ancorado na mediana dos saudáveis de cada coorte; IC95% de Wilson"
  - "Critério de sobrevivente pré-registrado: IC do grupo, no sentido da sCJD, abaixo de 50% do |Δβ da sCJD|"
  - "Revisão crítica independente registrada em research/mapa_especificidade/REVISAO_CRITICA.md"
evidence:
  - "research/teste_covid_aim2/dados/resumo_teste_covid.txt"
  - "research/mapa_especificidade/dados/resumo_mapa.txt"
  - "research/teste_covid_aim2/scripts/teste_covid.py"
  - "research/mapa_especificidade/scripts/mapa.py"
  - "sangue-metilacao:claim:001"
license: "Pública: matrizes processadas e metadados do GEO; números derivados com código próprio. Sem dado de paciente além do GEO; rótulos de amostras com sexo discordante não publicados."
owner: "biology-lead"
next: "Eixo fechado como biomarcador: resultado negativo de especificidade. Só uma coorte independente de sCJD com controles processados no mesmo lote reabriria a pergunta; isso exige contato com o grupo de origem e não é desta fase."
---
# sangue-metilacao — especificidade da assinatura do sangue

## Contexto

Dabin et al. (2020) descreveram 38 CpGs diferencialmente metilados no sangue de pacientes com sCJD, com o AIM2 (cg10636246) no topo. A onda 1 do plano v2.1 reproduziu a assinatura a partir dos IDATs e mostrou que o AIM2 acompanha a gravidade clínica (escala MRC) dentro dos casos. A pergunta deste estudo é se a assinatura é de prion ou de doença grave.

## Resultado

Não é específica. O AIM2 cai na COVID-19 (leve e grave) com Δβ da mesma ordem que na sCJD e na doença de Still com cerca de 55% do efeito, e o classificador congelado marca como sCJD a maioria dos pacientes com COVID grave, Still e sepse. Nenhum dos 38 CpGs sobrevive ao critério pré-registrado contra todas as doenças não priônicas quando o chip entra no modelo da sCJD.

## Classificação

Reanálise e extensão com resultado negativo. Não é descoberta biológica; é um limite de uso da assinatura como biomarcador.
