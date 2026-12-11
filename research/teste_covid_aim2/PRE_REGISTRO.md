# Pré-registro — AIM2 e classificador dos 38 CpGs em doença grave não priônica

**Escrito em 2026-12-11 ~14:02 UTC, antes de abrir os betas das coortes de COVID.** Até aqui só li os metadados das séries (grupos e n). Mudanças depois desta hora vão na seção "Desvios" do relatório, com o motivo.

## Pergunta
O sinal de metilação do AIM2 (cg10636246, cg17515347) e a assinatura dos 38 CpGs da sCJD (Dabin et al. 2020; GSE156994) são específicos de prion ou aparecem em doença grave não priônica?

## Coortes (todas sangue total, Illumina EPIC, betas processados pelos autores no GEO)
- **Primária — GSE179325** (n = 574): SARS-CoV-2 negativo (101), COVID leve (360), COVID grave (113); mesmo laboratório e plataforma para os três grupos.
- **Réplica de gravidade — GSE199591** (n = 187): COVID leve (123) vs grave (64), sem controles.
- **Doença crítica — GSE174818** (n = 128): UTI com COVID (102) e UTI sem COVID (26); óbito (28).

## Hipóteses e previsões
- **H3a (AIM2 marca gravidade, qualquer causa):** no GSE179325, β ajustado do AIM2 (ambos os CpGs) grave < negativo, com leve intermediário (tendência negativo > leve > grave). No GSE199591, grave < leve. Mesma direção da sCJD (hipometilação).
- **H3b (AIM2 específico de prion):** nenhuma diferença grave vs negativo (|Δβ| < 0,01) apesar de poder para detectar o Δβ da sCJD (−0,04).
- **Classificador:** se a assinatura for de doença grave, a taxa de positivos no COVID grave fica bem acima da dos negativos.

## Análises
1. **AIM2 (desfecho secundário pré-declarado, teste direto de H3a/H3b):** regressão linear por CpG: β ~ grupo + idade + sexo + 6 frações celulares (EpiDISH RPC, referência `centDHSbloodDMC.m`). Relato Δβ (IC95%) grave − negativo, leve − negativo e teste de tendência (0/1/2). Sem ajuste celular como sensibilidade. Em GSE199591: grave − leve. Em GSE174818: UTI COVID − UTI sem COVID e óbito − sobrevida.
2. **Classificador congelado (desfecho primário: taxa de falso-positivo):**
   - Atributos: os 38 CpGs presentes no EPIC (lista conferida antes do treino; os ausentes são declarados).
   - Ancoragem por lote: em cada coorte, cada CpG menos a mediana do grupo de referência sem doença da própria coorte (GSE156994: controles; GSE179325: SARS-CoV-2 negativos). Escala: dividir pelo DP dos controles do GSE156994.
   - Modelo: regressão logística com penalização L2 (C = 1), treinada só no GSE156994 (betas dos autores, já corrigidos para célula, como no classificador do artigo), sem ajuste fino nas coortes novas.
   - Limiar: probabilidade 0,5. Sensibilidade e especificidade de treino por validação cruzada de 10 partes no GSE156994.
   - **Desfecho primário:** fração de COVID grave classificada como "sCJD" (taxa de falso-positivo), com IC95% de Wilson; mesma taxa em COVID leve e nos negativos.
   - Interpretação: taxa no grave ≥ 50% da sensibilidade de treino → assinatura não específica de prion; taxa no grave ≤ taxa nos negativos + 10 pontos → favorece especificidade.
   - GSE174818 e GSE199591 não têm grupo sem doença: aplico o classificador ancorado na mediana dos controles de GSE179325 só como análise exploratória (lotes diferentes) e não interpreto o valor absoluto.
3. **Limites conhecidos de antemão:** EPIC vs 450K; COVID é infecção aguda e a sCJD é neurodegeneração terminal; os negativos de GSE179325 podem não ser saudáveis (pessoas testadas por sintoma ou rastreio); diferenças de idade; o classificador do artigo original não está disponível, então este é uma reconstrução.

## O que não farei
Não escolho limiar, CpGs ou modelo olhando os dados de COVID. Não descarto coorte por resultado.
