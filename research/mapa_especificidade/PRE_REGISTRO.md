# Pré-registro — mapa de especificidade da assinatura de metilação da sCJD no sangue

**Escrito em 2026-12-11, às 14:20 UTC, antes de baixar ou abrir os betas das quatro coortes.** Até aqui li só os cabeçalhos das series matrix (grupos, idade, sexo, n) e a lista de arquivos de cada série. Qualquer mudança feita depois vai para a seção "Desvios" do relatório, com o motivo.

## Contexto
O teste COVID (../teste_covid/) mostrou que o AIM2 (cg10636246) cai na COVID leve e na grave tanto quanto na sCJD, e que o classificador dos 38 CpGs marca 44–82% dos COVID graves. Falta saber se o sinal vem de qualquer inflamação, só de resposta antiviral, ou também de outras neurodegenerações, e se algum dos 38 CpGs separa a sCJD de todas essas condições.

## Coortes (sangue periférico, betas processados pelos autores no GEO)
| Coorte | Chip | Grupos (n pelos cabeçalhos) | Covariáveis disponíveis |
|---|---|---|---|
| GSE229738 | EPIC | saudáveis 50, doença de Still do adulto 50, sepse 24, linfoma T 24, reação a droga 24 | idade, sexo |
| GSE184047 | EPIC | 46 pessoas, antes e depois de cirurgia abdominal; PCR máxima alta (21) ou baixa (25) | idade, sexo, PCR |
| GSE53740 | 450K | controles 193, PSP 43, FTD 121, Alzheimer 15 (FTD/MND 7, CBD 1, desconhecido 4: fora) | idade, sexo (99 "UNKNOWN"), lote |
| GSE153712 | EPIC | saudáveis 471, comprometimento cognitivo leve 94, Alzheimer 161 | sexo; **sem idade** |

Referência sCJD: GSE156994 (betas mínimos reprocessados dos IDATs, ../dados/), sCJD × controles, mesmo modelo.
Referência COVID: resultados já publicados em ../teste_covid/dados/aim2_contrastes.tsv (não recalculo).

## Hipóteses e previsões
- **H-inflamação geral:** AIM2 (cg10636246) hipometilado em sepse, Still e pós-operatório (sobretudo PCR alta), com Δβ ≤ −0,02.
- **H-antiviral/interferon:** queda forte só onde há infecção (sepse) ou interferon; pouca ou nenhuma (|Δβ| < 0,01) no pós-operatório e no Still.
- **H-neurodegeneração:** queda em PSP, FTD ou Alzheimer com Δβ ≤ −0,02.
- Se nenhuma neurodegeneração mostrar a queda, o AIM2 ainda pode servir para separar sCJD de outras demências, mesmo não sendo específico de prion.

## Análises
1. **AIM2 (cg10636246 primário; cg17515347 secundário).** Regressão linear por CpG: β ~ grupo + idade + sexo + 6 frações celulares (EpiDISH RPC, referência centDHSbloodDMC.m, a mesma do teste COVID). Δβ (IC95%) de cada doença contra os saudáveis da mesma coorte. Sem células como sensibilidade.
   - GSE184047: diferença pós − pré na mesma pessoa, β_pós − β_pré ~ 1 + Δcélulas; e a interação com o grupo de PCR (alta × baixa).
   - GSE53740: lote como covariável; sexo com nível "desconhecido". Sensibilidade só com sexo conhecido.
   - GSE153712: sem idade. Sensibilidade com o β do cg16867657 (ELOVL2), marcador forte de idade, como substituto. Declarado como limite.
2. **Classificador congelado dos 38 CpGs** (o mesmo do teste COVID: regressão logística L2, C = 1, treinada só no GSE156994, limiar 0,5). Em cada coorte, cada CpG menos a mediana dos saudáveis da própria coorte (no GSE184047, a mediana pré-operatória), dividido pelo DP dos controles do GSE156994. Atributos: os 38 presentes na matriz de cada coorte; o modelo é retreinado no GSE156994 só com os atributos presentes, como no teste COVID, e a lista é declarada.
   - **Desfecho:** taxa de positivos ("sCJD") por grupo, IC95% de Wilson.
   - **Regra de leitura:** taxa numa doença ≥ 50% da sensibilidade de treino → a assinatura não distingue sCJD dessa doença. Taxa ≤ taxa dos saudáveis + 10 pontos → favorece especificidade contra essa doença.
3. **Busca de CpG sobrevivente (entre os 38).** Para cada CpG: Δβ da sCJD (GSE156994, mesmo modelo) e Δβ de cada grupo de doença com n ≥ 20 (sepse, Still, linfoma T, reação a droga, pós-operatório, PSP, FTD, CCL, Alzheimer do GSE153712, COVID leve e grave do teste anterior). Alzheimer do GSE53740 (n = 15) entra só como descrição.
   - **Sobrevivente global:** Δβ da sCJD com p < 0,05/38, e, para todo grupo de doença, o limite do IC95% do Δβ do grupo no sentido da sCJD fica abaixo de 50% do |Δβ da sCJD| (atenuação demonstrada, não só ausência de significância).
   - **Sobrevivente contra neurodegeneração:** o mesmo critério só contra PSP, FTD, CCL e Alzheimer. Clinicamente é o que importa no diagnóstico diferencial de demência rápida.
4. **Limites conhecidos de antemão:** EPIC × 450K (contrastes são sempre dentro da coorte); sepse e linfoma com n = 24; idade ausente no GSE153712; sexo ausente em 99 amostras do GSE53740; nenhuma coorte de demência rapidamente progressiva não priônica; a sCJD é terminal e as outras condições não; os betas de cada coorte vêm de normalizações diferentes dos autores.

## O que não farei
Não troco CpGs, limiares, modelo nem critério de sobrevivente depois de ver os betas. Não descarto coorte nem grupo por resultado.
