# Teste COVID — a assinatura de metilação da sCJD é específica de prion?

**Data:** 11/12/2026 · **Pré-registro:** `PRE_REGISTRO.md` (SHA-256 bb37dd1e…, gravado às 14:00:59 UTC, antes de abrir os betas) · **Revisão:** um crítico independente recalculou tudo com código próprio; correções aplicadas e conferidas por mim (`dados/conferencia_pos_revisao.txt`).

## Resposta curta

**Não é específica de prion.** O CpG principal do AIM2 (cg10636246) cai na COVID-19 tanto quanto na sCJD, e cai já na COVID leve. O classificador reconstruído dos 32 CpGs marca como "sCJD" bem mais COVID graves do que negativos, em todas as variantes testadas. O padrão aponta para **resposta à infecção (provavelmente interferon)**, não para gravidade em geral. Esses dados não respondem se doença grave **não infecciosa** reproduz o sinal.

## Coortes (sangue total, EPIC, betas processados pelos autores)

| Coorte | Grupos | Artigo |
|---|---|---|
| GSE179325 (primária) | 101 PCR negativos, 360 COVID leves, 113 COVID graves; coortes Discovery/Validation | Barturen et al., *Nat Commun* 2022, doi:10.1038/s41467-022-32357-2 |
| GSE199591 | 123 leves, 64 graves | Castro de Moura et al. |
| GSE174818 | 102 internados com COVID, 26 internados sem COVID (quadro respiratório; parte na UTI) | Balnis et al., *Clin Epigenetics* 2021, doi:10.1186/s13148-021-01102-9 |

Os "negativos" do GSE179325 **não são saudáveis**: são pessoas com sintomas, atendidas na emergência, com PCR negativo, sem infecção evidente e não internadas.

## Resultado 1 — AIM2

Δβ ajustado por idade, sexo e 6 frações celulares (EpiDISH RPC com intercepto, como o `DoRPC`; corrigido após a revisão do CodeRabbit, mudanças ≤ 0,003). A linha "grave − leve" também ajusta pela coorte (Discovery/Validation); com coorte, leve − negativo fica em −0,028 (cg10636246).

| Contraste | cg10636246 | cg17515347 |
|---|---|---|
| **sCJD − controle** (GSE156994, mesmo modelo) | −0,044 [−0,057; −0,031] | −0,061 [−0,083; −0,038] |
| COVID leve − negativo | −0,033 [−0,045; −0,020] | −0,034 [−0,059; −0,009] |
| COVID grave − negativo | −0,037 [−0,053; −0,022] | −0,065 [−0,096; −0,033] |
| **COVID grave − leve** (+ coorte) | **−0,003 [−0,016; +0,010], p = 0,64** | −0,030 [−0,055; −0,004], p = 0,02 |
| GSE199591 grave − leve | ausente na matriz dos autores | −0,050 [−0,079; −0,020] |
| GSE174818 COVID − não COVID (internados) | −0,039 [−0,052; −0,025] | −0,109 [−0,147; −0,071] |
| GSE174818 óbito − sobrevida | −0,004 [−0,018; +0,010] | −0,017 [−0,055; +0,022] |

- **cg10636246:** a queda aparece já na infecção leve. Os dados não mostraram diferença entre grave e leve nem entre óbito e sobrevida, mas os ICs não excluem diferenças pequenas (até cerca de ±0,015). A hipótese pré-registrada H3a ("marca gravidade", com tendência negativo > leve > grave) fica **não sustentada para este CpG**; não está refutada. H3b ("específico de prion", |Δβ| < 0,01 entre grave e negativo) fica **refutada**: o Δβ é −0,037 e o IC95% exclui −0,01.
- **cg17515347:** tem algum componente de gravidade, fraco e heterogêneo (some na coorte Validation, n = 15 graves).
- **Escala:** o nível basal do cg10636246 no EPIC (~0,11) é menos da metade do do 450K (~0,25). Em Δβ absoluto, o efeito é do mesmo tamanho da sCJD; em termos relativos, é cerca do dobro.
- **Robustez:** o Δβ grave − negativo do cg10636246 fica entre −0,030 e −0,044 com RPC, NNLS, neutrófilos em spline, só a faixa de neutrófilos comum aos grupos, coorte ou lâmina (revisor).
- **Infecção, não gravidade:** no GSE174818 os neutrófilos são iguais entre COVID e não COVID (0,84 × 0,85), mas o AIM2 cai só na COVID. Barturen et al. descrevem hipometilação de genes induzidos por interferon nos positivos; o AIM2 é um sensor do inflamassoma induzido por interferon. Isso é [suspeita] bem fundada, não demonstração.
- **EWAS Catalog:** o cg10636246 está entre os CpGs mais associados à PCR no sangue (Hillary et al., N = 17.936, p = 1,9×10⁻¹³⁸) e também a IMC, HDL e proteínas de fase aguda (Generation Scotland). Mais um argumento contra a especificidade, não prova de mecanismo.

## Resultado 2 — classificador congelado (desfecho primário pré-registrado)

Regressão logística L2 nos 32 CpGs disponíveis, treinada no GSE156994, ancorada na mediana dos controles de cada coorte. Sensibilidade de treino (validação cruzada de 10 partes): 0,77; especificidade 0,73.

| Variante | Negativos | Leves | Graves |
|---|---|---|---|
| **Pré-registrada** (treino em betas corrigidos para célula) | 32% [23–41] | 52% [47–57] | **82% [74–88]** |
| Sensibilidade, pós-hoc (treino em betas sem correção) | 22% | 28% | 62% |
| Revisor: efeito celular removido dos betas de COVID | 30–31% | — | 57–59% |
| Revisor: escala pelo DP dos negativos de COVID | 25% | 40% | 73% |

- O critério pré-registrado de não especificidade (graves ≥ 50% da sensibilidade de treino = 0,39) é atendido em **todas** as variantes. O critério de especificidade (graves ≤ negativos + 10 pontos) **nunca** é atendido.
- A magnitude não é estável: o excesso de positivos nos graves sobre os negativos vai de **+26 a +50 pontos**. Parte dos 82% vem da neutrofilia dos graves (positividade sobe com neutrófilos: OR 2,6 por +0,1, revisor) e da diferença de dispersão entre plataformas.
- Os 32% de positivos nos negativos refletem a especificidade fraca do próprio classificador (27% de falso-positivo já no treino), não um erro de ancoragem.
- **GSE174818** (exploratório): ancorado nos próprios não COVID, COVID 72/102 (71%) contra não COVID 9/26 (35%). O 0/26 da primeira rodada vinha de ancorar em outro lote e foi descartado.

## Desvios do pré-registro

1. **Atributos 32/38, não "os presentes no EPIC":** 36 dos 38 existem no EPIC; 4 deles foram removidos pelo controle de qualidade do GSE179325 (cg05740793, cg13965201, cg05001044, cg01084918).
2. **GSE199591:** faltam 11 dos 38 CpGs, inclusive o cg10636246. O AIM2 foi testado só pelo cg17515347, e a aplicação exploratória do classificador nessa coorte não foi feita.
3. **Pós-hoc:** a variante treinada em betas sem correção celular, o ajuste por coorte no GSE179325 e a ancoragem do GSE174818 nos próprios não COVID não estavam no pré-registro.
4. **Rótulo:** o script chama os grupos do GSE174818 de "UTI_COVID/UTI_SEM_COVID"; o correto é "internados com/sem COVID".

## O que é o quê

| Item | Categoria |
|---|---|
| AIM2 cai na COVID na mesma magnitude absoluta da sCJD, já na forma leve | extensão; refuta a especificidade de prion |
| Classificador marca graves acima de negativos (+26 a +50 pontos) | extensão; desfecho primário pré-registrado |
| AIM2 como marcador de resposta antiviral/interferon | hipótese (apoiada por GSE174818 e Barturen) |
| AIM2 não marca gravidade dentro da COVID; marca dentro da sCJD | observação; pede explicação (inflamação sistêmica tardia na sCJD?) |

## Próximo teste de maior valor

Aplicar o mesmo teste a **doença grave não infecciosa** e a **outra demência rapidamente progressiva**. Candidatos públicos a conferir: coortes de sepse bacteriana em sangue total (para separar vírus de inflamação), doença autoimune ativa (a busca no GEO trouxe GSE229738, doença de Still do adulto, 450K/EPIC) e qualquer série de metilação no sangue em Alzheimer ou demência com controles no mesmo lote. A pergunta passa a ser: o AIM2 na sCJD reflete inflamação sistêmica, infecção intercorrente na fase terminal (comum: pneumonia de aspiração) ou algo próprio do prion?

## Reprodução

```bash
cd research/teste_covid_aim2      # a partir da raiz do repositório
pip install -r requirements.txt   # ambiente desta pasta (inclui scikit-learn e rdata)
# matrizes processadas do GEO: GSE179325_B.Methylation.txt.gz, GSE199591_COVID_Matrix_processed.txt.gz, GSE174818_matrix_processed.csv.gz (+ series matrix)
python -I scripts/gera_lista_cpgs.py dados/cpgs38.txt centDHSbloodDMC.m.rda cpgs_alvo.txt   # 38 CpGs + 333 da referência EpiDISH
mkdir -p RECORTES
python -I scripts/extrai_cpgs.py GSE179325_B.Methylation.txt.gz cpgs_alvo.txt RECORTES/sub_GSE179325.tsv
python -I scripts/extrai_cpgs.py GSE199591_COVID_Matrix_processed.txt.gz cpgs_alvo.txt RECORTES/sub_GSE199591.tsv
python -I scripts/extrai_cpgs.py GSE174818_matrix_processed.csv.gz cpgs_alvo.txt RECORTES/sub_GSE174818.tsv
# as series matrix do GEO (GSE179325, GSE199591, GSE174818) ficam nesta pasta (.)
ARGS="RECORTES . GSE156994_series_matrix.txt.gz gse156994_betas_min.parquet ../execucao_onda1_v2.1/dados/gse156994_metadados.tsv centDHSbloodDMC.m.rda dados"
python -I scripts/teste_covid.py $ARGS
python -I scripts/conferencia_pos_revisao.py $ARGS   # grava dados/conferencia_pos_revisao.txt
```

Nota: os recortes `sub_GSE*.tsv` (CpGs extraídos das matrizes do GEO) não são versionados; regenere com `scripts/extrai_cpgs.py`. Os metadados e betas do GSE156994 vêm da onda 1 (PR #22, `research/execucao_onda1_v2.1/`).
