# sangue-metilacao — finding

## Pergunta

A assinatura de metilação do sangue da sCJD (AIM2 cg10636246 e 38 CpGs de Dabin et al. 2020) é específica de doença priônica?

## O que sabemos

- **Estabelecido:** o AIM2 cai também na COVID-19, com Δβ da mesma ordem que na sCJD, e na doença de Still, com cerca de 55% do efeito da sCJD. Na sCJD, `sangue-metilacao:ref:aim2_scjd` = -0.0438; na COVID grave, `sangue-metilacao:covid:aim2_grave` = -0.0373; na COVID leve, `sangue-metilacao:covid:aim2_leve` = -0.0326; na doença de Still, `sangue-metilacao:mapa:aim2_still` = -0.0244 (`sangue-metilacao:claim:001`).
- **Estabelecido:** o classificador congelado dos 38 CpGs marca como sCJD a maioria dos pacientes com COVID grave (`sangue-metilacao:covid:classif_grave` = 0.823) e com Still (`sangue-metilacao:mapa:classif_still` = 0.820) (`sangue-metilacao:claim:002`).
- **Indeterminado:** sepse, linfoma T e reação a droga, tanto no Δβ do AIM2 quanto no classificador (sepse: `sangue-metilacao:mapa:classif_sepse` = 0.773). Esses pacientes estão num arquivo normalizado à parte dos saudáveis, sem amostra em comum, então o contraste mistura doença e arquivo (`research/mapa_especificidade/RELATORIO_MAPA.md`, §1 e §2).

## O que sugerimos

- **Sugerido:** a assinatura acompanha inflamação sistêmica ou infecção, não prion. Dentro da sCJD, o AIM2 acompanha a escala MRC (`research/execucao_onda1_v2.1/RELATORIO.md`, §4). Dentro da COVID, o cg10636246 não mostrou diferença entre grave e leve (−0,003 [−0,016; +0,010]) nem entre óbito e sobrevida; o IC não prova igualdade. O cg17515347 tem contraste grave − leve (−0,030, p = 0,02) que some na coorte Validation (`research/teste_covid_aim2/RELATORIO_COVID.md`, Resultado 1). Por isso a leitura é "inflamação", não "gravidade em geral"; o gradiente na sCJD pode refletir inflamação sistêmica tardia.

## O que não sabemos

- **Não sustentado:** CpG específico de doença priônica. Com o chip no modelo, `sangue-metilacao:mapa:sobreviventes_chip` = 0 sobreviventes contra todas as doenças não priônicas (`sangue-metilacao:claim:003`).
- Se uma coorte independente de sCJD, com controles e doenças graves processados no mesmo lote, mostraria algum CpG específico.

## Evidência (claims)

- `sangue-metilacao:claim:001` — AIM2 não é específico (COVID, Still).
- `sangue-metilacao:claim:002` — o classificador congelado marca COVID grave, Still e sepse como sCJD.
- `sangue-metilacao:claim:003` — nenhum dos 38 CpGs sobrevive com o chip no modelo.

## Números citados

| number_id | valor | evidence_id |
|---|---|---|
| `sangue-metilacao:ref:aim2_scjd` | -0.0438 | `sangue-metilacao:ref:aim2_scjd` |
| `sangue-metilacao:covid:aim2_grave` | -0.0373 | `sangue-metilacao:covid:aim2_grave` |
| `sangue-metilacao:covid:aim2_leve` | -0.0326 | `sangue-metilacao:covid:aim2_leve` |
| `sangue-metilacao:covid:classif_grave` | 0.823 | `sangue-metilacao:covid:classif_grave` |
| `sangue-metilacao:mapa:aim2_still` | -0.0244 | `sangue-metilacao:mapa:aim2_still` |
| `sangue-metilacao:mapa:classif_still` | 0.820 | `sangue-metilacao:mapa:classif_still` |
| `sangue-metilacao:mapa:classif_sepse` | 0.773 | `sangue-metilacao:mapa:classif_sepse` |
| `sangue-metilacao:mapa:sobreviventes_chip` | 0 | `sangue-metilacao:mapa:sobreviventes_chip` |

## Limites e licença

- Matrizes públicas do GEO; nenhum dado de paciente além do publicado; rótulos de amostras com sexo discordante não são publicados.
- Coortes, plataformas e laboratórios diferentes; resultado de não especificidade, não de igualdade de efeito.

## Próximo passo

- Eixo fechado como biomarcador. Só uma coorte independente de sCJD processada junto com controles e doenças graves reabriria a pergunta.
