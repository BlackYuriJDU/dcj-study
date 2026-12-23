# 08 · Poder pré-clínico da sCJD (conferência cega)

Todos os números saem de `codigo/` e estão nas tabelas de `resultados/`. As entradas são apenas as do prompt.

**Modelo.** Uma pessoa com idade *a* na coleta vira caso se o início dos sintomas cair em [0, W] anos depois da coleta. A taxa de início na idade *x* é a taxa de mortalidade na idade *x* + 4,1/12 (o óbito vem 4,1 meses depois). As taxas são constantes por faixa de 5 anos: abaixo de 45 anos vale a de 45–49, e de 90 em diante a de 85–89. A idade é uniforme dentro de cada década, não há mortalidade competitiva, e a integral é numérica com passo de 1 dia. Conferi o UK Biobank com W = 2 por integração exata faixa a faixa: deu 3,535, igual.

## Prompt 1 — casos esperados (`p1_casos_esperados_por_janela.csv`)

| Janela | UK Biobank | CKB linha de base | CKB ressurvey | Total |
|---|---|---|---|---|
| 2 anos | 3,54 | 2,59 | 0,10 | **6,2** |
| 5 anos | 9,89 | 7,15 | 0,28 | **17,3** |

Nas duas janelas o total fica **abaixo de 20**. O ressurvey foi somado como amostras adicionais com a mesma distribuição de idade, como o prompt pede. Na prática são as mesmas pessoas, coletadas mais velhas, então parte desses casos se sobrepõe à linha de base.

## Prompt 2 — conferência com o observado (`p2_obitos_esperados_vs_observados_UKB.csv`)

Com recrutamento uniforme de abril de 2006 a julho de 2010 e seguimento até 31/08/2024 (média de 16,3 anos), o modelo espera **42,7 óbitos por sCJD**. Foram observados 52 óbitos com A81.0, o que dá O/E = 1,22 (IC 95% de 0,91 a 1,60; P(X ≥ 52) = 0,09).

**O modelo é compatível.** O observado inclui todas as formas de CJD, mas a sCJD é a grande maioria. Se 80–90% dos 52 forem sCJD, O/E fica entre 0,97 e 1,10.

Dois fatores puxam o esperado do modelo para cima, e por isso o observado ficar um pouco acima é até um bom sinal para a calibração das taxas:
- não há mortalidade competitiva, e com 16 anos de seguimento muitos participantes morrem de outras causas;
- o UK Biobank tem viés de voluntário saudável.

## Prompt 3a — tamanho amostral (`p3a_tamanho_amostral_por_idade.csv`)

| Idade na coleta | Pessoas para 20 casos, W = 2 | W = 5 |
|---|---|---|
| 55 | 4,09 milhões | 1,55 milhão |
| 65 | 1,37 milhão | 544 mil |
| 75 | 1,11 milhão | 455 mil |

## Prompt 3b — revisão cética

**1. A suposição que mais mudaria a conclusão é a própria janela pré-clínica, ou seja, até quando antes do início o biomarcador seria detectável.**
- Se o sinal no sangue só aparece semanas ou poucos meses antes do início, mesmo a janela de 2 anos é generosa demais e os casos úteis caem quase a zero.
- Se, ao contrário, aparecesse 10 anos antes, os dois biobancos somariam 40,7 casos esperados (contra 17,3 com W = 5). Aí a conclusão "não bastam" deixaria de valer. Ou seja, ela depende de o biomarcador não ser detectável tão cedo.

**2. Suposições que tornam o resultado otimista, e não apenas generoso:**
- **Sem mortalidade competitiva:** superestima os casos, pouco em 2–5 anos, mas muito no seguimento longo do Prompt 2.
- **Taxas francesas aplicadas à China:** a vigilância e a confirmação de sCJD na China tendem a ser menos completas, então os 7–9 casos do CKB são provavelmente um teto.
- **Toda a coorte tem amostra utilizável:** supõe sangue disponível, bem preservado e liberado para todos os casos. Essas perdas reduzem os casos analisáveis.
- **Taxa de mortalidade como taxa de incidência:** está correto na sCJD (letalidade ≈ 100%), mas a conferência do Prompt 2 mistura formas de CJD.
- **Ressurvey contado como amostras novas:** infla um pouco o CKB.

**3. O que é só "generoso" e não muda a conclusão:** a idade uniforme dentro da década e a duração fixa de 4,1 meses (mudar a duração só desloca a idade alguns meses).

**Conclusão.** Com as entradas dadas, um ou dois biobancos rendem de 6 a 17 casos, abaixo de 20 mesmo sob suposições generosas. A conclusão "não bastam" é robusta para janelas de até cerca de 5 anos. Só mudaria se o biomarcador fosse detectável muitos anos antes do início (com W = 10, seriam 40,7 casos esperados).
