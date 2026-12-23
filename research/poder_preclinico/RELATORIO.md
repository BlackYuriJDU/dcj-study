# Poder pré-clínico: quantos casos de sCJD os biobancos já guardam perto do início?

Cálculo de viabilidade, não achado biológico. Plano e regra fixados antes do
cálculo em [`PLANO.md`](PLANO.md) (commit separado).

## Resposta curta

Nos dois maiores biobancos com sangue guardado (UK Biobank e China Kadoorie
Biobank, ~1 milhão de pessoas), esperam-se cerca de **6 casos de sCJD com uma
amostra colhida até 2 anos antes do início** (7,6 no pior caso recalibrado) e
cerca de 17 até 5 anos antes (21 no pior caso). A regra fixada (<20 na janela
de 2 anos) manda **parar a frente como análise própria**: nenhum biobanco
sozinho, nem os dois somados, tem casos suficientes para descobrir ou validar
um biomarcador pré-clínico. Para 20 casos na janela de 2 anos é preciso ter
amostrado ~1,4 milhão de pessoas de 65 anos (4,1 milhões aos 55).

## Resultados

| Coorte | n | Casos com amostra ≤2 anos antes | ≤5 anos antes |
|---|---|---|---|
| UK Biobank (2006–2010, 40–69 anos) | 503.317 | 3,5 | 9,9 |
| China Kadoorie Biobank (2004–2008, 30–79) | 512.891 | 2,6 | 7,1 |
| CKB, ressurvey de 2008 | 19.802 | 0,1 | 0,3 |
| **Total** | | **6,2** | **17,3** |
| Total no pior caso (×1,22, abaixo) | | 7,6 | 21,1 |

Os totais são limite superior de casos distintos (ver Limitações, ressurvey).
P(≥20 casos distintos) sob Poisson no pior caso, como limite superior (a média
usada já é limite superior): 0,00013 na janela de 2 anos; 0,63 na de 5
(arredondados para cima).
A conclusão forte vale para a janela de 2 anos, a da regra fixada. Na de 5 anos
o pior caso (21,1) passa do limite: ali o resultado está **no limite e
provavelmente insuficiente**, não claramente abaixo, e depende de o sinal no
sangue existir 5 anos antes, o que ninguém mostrou.

O subconjunto com proteômica plasmática já medida (UKB-PPP, 54.219 pessoas,
Sun et al. 2023, 10.1038/s41586-023-06592-6) teria, pela mesma proporção,
~0,4 caso na janela de 2 anos.

**Conferência externa.** O modelo prevê 42,7 óbitos por sCJD no UK Biobank até
31/08/2024; o Showcase (versão ago/2025, campo 40001) lista 52 óbitos com causa
básica CID-10 A81.0, que inclui todas as formas de CJD (genética, iatrogênica,
variante). Razão observado/esperado ≤1,22: dentro da faixa fixada (30–100), e o
pior caso acima multiplica tudo por 1,22 como se todo A81.0 fosse esporádico.

## Leitura

1. **Já existe quem olha esses casos.** O projeto 823929 do UK Biobank
   (Simon Mead, UCL, desde 02/10/2025) analisa retrospectivamente os
   participantes que morreram de sCJD, inclusive biomarcadores. Com ~3–4 casos
   na janela de 2 anos, esse projeto pode descrever casos, mas não estimar
   sensibilidade com precisão útil (com 4 casos, um IC 95% de Clopper-Pearson
   para 4/4 positivos vai de 40% a 100%). Este cálculo serve para dimensionar
   uma colaboração, não para repetir o trabalho deles.
2. **A frente vira consórcio.** Pela regra fixada, a análise sai do UKB e da
   CKB e passa a ser colaboração. Um consórcio de vários biobancos (UK Biobank,
   CKB, FinnGen, All of Us, Estônia, HUNT, etc.) precisa somar participantes
   suficientes nas idades certas: ~1,4 milhão de pessoas amostradas aos 65 anos
   para 20 casos na janela de 2 anos, ou ~0,5 milhão na de 5 anos. Esse é o
   item 8 do plano mestre (consórcio federado), agora com número. Isto é uma
   contagem de casos, não um cálculo de poder de descoberta ou validação de um
   biomarcador específico.
3. **A janela biológica no sangue é desconhecida.** O dado de 2 anos vem de
   RT-QuIC no líquor de portadores de E200K; biobancos guardam plasma/soro.
   Se o sinal no sangue aparecer só meses antes, os casos úteis caem ainda mais.
   Nada aqui prova que exista sinal pré-clínico no sangue na sCJD.
   No sentido oposto (ressalva levantada pela conferência cega 09): se o sinal
   fosse detectável 10 anos antes do início, os dois biobancos somariam
   40,7 casos esperados (limite superior, sem pior caso), e a conclusão
   "não bastam" deixaria de valer. Ela depende, portanto, de o biomarcador não
   ser detectável tão cedo, o que hoje também ninguém mostrou.

## Limitações

- Taxas da França aplicadas ao Reino Unido e à China; a incidência relatada na
  China é menor, então os 2,6 casos da CKB são provavelmente superestimados.
- Sem mortalidade competitiva e com taxa de 45–49 abaixo de 45: ambos inflam
  o esperado (escolha deliberada, ver PLANO.md).
- Idade uniforme dentro de cada década.
- Só a amostra da linha de base (e o ressurvey de 2008 da CKB). Visitas
  repetidas do UK Biobank não entraram por falta de número verificado; elas
  somam pessoas mais velhas e podem acrescentar alguns casos (para dobrar o
  total da janela de 2 anos seriam precisas ~426 mil amostras adicionais aos 65
  anos, em pessoas cuja janela não se sobreponha à da linha de base).
- O ressurvey da CKB reamostra participantes da linha de base; uma pessoa pode
  contar nas duas janelas. Por isso os totais são **limite superior** de casos
  distintos (o ressurvey soma só 0,10 e 0,28 caso, sem efeito na decisão).
- Duração de 4,1 meses é mediana; a variação muda o resultado em décimos.

## Conferência cega

O pacote 09 (só os prompts, sem gabarito) foi rodado de forma independente no
Claude Science em 15/12/2026. Os números bateram dentro da tolerância de 2%
(ver `verificacao/09-poder-preclinico/` e `verificacao/CONCORDANCIA.md`). A
conferência acrescentou a sensibilidade de 10 anos acima e lembrou que, se
80–90% dos 52 óbitos A81.0 forem sCJD, a razão observado/esperado fica entre
0,97 e 1,10.

## Reproduzir

```bash
.venv/bin/python research/poder_preclinico/scripts/poder_preclinico.py research/poder_preclinico/resultados/poder.json
.venv/bin/python -m pytest -q tests/test_poder_preclinico.py
```

Saídas: `resultados/poder.json` e `resultados/poder.txt`.

## Fontes

- Denouel et al. 2023, Eur J Epidemiol, 10.1007/s10654-023-01004-5, Tabela S1.
- UK Biobank, "Our participants" e "Data providers and dates"; Showcase campos 40001, 40000 (consultados em 15/12/2026).
- Chen et al. 2011, Int J Epidemiol, 10.1093/ije/dyr120, Tabela 1.
- Série do Reino Unido 2011–2021, Age Ageing 2024, PMC11070723.
- Mok et al. 2026, medRxiv, 10.64898/2026.11.03.26367164.
- Projeto UK Biobank 823929 (página pública do projeto).
