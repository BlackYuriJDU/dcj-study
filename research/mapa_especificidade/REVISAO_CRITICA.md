# Revisão crítica independente: RELATORIO_MAPA.md (mapa de especificidade da sCJD)

> Nota: esta revisão foi feita sobre a primeira versão do mapa, antes das correções (um modelo por contraste, ancoragem por lote, intercepto na deconvolução). Os números que ela cita podem diferir dos do relatório final.

**Data:** 11/12/2026. **Revisor:** independente, só leitura e recálculo. Scripts próprios em /tmp/revisor/ (r_a*.py, r_b.py, r_c*.py, r_numt.py, r_idat*.py, r_bs.py, r_clf.py, r_pares.py). Nenhum arquivo existente foi alterado.

**Veredito curto:** os números do relatório batem com as saídas do código, e os recálculos (b) e (c) batem. A conclusão principal (o AIM2 cai também em inflamação estéril, e nenhum dos 38 CpGs separa a sCJD de todas as condições) se sustenta. Mas três afirmações estão fortes demais: o Still "igual à sCJD", o contraste do Still "limpo" e a hipótese do DNA mitocondrial como "menos DNA mitocondrial". Os dados brutos das IDATs contrariam a forma proposta da hipótese.

---

## 1. Problemas encontrados

**1. O contraste Still − saudáveis não é "limpo": o modelo junta os dois arquivos. Gravidade: alta.**
- Evidência: `contraste_grupo` (mapa.py, l. 113–116) ajusta um único modelo com saudáveis, Still, sepse, linfoma e reação a droga (l. 146). As inclinações de idade, sexo e células saem também do arquivo DC, que foi normalizado à parte e inclui crianças (sepse a partir de 3 anos, linfoma a partir de 5). Com só saudáveis + Still (o mesmo arquivo), o Δβ do cg10636246 é **−0,024 [−0,043; −0,004]** (RLM, a mesma deconvolução) ou −0,026 (NNLS), contra os −0,035 [−0,054; −0,016] do relatório. Reproduzi os −0,0348 com o modelo conjunto, então a diferença vem só da especificação.
- Consequência: o Still dá cerca de 55–60% do efeito da sCJD, não "o mesmo". A queda continua significativa e a conclusão qualitativa se mantém.
- Correção: estimar cada contraste com os saudáveis e só o próprio grupo (ou com interação arquivo × covariáveis); refazer a tabela 2, o T3 e a busca de sobrevivente para o GSE229738; tirar "o mesmo que na sCJD" do resumo.

**2. A comparação de |Δβ| entre coortes ignora que cada uma está numa escala diferente. Gravidade: alta (afeta o critério de sobrevivente).**
- Evidência: o β mediano do AIM2 é 0,22 no GSE156994 (betas mínimos), cerca de 0,35 no GSE53740 e cerca de 0,08–0,11 no GSE229738. Para o cg15197458, só a normalização muda o efeito da sCJD de +0,043 (mínimos, sem chip) para +0,018 (autores, sem chip). O critério "IC abaixo de 50% do |Δβ da sCJD|" compara deltas de coortes processadas com betas mínimos, BMIQ+ComBat, SWAN e matrizes dos autores.
- Correção: como sensibilidade, repetir com efeito padronizado (Δ dividido pelo DP dos controles de cada coorte) e declarar no texto que o critério depende da escala. O pré-registro cita "normalizações diferentes" como limite, mas o relatório não liga isso ao critério.

**3. Os dados de intensidade não sustentam a hipótese das NumtS na forma "menos DNA mitocondrial". Gravidade: alta (conclusão nova além dos dados).**
- Evidência: veja a seção 3. Nas sondas de NumtS com sinal, o β sobe porque o canal **metilado (M) sobe cerca de 30–40%**. O canal não metilado (U) cai só 4–8% e a intensidade total não muda. A hipótese "menos mtDNA" prevê U em queda, M estável e total em queda.
- Correção: reescrever a seção 5 como "sinal de origem mitocondrial com mudança na razão M/U, mecanismo desconhecido". Citar como alternativas a conversão incompleta do mtDNA pelo bissulfito, uma metilação real do mtDNA ou um artefato de hibridização.

**4. A proposta de usar as "sondas do próprio DNA mitocondrial" é inviável. Gravidade: média.**
- Evidência: o manifesto do 450K (manifest_450k_clean.csv) só tem os cromossomos 1–22, X e Y. Não há sondas no chrM, e o EPIC v1 também não tem.
- Correção: montar o índice com as 24 sondas de NumtS de 50 nt idênticas ou quase idênticas ao chrM (lista em /tmp/revisor/numt_sondas.tsv) e com as intensidades brutas M e U.

**5. Os "sobreviventes contra neurodegeneração" vêm, em boa parte, de sondas problemáticas. Gravidade: média.**
- Evidência (rmsk da UCSC, hg19): cg13965201 fica dentro de um AluSx e cg05343106 num L1MC3; cg05740793 e cg05001044 ficam em NumtS. O cg13965201 é também o CpG mais dependente de chip: o efeito cai de 0,094 para 0,025 com o chip, e nos betas mínimos ele correlaciona acima de 0,8 com outros 15 dos 38, um grupo que some quando se tiram caso e chip. Restam o cg17714703 (que também sobe na inflamação) e o cg21393135 (efeito de 0,004).
- Correção: marcar sondas em repetições ou com hibridização cruzada (listas de Chen 2013 e Zhou 2017) e dizer que nenhum candidato "limpo" e com efeito útil sobrevive.

**6. O cg05740793 sobe no Alzheimer do GSE53740 quase como na sCJD. Gravidade: média.**
- Evidência: contrastes_38cpg.tsv mostra **+0,035 [+0,017; +0,054]** (n = 15) contra +0,038 na sCJD com chip. O grupo é descritivo pelo pré-registro, mas o relatório não fala disso ao vender o CpG "contra neurodegeneração". O cg05001044 também sobe na FTD (+0,013 [+0,002; +0,024]).
- Correção: relatar esses números na seção 4.

**7. O classificador foi treinado em betas corrigidos para células e aplicado em betas sem essa correção. Gravidade: média.**
- Evidência: o cabeçalho do GSE156994 diz "BMIQ … ComBat (Sentrix_ID, Sentrix_Position) … corrected using RefBase". As outras coortes entram sem correção celular, e o Still tem neutrófilos em 0,83 contra 0,67 nos saudáveis. Reproduzi 41/50 no Still. Removendo das coortes o efeito linear das células (inclinações estimadas só nos saudáveis), o Still cai para **32/50 (64%)**. A FTD não muda (64/121).
- Correção: declarar a assimetria e relatar a versão com correção celular. A conclusão ("não distingue Still") se mantém.

**8. O classificador ignora o lote no GSE53740, e a leitura da FTD depende do lote. Gravidade: média.**
- Evidência: positivos por lote, recalculados: controles 23/97 (24%) no lote 1 e 40/96 (42%) no lote 2; FTD 17/53 (32%) no lote 1 e 46/68 (68%) no lote 2. No lote 1, a FTD ficaria dentro de "saudáveis + 10 pontos". Além disso, o sexo "UNKNOWN" se concentra na FTD (49/121, contra 28/193 nos controles), o que sugere outra origem das amostras. FTD com sexo desconhecido: 63% positivos; com sexo conhecido: 44%.
- Correção: ancorar na mediana dos controles de cada lote e relatar por lote.

**9. Contradição interna na leitura final. Gravidade: média.**
- Evidência: o resumo diz que o sinal é de inflamação "que as neurodegenerações não têm", mas o próprio classificador marca 52% das FTD (pela regra, "não distingue") e 30% dos Alzheimer AIBL.
- Correção: dizer que o AIM2 não se mexe nas neurodegenerações, mas que o conjunto dos 38 se mexe parcialmente na FTD, provavelmente por lote/origem (item 8).

**10. A sensibilidade "sem células", pré-registrada, foi calculada mas não relatada. Gravidade: média.**
- Evidência: em aim2_mapa.tsv (sem células), FTD dá −0,022, Alzheimer AIBL −0,020, sCJD −0,059 e Still −0,057. Sem células, a FTD chega ao limiar de −0,02 da H-neurodegeneração.
- Correção: pôr essa coluna na tabela 2 e matizar "nenhum grupo chega a −0,02".

**11. A previsão de "inflamação geral" foi confirmada só em parte. Gravidade: baixa a média.**
- Evidência: o pré-registro previa Δβ ≤ −0,02 também no pós-operatório; deu −0,008 [−0,023; +0,007]. A sepse está confundida com o arquivo: dentro do arquivo DC, sepse − reação a droga = +0,010.
- Correção: escrever "confirmada no Still (inflamação estéril); não confirmada no pós-operatório (PBMC); indeterminada na sepse".

**12. Há metadados suspeitos no pareamento do GSE184047. Gravidade: baixa a média.**
- Evidência: 7 dos 46 pares têm sexo discordante entre T0 e POD no GEO (os códigos dos pares não são publicados aqui; podem ser conferidos nos metadados públicos da série). Idade e PCR batem. As 4 sondas de X do recorte não separam sexo, então não consegui verificar.
- Correção: checar com sondas de X/Y (XIST e chrY) na matriz completa. Se forem pares trocados, excluí-los.

**13. Desvios e imprecisões menores. Gravidade: baixa.**
- O pré-registro fala em 6 frações celulares; o código usa 5 mais o intercepto. É equivalente e deve ser dito.
- Atributos com mais de 10% de dados ausentes saem do classificador (l. 225), o que não estava previsto.
- O Alzheimer do GSE53740 (n = 15) é "só descrição" pelo pré-registro, mas entra na lista dos que "não distingue".
- A janela do chr11 no posthoc_numt.py (10.525.000–10.537.000) é cinco vezes maior que a NumtS de fato (10.529.434–10.531.827). Por isso aparecem "27 sondas" e "25 de 27"; dentro das NumtS são 24, e **24 de 24** sobem (diferença bruta).
- No resumo, "Dois deles (cg05740793 e o cg05001044…)" está errado, porque o cg05001044 não é um dos 4.
- A sepse e o linfoma incluem crianças, o que não foi declarado.
- No GSE53740, o sexo desconhecido está desbalanceado por diagnóstico (item 8).

**14. A concordância das "duas fontes" com chip não é independente. Gravidade: baixa.**
- Evidência: os betas dos autores já passaram por ComBat no chip. Sem chip no modelo, eles já dão +0,018 para o cg15197458. Isso confirma o problema de chip, mas não é uma replicação.
- Correção: escrever assim.

**15. A confusão por chip é real e grande; o relatório acerta, mas subestima. Gravidade: informativa.**
- Evidência: a era dos chips (série 3998/3999 contra 1009–1011) desequilibra casos e controles. No chip 3999423019 há 8 casos e 1 controle; no 3999431113 e no 3999431134, 9 e 1. Nos betas mínimos, 15 dos 38 CpGs formam um bloco com r > 0,8 que some ao tirar caso e chip.
- Correção: usar chip (ou ComBat com caso protegido) como padrão em toda referência sCJD a partir dos betas mínimos.

---

## 2. Recálculos (código próprio)

| Item | Meu valor | Relatório/saída | Bate? |
|---|---|---|---|
| (a) AIM2 cg10636246, Still − saudáveis, mesmo modelo do mapa.py (conjunto) | −0,0348 [−0,0538; −0,0158] | −0,0348 | Sim |
| (a) idem, só saudáveis + Still (RLM / NNLS) | −0,0235 [−0,043; −0,004] / −0,0264 [−0,045; −0,008] | — | **Diverge (item 1)** |
| (a) idem, sem células | −0,057 [−0,072; −0,042] | −0,0568 | Sim |
| (a) FTD − controles, GSE53740 (idade, sexo com nível desconhecido, lote, células; RLM / NNLS) | −0,0118 [−0,032; +0,008] / −0,0105 [−0,031; +0,009] | −0,013 [−0,032; +0,006] | Sim (diferença pequena: o mapa.py ajusta PSP e AD juntos) |
| (b) cg15197458 sCJD, mínimos, sem chip / com chip | +0,0427 [+0,025; +0,061] / +0,0157 [+0,008; +0,023] | +0,043 / +0,016 | Sim |
| (b) idem, betas dos autores, sem chip / com chip | +0,0184 / +0,0160 | +0,016 (com chip) | Sim |
| (c) r(cg05740793, cg05001044), GSE156994 | Pearson 0,892 (mínimos), 0,914 (autores); Spearman 0,915 | 0,89 | Sim |
| (c) idem, só controles / só casos | 0,887 / 0,823 | — | — |
| (c) r parcial (caso, idade, sexo, chip, células) | 0,874 (mínimos), 0,883 (autores) | — | Robusto |

O r = 0,89 não vem de caso, chip nem células. Entre os 703 pares dos 38 CpGs, porém, 53 têm |r| ≥ 0,89 nos betas brutos (efeito de chip). Depois de tirar caso e chip, **só o par NumtS** continua acima de 0,8. A especificidade do par se mantém; o nulo de "CpGs ao acaso" do relatório era fraco, mas a conclusão sobrevive.

---

## 3. Hipótese das NumtS (sinal de DNA mitocondrial)

**O que a favorece (verificado):**
- O CpG das sondas cg05740793 e cg05001044 cai em 50 nt idênticos ao chrM (0 diferenças), em posições distantes do genoma mitocondrial (cerca de 1316, 4621, 6762 e 9139 no hg19).
- As 24 sondas dentro das duas NumtS sobem na sCJD (22 de 24 com chip), e o efeito é maior nas de β baixo (cerca de 0,2), dominadas pelo sinal mitocondrial.
- Há uma dose-resposta fraca: quanto menos idêntica ao chrM, menor a correlação (Spearman −0,30).
- Como os sítios estão espalhados pelo mtDNA, um único SNP de haplogrupo é improvável. Um fator comum ao mtDNA inteiro é mais parcimonioso.

**O que a contraria (teste novo, intensidades brutas das 219 IDATs, log2, com chip, idade e sexo; normalizado pela mediana de 5.000 sondas tipo II por canal; o resultado é o mesmo sem normalização):**

| Sonda | U (não metilado) | M (metilado) | Total |
|---|---|---|---|
| cg05740793 | −0,05 (p = 0,04) | **+0,37 (p = 1e-8)** | +0,01 (p = 0,6) |
| cg05001044 | −0,10 (p = 0,01) | **+0,37 (p = 1e-5)** | −0,02 (p = 0,6) |
| cg01070250 | −0,09 | **+0,45 (p = 2e-13)** | +0,01 |
| AIM2 (controle positivo de mudança real) | +0,17 | −0,39 | +0,01 |

"Menos mtDNA" prevê U em queda forte, M estável e total em queda. O que aparece é M subindo com o total constante, o mesmo padrão de uma mudança real de metilação. Portanto a hipótese, como está escrita, é **pouco provável**. Um sinal de origem mitocondrial com outra razão M/U continua plausível.

**Confusores e o que cada um prevê:**
- **Conversão incompleta do mtDNA pelo bissulfito.** O mtDNA circular e superenovelado converte mal, e o C não convertido é lido como "metilado". Isso prevê M subindo com o total constante, que é exatamente o observado. A eficiência depende da integridade, extração e armazenamento do DNA, que podem diferir entre casos de arquivo e controles. Os controles de conversão do array (BS I/II) não diferem por grupo (p = 0,23–0,45) e não explicam o efeito, mas medem DNA nuclear sintético, não mtDNA. **É o principal concorrente.**
- **Plaquetas.** Não têm núcleo e carregam mtDNA. Mais plaquetas significam mais U mitocondrial e β mais baixo. Isso prevê mudança em U e no total, o que não aparece. Concorrente fraco.
- **Composição celular.** O mtDNA por célula varia por tipo celular (neutrófilo < linfócito). O cg05740793 correlaciona r = 0,40 com a fração de neutrófilos, que está mais alta nos casos (0,67 contra 0,57). O ajuste linear tira cerca de 20% do efeito (0,047 → 0,038). O EpiDISH não capta neutrófilos imaturos nem plaquetas, então pode sobrar confusão.
- **Hibridização cruzada.** É o próprio mecanismo da hipótese. Essas sondas provavelmente estão nas listas de sondas a mascarar; não verifiquei.
- **Lote.** O efeito resiste ao chip como efeito fixo. Data de coleta e de extração não estão disponíveis e podem estar confundidas com o caso.

**Testes que refutariam:**
1. A comparação de intensidades acima já refuta a versão "menos cópias". Ela deveria entrar no relatório.
2. Medir o mtDNA por qPCR (ND1/B2M) em uma fração das mesmas amostras de DNA. Se o número de cópias não diferir, ou não correlacionar com o índice NumtS, a hipótese de quantidade cai.
3. Para separar conversão de metilação real: sequenciar com bissulfito, após linearizar o mtDNA, uma região de mtDNA que contenha o CpG da sonda, em casos e controles. Se a diferença sumir com a linearização, era conversão.
4. Fazer o índice NumtS em M e U nas coortes com IDAT e em sangue com plaquetas conhecidas. Se ele acompanhar data de extração ou lote e não a doença, cai.

---

## 4. Avaliação das conclusões

- **"O AIM2 não é específico de prion nem de infecção":** sustentada. A queda no Still é real, mas do tamanho de cerca de 55–60% da sCJD, não igual (item 1). A sepse não é interpretável fora do arquivo; dentro dele, sepse ≈ reação a droga. A sCJD terminal também é estado inflamatório (internação, infecções intercorrentes), o que reforça a leitura de "inflamação" em vez de "prion".
- **"Nas neurodegenerações o AIM2 quase não se mexe":** sustentada com células. Sem células, a FTD e o Alzheimer AIBL chegam a −0,02 (item 10).
- **"Nenhum dos 38 separa a sCJD de todas as condições":** sustentada, e por mais de um caminho: chip, escala (item 2) e contraste do arquivo DC. É robusta mesmo sem a análise pós-hoc de chip, porque o critério é frágil para os dois sobreviventes pré-registrados.
- **"Pode ter valor para separar sCJD de PSP/FTD/Alzheimer":** fraca. Os candidatos estão em NumtS, Alu e L1 (item 5); o cg05740793 sobe no Alzheimer do GSE53740 (item 6); o classificador marca 52% das FTD, dependendo do lote (item 8); e tudo carrega a maldição do vencedor. Hoje isso é hipótese, não achado.
- **"O sinal do sangue é sobretudo inflamação sistêmica":** razoável para o AIM2 e para a maior parte dos CpGs que imitam Still/COVID grave (fração mediana +0,6 a +0,8). Mas "sobretudo" deveria vir com a ressalva de que uma parte dos 38 é artefato de chip (bloco de 15 CpGs) e outra é sinal mitocondrial ou de sondas repetitivas, não inflamação.
- **Próximos passos:** o item 2 do relatório ("índice com sondas do mtDNA") precisa ser trocado pelos testes da seção 3, porque o 450K não tem sondas no chrM. A coorte independente de sCJD continua sendo o teste decisivo.

**PubMed (11/12/2026):** buscas por "Creutzfeldt-Jakob mitochondrial DNA copy number blood" e por NumtS em arrays de metilação não deram resultado, o que é coerente com o relatório. Isso não prova ausência de literatura.
