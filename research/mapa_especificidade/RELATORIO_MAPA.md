# Mapa de especificidade da assinatura de metilação da sCJD no sangue

**Data:** 11/12/2026. **Pré-registro:** PRE_REGISTRO.md, SHA-256 a36089590db9…f98f8, carimbo 14:20:35 UTC, gravado antes de baixar os betas.
**Estado:** final, após revisão crítica independente (REVISAO_CRITICA.md) e correções. Os números abaixo são os da versão corrigida de scripts/mapa.py, com um modelo por contraste.

## 0. Resumo
- **Nenhum dos 38 CpGs separa a sCJD de todas as condições testadas.** Isso vale por todos os caminhos: com o chip no modelo, nas duas fontes de betas do GSE156994 e em escala padronizada. O critério pré-registrado, sem chip, chegou a apontar 2 CpGs (cg15197458 e cg04757081). Só que o efeito deles na sCJD estava inflado pelo efeito de chip: cai de +0,045 para +0,016 quando o chip entra no modelo.
- **O AIM2 (cg10636246) cai em inflamação estéril, não só em infecção.**
  - Na doença de Still do adulto, contra os saudáveis do mesmo arquivo: −0,024 [−0,044; −0,005], cerca de 55% do efeito da sCJD (−0,044).
  - Na COVID: −0,033 a −0,037.
  - Na sepse, no linfoma T e na reação a droga: −0,013, −0,027 e −0,023, com ICs que tocam o zero; esses grupos estão em outro arquivo de normalização.
- **Nas neurodegenerações o AIM2 quase não se mexe:** PSP −0,003, FTD −0,013, Alzheimer AIBL −0,014. Os ICs da FTD e do Alzheimer AIBL excluem o efeito da sCJD. O Alzheimer do GSE53740 (−0,032, n = 15) é impreciso.
- **Cirurgia grande (PBMC, pareado):** não há queda média (−0,008). Só os pacientes com PCR alta tendem a cair (−0,017; interação p = 0,006).
- **Classificador dos 38 CpGs:** marca como sCJD 82% dos Still, 77% das sepses e 82% dos COVID graves, contra 12% dos saudáveis. Também marca 45% das FTD (ancorado por lote) contra 31% dos controles, e 30% dos Alzheimer AIBL contra 15%.
- **Contra neurodegeneração apenas**, a lista de CpGs que passam vai de 4 a 25 conforme a escala e a fonte de betas. Não é robusta.
- **Leitura:** o sinal de metilação do sangue na sCJD se comporta como inflamação sistêmica. A sCJD terminal também é um estado inflamatório, enquanto as neurodegenerações crônicas têm pouco desse sinal. Por isso a assinatura não funciona como teste específico de prion. Também não serve para separar a sCJD de encefalite autoimune ou infecção, que são diagnósticos diferenciais da demência rápida.
- **Achado lateral:** dois dos 38 CpGs (cg05740793 e cg05001044) ficam em segmentos de DNA mitocondrial inseridos no genoma nuclear (NumtS) e sobem juntos na sCJD (r = 0,89).
  - A hipótese "menos DNA mitocondrial no sangue" ficou pouco provável depois que o revisor mediu as intensidades brutas.
  - O concorrente mais forte é a conversão incompleta do DNA mitocondrial pelo bissulfito, um artefato de preparo da amostra.
  - Se for isso, parte da assinatura reflete diferença de manuseio entre casos e controles.

## 1. Dados e o que mudou em relação ao plano
| Coorte | O que se verificou ao abrir | Consequência |
|---|---|---|
| GSE229738 | Dois arquivos normalizados à parte: saudáveis + Still (AOSD) e sepse + linfoma + reação a droga (DC). Nenhuma amostra aparece nos dois. "SAMPLE 169" está duplicada (r = 0,986) e "SAMPLE 160" falta; as duas cópias foram retiradas e a sepse ficou com 22. Há crianças na sepse (a partir de 3 anos) e no linfoma (a partir de 5). | Só Still − saudáveis é limpo. Os outros contrastes contra saudáveis misturam doença e arquivo. Acrescentei contrastes dentro do arquivo DC. |
| GSE184047 | Valores M (minfi + SWAN); o material é **PBMC**, não sangue total. | Converti para β. Vale só para células mononucleares. O GEO mostra sexo discordante entre T0 e o pós-operatório em 7 dos 46 pares; não pude conferir com X/Y. |
| GSE53740 | 450K com dois lotes; quase todo o Alzheimer está no lote 2. 96 amostras têm sexo "UNKNOWN", 49 delas na FTD. | Classificador ancorado por lote (pós-revisão). |
| GSE153712 | Matriz transposta, sem idade. | Recorte por coluna. A sensibilidade com ELOVL2 não muda nada. |

Desvios declarados:
- filtro de 90% de presença para os atributos do classificador;
- **um modelo por contraste** (na primeira versão, um modelo único com todos os grupos da coorte; apontado pelo revisor);
- tudo das seções 4 a 6 do script é pós-hoc;
- deconvolução EpiDISH RPC com intercepto, como o `DoRPC` do EpiDISH (apontado pelo CodeRabbit no PR do teste COVID); as tabelas abaixo já usam a versão corrigida. A correção mexeu sobretudo nos grupos entre arquivos do GSE229738 (linfoma de −0,046 para −0,027; reação a droga de −0,041 para −0,023) e deixou o Still e as neurodegenerações praticamente iguais.

## 2. AIM2 (cg10636246): Δβ contra saudáveis da mesma coorte
Ajuste por idade, sexo e 5 frações celulares; um modelo por contraste.

| Grupo | Δβ [IC95%] | n |
|---|---|---|
| sCJD (GSE156994, referência) | −0,044 [−0,057; −0,031] | 114 × 105 |
| Still do adulto (mesmo arquivo) | −0,024 [−0,044; −0,005] | 50 × 50 |
| Sepse (entre arquivos) | −0,013 [−0,039; +0,012] | 22 × 50 |
| Linfoma T (entre arquivos) | −0,027 [−0,058; +0,003] | 24 × 50 |
| Reação a droga (entre arquivos) | −0,023 [−0,051; +0,006] | 24 × 50 |
| Sepse − reação a droga (mesmo arquivo) | +0,004 [−0,014; +0,021] | 22 × 24 |
| Pós − pré-operatório (PBMC, pareado) | −0,008 [−0,023; +0,007] | 46 pares |
| idem, só PCR alta | −0,017 [−0,038; +0,005] | 21 |
| COVID leve / grave (teste anterior) | −0,033 / −0,037 | 360 / 113 × 101 |
| PSP | −0,003 [−0,034; +0,028] | 43 × 193 |
| FTD | −0,013 [−0,033; +0,007] | 121 × 193 |
| Alzheimer (GSE53740) | −0,032 [−0,080; +0,015] | 15 × 193 |
| CCL (AIBL) | +0,003 [−0,012; +0,018] | 94 × 471 |
| Alzheimer (AIBL) | −0,014 [−0,026; −0,002] | 161 × 471 |

Sem ajuste celular, a FTD vai a −0,020 e o Alzheimer AIBL a −0,020 (aim2_mapa.tsv). Parte da pequena queda nas neurodegenerações acompanha a composição celular.

Previsões pré-registradas:
- **"Inflamação geral":** confirmada em parte. O Still confirma; o pós-operatório em PBMC não; a sepse, o linfoma e a reação a droga ficam indeterminados (efeitos menores e ICs que tocam o zero, em outro arquivo).
- **"Só antiviral/interferon":** refutada como explicação única, porque o Still não é infecção.
- **"Neurodegeneração":** não confirmada.

## 3. Classificador congelado (taxa de "sCJD", IC95% de Wilson)
| Coorte | Grupo | Taxa | Referência da mesma coorte |
|---|---|---|---|
| GSE229738 (29 atributos) | Still | 41/50 = 82% [69; 90] | saudáveis 6/50 = 12% |
| | Sepse (entre arquivos) | 17/22 = 77% [57; 90] | |
| | Reação a droga / linfoma T | 42% / 33% | |
| GSE184047 (36) | Pós-operatório | 15/46 = 33% | pré: 14/46 = 30% |
| GSE53740 (38), ancorado por lote | FTD | 54/121 = 45% [36; 54] | controles 59/193 = 31% |
| | Alzheimer (descritivo) | 7/15 = 47% | |
| | PSP | 13/43 = 30% | |
| GSE153712 (36) | Alzheimer | 48/161 = 30% [23; 37] | saudáveis 72/471 = 15% |
| | CCL | 17/94 = 18% | |

- **Limiar:** a sensibilidade de treino é 0,76–0,79, então "não distingue" começa em 38–39%.
- **Leitura pela regra pré-registrada:** a assinatura não distingue a sCJD de Still, sepse e reação a droga.
- **FTD:** fica no limiar, 45% no total (51% no lote 2, 36% no lote 1).
- **Ressalva do revisor:** o classificador foi treinado em betas corrigidos para células e aplicado sem essa correção. Corrigindo as células nas coortes, o Still cai para 64%; a conclusão se mantém.

## 4. Busca de CpG sobrevivente
- **Pré-registrado** (efeito da sCJD nos betas mínimos, sem chip): sobreviventes globais cg15197458 e cg04757081.
- **Por que não se sustenta:**
  - Os betas mínimos não são normalizados e carregam efeito de chip.
  - Com o chip como efeito fixo, o efeito da sCJD nesses dois cai para +0,016. É o mesmo valor dos betas normalizados dos autores (BMIQ + ComBat).
  - Nesse tamanho, os dois falham contra pós-operatório, FTD, PSP e COVID.
  - Nenhum dos dois tem gradiente com a gravidade (MRC) dentro dos casos, ao contrário do AIM2, em que o chip não muda nada (−0,047 e −0,053).
- **Nenhum sobrevivente global** em nenhuma versão: com chip nos betas mínimos, com chip nos betas dos autores, nem em escala padronizada pelo DP dos saudáveis de cada coorte.
- **Contra neurodegeneração:** de 4 a 7 CpGs com chip; 25 em escala padronizada. Os das versões com chip têm problemas próprios:
  - cg17714703 (UHRF1) sobe igual na sCJD, no Still, na sepse e na COVID grave: é inflamação;
  - cg21393135 (VARS) tem efeito de 0,004, pequeno demais;
  - cg13965201 fica numa repetição Alu e é o CpG mais dependente de chip (o efeito cai de 0,094 para 0,025);
  - cg05740793 sobe também no Alzheimer do GSE53740 (+0,035 [0,017; 0,054], n = 15);
  - a maldição do vencedor pesa sobre todos.

## 5. As sondas em NumtS
- **Fatos:**
  - cg05740793 (chr11, HSA_NumtS_388) e cg05001044 (chr1, HSA_NumtS_001) estão em NumtS (UCSC hg19).
  - Correlacionam 0,89 entre si e 0,95 com outra sonda da mesma NumtS; com CpGs ao acaso, a mediana de |r| é 0,12.
  - As 24 sondas do 450K dentro das duas NumtS sobem na sCJD.
  - O revisor confirmou que essas sondas casam 50 nucleotídeos idênticos ao DNA mitocondrial.
- **Teste do revisor** (intensidades brutas das 219 IDATs; conferi o script, não refiz o cálculo; só a tabela de saída está versionada, em `dados/revisor_idat_numt.tsv`, e o script dele não, por depender de arquivos intermediários da sessão de revisão):
  - nas NumtS, o canal metilado sobe uns 30–40% (p até 1e-8), o não metilado cai 4–10% e o total não muda;
  - "menos DNA mitocondrial" preveria o não metilado e o total caindo, então **essa hipótese é pouco provável**.
- **Concorrente mais forte:** conversão incompleta do DNA mitocondrial pelo bissulfito.
  - O DNA circular converte mal, e a eficiência depende de extração, armazenamento e integridade.
  - Isso prevê exatamente o padrão observado.
  - Os controles de conversão do chip não diferem entre os grupos, mas medem DNA nuclear.
- **Implicação, se for isso:** parte da assinatura de 38 CpGs viria de diferença de preparo entre casos e controles, não de biologia.
- **Literatura:** não achei nada no PubMed sobre DNA mitocondrial no sangue na sCJD (busca de 11/12/2026).

## 6. O que é o quê
- **Reprodução:** os efeitos de referência da sCJD e da COVID.
- **Extensão:** AIM2 e classificador em 9 condições novas; teste de sobrevivente.
- **Correção de método:**
  - o efeito de chip nos betas mínimos inflava parte dos 38;
  - um modelo por contraste;
  - ancoragem por lote.
- **Hipótese (pós-hoc):** o sinal das NumtS vem do preparo da amostra (conversão do DNA mitocondrial). Não testada.
- **Não é descoberta:** nada foi validado em coorte independente de sCJD.

## 7. Limites
- Maldição do vencedor: os 38 foram escolhidos no próprio GSE156994.
- No GSE156994, o chip não separa bem lote de caso. Os chips antigos estão desbalanceados, e 15 dos 38 CpGs formam um bloco que some quando se tiram caso e chip (dado do revisor).
- Sepse, linfoma e reação a droga estão em outro arquivo e incluem crianças.
- O pós-operatório é PBMC.
- GSE153712 não tem idade.
- No GSE53740, o lote e o sexo desconhecido se concentram em grupos de doença.
- Faltam coortes de demência rapidamente progressiva não priônica, encefalite autoimune ou encefalopatia infecciosa.

## 8. Próximo teste de maior valor
1. **Fechar o eixo de metilação do sangue como biomarcador** e registrar o resultado negativo. A assinatura de 38 CpGs, como existe hoje, não é específica. O passo que ainda decidiria a questão é uma coorte independente de sCJD com controles processados junto. Isso exige contato com o grupo de origem (Mead/MRC Prion Unit) ou com o NPRCJDSU e não é coisa desta sessão.
2. **Voltar o esforço para a genética (STX6/GAL3ST1)**, onde está o achado mais sólido do projeto: o haplótipo raro do STX6 é de risco para sCJD e para PSP.
3. **Opcional e barato:** quantificar nas IDATs do GSE156994 quanto do sinal dos 38 se explica por chip, data de coleta e NumtS, para documentar o artefato de preparo, se for o caso.

## 9. Reprodução
Ver `README.md` desta pasta.
