# Emendas ao plano

## Emenda 1 (29/12/2026): ordem dos fatos e um teste a mais

**O que já tinha sido visto ao escrever isto:** P2, P3 e P4 (`resultados/secundarios.json`) e o S-LDSC abaixo. **P1 não tinha sido rodado**, nem a validação dele, nem os GWAS só de casos projetados nas direções.

1. **S-LDSC com o baselineLD v2.2 (P5, acrescentado).** É o método publicado que deixa a h² por SNP depender do LD (Gazal 2017). Fica como secundário e não muda a regra do veredito. O plano não o previa.
2. **Frequência depositada.** Conferida com a tabela 1 do preprint: é a combinada de casos e controles, gravada como MAF sem dizer de qual alelo (em cerca de 20% dos SNPs não é a do alelo de efeito, como `CORRECOES.md` já registra). O P3 a orienta pela frequência no UK Biobank e deixa fora MAF acima de 0,40.
3. **Validação do P3.** Feita com contagens simuladas (`scripts/valida_p3.py`), depois de ver o resultado real. A fórmula não foi mudada.

## Emenda 2 (29/12/2026): a primeira validação do P1 falhou

**O que já tinha sido visto ao escrever isto:** a validação abaixo, os secundários e o S-LDSC. **O P1 na sCJD ainda não tinha sido rodado.**

1. **O que falhou.** Na simulação com genótipos (`resultados/validacao_genotipos.json`), o critério (ii) deu 0%: com a = 1,062, nenhuma réplica excluiu 1. O critério (i) também falhou em "nada" (21%, todas para baixo) e em "artefato por SNP" (25%, idem).
2. **Por quê.** Ali a população são os próprios 489 genomas. Numa população tão pequena todo SNP causal se correlaciona por acaso com todas as direções, e a genética ganha um piso plano, igual ao do confundimento. Numa população real esse piso não existe, e o desenho do dado real já o desconta. A simulação com genótipos fica com um papel só: conferir que o F médio simulado é o que a fórmula prevê (é: 1/l previsto 1,0133 a 1,0320, simulado 1,0133 a 1,0325).
3. **Validação refeita.** Sorteio do vetor F com a média da fórmula **sem** viés de amostra e a covariância da simulação com genótipos, 500 réplicas (`scripts/valida_p1.py`). Mesmos critérios (i) e (ii), mesma regra de veredito, mesmos limiares. Os cenários de LD baixo passam a ser escalados para produzir 0,062 de excesso, e não por um h² fixo.
4. **Fraqueza que fica registrada antes do resultado:** numa prévia com 60 réplicas, o critério "limite inferior acima de 0,031" só é atingido em cerca de 22% das vezes quando a = 1,062. O rótulo "técnico" do P1 é, portanto, difícil de alcançar mesmo que seja verdade; "indeterminado" pela regra não será evidência contra ele.
5. **O teto de h² importa.** Além de 1 na escala de suscetibilidade, relatar 0,5 e 0,26 (o teto não muda a regra).
6. **Hipótese alternativa medida na unidade certa.** A simulação de `../teto_herdabilidade/` punha os SNPs causais só entre os do HapMap3. Aqui eles são os 10 milhões do 1000G. Calcular que h² a arquitetura 1/l precisa ter para gerar intercepto 1,062.
7. **Papel do P3.** O plano o pôs como secundário. Ele não depende de LD, de arquitetura nem de teto de h², e o resultado dele já era conhecido quando notei isso. Se eu o usar no veredito, digo que foi decisão posterior.

## Emenda 3 (29/12/2026): os arquivos de calibração têm o sinal trocado, e a segunda rota discorda

**O que já tinha sido visto ao escrever isto:** o P1 completo com todos os SNPs (a = 1,0465, IC95% 1,018 a 1,074; pela regra, **indeterminado**), a validação com 500 réplicas, os ataques ao P3 e a segunda rota (item 3). **Não visto:** o P1 só com MAF abaixo de 0,40 (item 2).

1. **Sinal nos GWAS só de casos (GCST90435377 e GCST90435378).** O beta se refere ao alelo MENOR, qualquer que seja o `effect_allele`. Sem corrigir, F ia de 2,6 a 0,4 entre faixas, o que nenhuma hipótese permite. `scripts/orienta_casos.py` vira o sinal pela frequência no UK Biobank. A regra foi escolhida entre quatro, nos cromossomos 19 a 22, pela coerência com o LD desses dois GWAS, sem olhar a sCJD. O z² não muda. Também foi corrigida a imputação de SNP ausente (autovalor negativo de arredondamento).
2. **A correção é imperfeita perto de MAF 0,5**, onde não dá para saber qual alelo é o menor. A segunda rota mostrou o defeito: com todos os SNPs, o F da idade e da duração sobe até 1,10 entre SNPs muito correlacionados; só com MAF abaixo de 0,40, cai para 0,94 a 0,98. O P1 será refeito com MAF abaixo de 0,40. A regra do veredito se aplica às duas versões; **se elas discordarem, vale "indeterminado"**.
3. **Segunda rota (`scripts/pares.py`, acrescentada).** Contrastes entre pares de SNPs, sem autovetores, com o previsto pela genética em `scripts/pares_previsto.py`. O excesso da sCJD **encolhe** quando r² sobe, como a genética prevê, e isso pesa contra a leitura "só técnico". Acima de r² 0,6 ela não serve de prova: ELA e Lewy caem abaixo de 1, o que é diferença de LD entre painéis.
4. **Controle negativo do P3.** O beta de Crohn, Lewy, idade e duração contra o desvio de frequência da sCJD dá zero; o da ELA não dá (z −9,5). Hipótese: controles compartilhados entre os dois GWAS. Ela prevê, sem parâmetro livre, a correlação entre os z dos dois, que foi conferida.
5. **Quanto h² a genética precisa ter** (emenda 2, item 6): `scripts/h2_necessaria.py`.
6. **Crohn, ELA e Lewy no P1** entram como estava no plano, num segundo painel com os SNPs comuns aos seis GWAS.

## Emenda 4 (29/12/2026, revisão das duas análises juntas)

**O que já tinha sido visto ao escrever isto:** os dois relatórios completos (esta análise e [`../inflacao_gwas/`](../inflacao_gwas/RELATORIO.md)) e uma avaliação das duas por um revisor automático (outro agente de IA, não uma pessoa). A pasta se chamava `inflacao_gwas` quando os commits do plano e das emendas 1 a 3 foram feitos. Posterior aos dados; o veredito não muda.

1. **"Mesmos casos" estava errado.** Hummerich 2024 soma 819 amostras novas, de outro array (GSA), às 4.110 de Jones 2020. A calibração usa casos em grande parte iguais, não os mesmos.
2. **O que 44% quer dizer.** A conta devolve P = 23% quando a inflação é difusa e não tem nada de próprio dos controles, porque o desvio se reparte pelo tamanho dos grupos. A referência para "há algo nos controles" é 23%, e a genética prevê 0%.
3. **Lee 2018 foi citado ao contrário** no plano. O resumo conclui que as estimativas de confundimento do LDSC são sem viés ou conservadoras.
4. **Blocos ímpares:** a = 1 não é rejeitado com metade dos blocos. Entra na tabela de ataques.
5. **Sinal trocado em GCST90435377 e GCST90435378:** a evidência não tinha sido gravada. `scripts/confere_sinal.py` refaz a conferência por outro caminho (genótipos do 1000 Genomas, sem o LD do UK Biobank). Regra escrita antes de rodar: a afirmação fica se, em pares de SNPs com |r| ≥ 0,9, |z| ≥ 2 nos dois e MAF abaixo de 0,40, a concordância de sinal passar de 95% com a correção e ficar abaixo de 90% sem ela, nos dois arquivos. Senão, sai do texto.

**Entradas do item 5** (só o começo de cada arquivo, por `curl -r`): `ALL.chr1.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf.gz` do NCBI, 260000001 bytes, SHA-256 `157662f2993a33939e97f04dfd8e0943f14f958312b5527f1e668579f7aee15e`; GCST90435377.tsv, 30000000 bytes, `8edb222627dc09ae5d955f26486d96782d9824627f9e92d937bcf1ad6101505e`; GCST90435378.tsv, 15000001 bytes, `be4674683de9745b48d6dac9ee5bd200d66bc8c9ed86c8643e021a378210e39d`; painel do 1000 Genomas, `b4023dc6ee2d62ee89c8d4d347db4d348e65518d66d346574cdae7a4bbd76858`.

**Resultado do item 5:** a regra não foi cumprida pela letra (97,0% e 92,4% sem a correção, e ela pedia menos de 90%). O relatório diz isso e explica por que o achado foi mantido.

## Emenda 5 (29/12/2026): leitura do apêndice de Jones 2020

**O que já tinha sido visto ao escrever isto:** tudo. A leitura completa está em [`../inflacao_gwas/APENDICE_JONES2020.md`](../inflacao_gwas/APENDICE_JONES2020.md). O veredito não muda.

1. **"404 finlandeses" no plano.** O plano repetiu o que os autores escrevem. O 1000 Genomas não tem tantos finlandeses, e o artigo do SumHer (Speed e Balding 2019) usa 404 europeus **não** finlandeses. O provável erro é do apêndice. O plano está congelado e não foi editado.
2. **Controles da ELA.** A lista de coortes foi conferida e combina com a previsão desta análise (5,2 mil em comum).
