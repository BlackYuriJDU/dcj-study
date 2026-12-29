# O apêndice de Jones 2020 contra as conclusões daqui

29/12/2026. Leitura **posterior aos dados**, feita para tentar derrubar as três análises: esta, [`../inflacao_gwas_rota2/`](../inflacao_gwas_rota2/RELATORIO.md) e [`../teto_herdabilidade/`](../teto_herdabilidade/RELATORIO.md). O apêndice é o do PMC ([PMC8220892](https://pmc.ncbi.nlm.nih.gov/articles/PMC8220892/), 35 páginas). Li os métodos, a tabela dos controles, o QQ, o MDS, os três gráficos de locus e as referências (p. 1–3, 16–19 e 27–34). Das tabelas 3 a 8 e das figuras 5 a 10 li só os títulos. Contas em `scripts/apendice.py`, dados transcritos em `dados/jones2020_apendice.json`.

**Resultado:** nenhuma conclusão principal cai. Uma afirmação perde força (a escala do 0,26), uma suspeita ganha apoio (o array) e uma conferência pendente foi feita (os controles da ELA).

## O que o apêndice diz

| Ponto | O que está escrito | Onde |
|---|---|---|
| λ | 1,026, "sem viés sistemático", sem correção. O apêndice não o recalcula nem dá λ1000 | texto principal; QQ na p. 16 |
| Intercepto | **Não informado**, nem LDSC nem SumHer. Diz que o SumHer "estima viés de confundimento", sem dar o valor | p. 30 |
| h² | SumHer com prevalência de 0,0002 e proporção de casos de 0,232; painel de "404 finlandeses" | p. 30 |
| Casos | 4.107 na tabela (4.110 no artigo), **todos** no Illumina OmniExpress | p. 2 |
| Controles | 13.582 na tabela (13.569 no artigo), de oito fontes. Só o eMERGE (1.163, ou **8,6%**) usou o array dos casos | p. 2 |
| Ajuste | regressão logística com 10 componentes de MDS. Não cita covariável de país, coorte ou array | p. 30 |
| Parentesco | excluídos PI_HAT > 0,1875 (81 pessoas) e 143 fora do padrão de ancestralidade | p. 30 |
| Imputação | 14 coortes, HRC r1.1, info > 0,9, frequência > 0,005; A/T e G/C retirados antes | p. 30 |
| Meta-análise | só na replicação, de efeito fixo; a descoberta é uma análise conjunta | p. 30 |

## O que isso faz com cada conclusão

**1. "O 0,26 só sai com intercepto fixo em 1": fica, com uma condição nova.** O apêndice não traz intercepto que contradiga isso. Mas informar prevalência e proporção de casos é o que o SumHer pede para converter o h² à [escala de suscetibilidade](https://doi.org/10.1038/s41588-018-0279-5). Pela descrição, o 0,26 seria de suscetibilidade; o relatório dizia "escala observada" como se fosse fato.

O arquivo público não comporta essa leitura. Se 0,26 e 0,24 fossem de suscetibilidade, a h² observada seria 0,67 e 0,61, e o χ² médio, 1,20 e 1,22. O do arquivo é 1,08. Na escala observada, os dois saem quase iguais aos nossos (0,260 e 0,222). A escala observada continua a leitura mais provável, mas é **inferência nossa** (regra D1 do plano), e só os autores podem confirmar. Se estivermos errados, o h² publicado não se recupera do arquivo com nenhum intercepto a partir de 1, e o ensaio de 5 anos com escore perfeito ficaria no limite dos 100 mil participantes, e não em 195 mil.

**2. O λ de 1,026 continua sem explicação, e o QQ deles mostra o nosso excesso.** Na figura S1, a curva sem os três loci sobe acima da diagonal desde o começo. O p observado de 10⁻³ aparece no esperado de 10^−2,78. No arquivo público (com os três loci, que pesam pouco ali) ele cai em 10^−2,77; com inflação de só 1,026, cairia em 10^−2,94. O p de 10⁻⁵ também coincide (4,47 nos dois). O arquivo depositado e a figura mostram, portanto, o mesmo excesso. A figura não permite ler o λ, que é a mediana.

**3. "Técnica ou genética: indeterminado": fica.** O apêndice dá um motivo concreto para a parte técnica: caso e controle quase se confundem com o array. Um componente de ancestralidade não corrige isso por construção. Também há desequilíbrio entre países: o Reino Unido é 22% dos casos e 37% dos controles, e 154 casos (Suíça e Áustria) não têm controle do próprio país. Nada disso **prova** que a inflação venha daí. A exclusão de parentes próximos torna o parentesco uma explicação pior, sem afastar o distante.

**4. O ponto fraco era a composição da amostra, e ela aguenta.** O teste usa 72% de noroeste europeu, tirado das frequências. Pela tabela de países, seriam 79% (França e Suíça contadas como sul) a 86% (contadas como norte):

| Composição | h²min | Inflação plana | Rótulo do teste |
|---|---|---|---|
| Frequências do arquivo, 72% (principal) | 4,37 | 5,8% | técnico |
| Tabela de países, 79% | 5,54 | 6,4% | técnico |
| Tabela de países, 86% | 6,07 | 6,6% | técnico |

Das três, a de 72% é a que menos favorece a leitura técnica. Duas ressalvas: país não é ancestralidade (os americanos se espalham por todo o MDS, p. 27), e com 86% o ajuste piora (χ² de 17,4, acima do limite de 16 da emenda 1). O veredito formal não muda, porque quem o segura são as outras duas sensibilidades.

**5. Os três loci: ficam.** Mesmo com 6,6%, a inflação está abaixo dos 10,7% que tirariam o STX6 do limiar. O rs2267161 (GAL3ST1) foi **genotipado** no array dos casos (p. 19), o que reduz a chance de artefato de imputação neles; o rs3747957 (STX6) e o rs1799990 (PRNP) aparecem como imputados (p. 17 e 18). No STX6, um SNP do mesmo bloco (rs12754041) consta do manifesto desse array e tem χ² de 33,2. Os três foram replicados com outra técnica de genotipagem.

**6. Os controles compartilhados com a ELA: conferido.** A rota 2 previu cerca de 5,2 mil controles em comum sem ter visto a lista. O apêndice traz 5.020 do WTCCC2, e o GWAS da ELA ([Nicolas 2018](https://doi.org/10.1016/j.neuron.2018.02.027), métodos) usa 5.663 britânicos do WTCCC. É o mesmo consórcio e o tamanho certo; não dá para saber se são as mesmas pessoas.

**7. Um provável erro no apêndice.** O 1000 Genomas não tem 404 finlandeses. O artigo do SumHer usa "404 europeus **não** finlandeses", e é quase certo que seja esse o painel. O plano da rota 2 repetiu "finlandeses"; está corrigido na emenda 5 dela.

## O que isto muda para o próximo teste

O pedido aos autores ficou menor. Em vez de "um GWAS entre controles", bastam duas rodadas nos dados que eles já têm: os casos americanos contra o eMERGE (mesmo array) e contra o Framingham (outro array), e Framingham contra eMERGE, sem caso nenhum. Se a inflação aparecer só quando o array muda, a causa está achada. E uma pergunta de uma linha: em que escala está o 0,26, e com que intercepto?
