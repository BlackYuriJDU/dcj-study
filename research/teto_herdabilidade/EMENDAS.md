# Emendas ao plano

## Emenda 1 (28/12/2026): o intercepto virou a pergunta principal

**O que eu já tinha visto ao escrever isto:** os quatro estimadores do plano (`resultados/h2.json`) e a conferência com o pacote oficial. Com intercepto fixo em 1, h²obs = 0,222 (E2) e 0,260 (E4, igual ao publicado). Com intercepto livre, h²obs = 0,041 (ep 0,040) em E1 e 0,027 (ep 0,029) em E3, e intercepto 1,062 (ep 0,009). Ou seja, a maior parte da inflação do χ² não acompanha o LD. O plano não previa isso. A pergunta abaixo é **posterior aos dados**; os testes que seguem não foram rodados.

**Pergunta.** O h²SNP publicado (0,26) é herdabilidade ou inflação que não vem da genética do traço?

**Explicações concorrentes.** (a) confundimento: estratificação ou lote (os casos foram genotipados num array e os controles vêm de bases públicas); (b) acaso, com N pequeno; (c) arquitetura que o LDSC mede mal: poucos loci, ou herdabilidade concentrada em SNPs de LD baixo; (d) LD de referência diferente da LD dos estudos; (e) defeito do meu fluxo.

**Testes e regras, fixados agora:**

- **T1, gradiente geográfico.** Diferença de frequência entre subpopulações do 1000G EUR, em três eixos: sul−norte (TSI+IBS menos GBR+CEU), FIN−(GBR+CEU) e TSI−IBS. Com sinal: soma de z·d padronizados, ep por jackknife em 200 blocos. Evidência de estratificação residual se p < 0,05/3 em algum eixo. Um T1 negativo **não** exclui lote.
- **T2, simulação sem confundimento.** LD real do 1000G, N = 17.679, h²obs = 0,26, LD scores publicados na regressão, e quatro arquiteturas: todos os SNPs; 1% causais; 0,1% causais; e herdabilidade proporcional a [f(1−f)]^0,75 / l (LD baixo). A explicação "0,26 é real e o intercepto é artefato" é rejeitada numa arquitetura se menos de 5% das réplicas tiverem, ao mesmo tempo, h² ≤ 0,0415 e intercepto ≥ 1,0617. Só digo "incompatível" se for rejeitada nas quatro.
- **T3, LD trocada.** A mesma simulação com a LD só do sul (TSI+IBS) ou só da Finlândia, mantendo os LD scores publicados. Mesma regra.
- **T4, controles positivos.** O mesmo fluxo em três GWAS europeus de caso-controle: doença de Crohn (GCST004132), ELA (GCST005647) e demência com corpos de Lewy (GCST90001390, tamanho parecido e também com controles públicos). O fluxo é considerado apto se achar h² com z ≥ 3 em pelo menos dois.
- **T5, consequência nos loci conhecidos.** χ² dividido pelo intercepto em PRNP, STX6 e GAL3ST1: continuam abaixo de 5×10⁻⁸?

**D2 não muda:** o teto continua usando o limite superior do estimador mais favorável, que supõe zero confundimento, então a emenda não facilita o "inviável".

## Emenda 2 (28/12/2026): herdabilidade em SNPs de LD baixo

**O que eu já tinha visto ao escrever isto:** T1 (negativo: |z| ≤ 0,15 nos três eixos); T2 completo (0 de 200 réplicas extremas em cada arquitetura); T4 (Crohn z 11,8, ELA z 4,2, Lewy z 2,3); o teto. A regra do T2 foi cumprida, mas ela é mais fraca do que eu pensava: com herdabilidade proporcional a 1/l, h²obs = 0,26 já produz E1 = 0,053 e intercepto 1,039. Com um h² verdadeiro maior, o intercepto observado poderia aparecer sem confundimento nenhum. Fixar h² = 0,26 na simulação favorecia a minha leitura.

**T6.** Variância por SNP proporcional a l^(−g), com g = 0, 0,25, 0,5, 0,75 e 1. Para cada g, o h² verdadeiro é escolhido para reproduzir E2 (0,2204). Nesse h², quantas de 200 réplicas têm h² de E1 ≤ 0,0415 **e** intercepto ≥ 1,0617? Os g com 5% ou mais são "compatíveis sem confundimento".

**Comparação.** A razão E1/E2 na sCJD (0,19) contra a mesma razão em Crohn, ELA e Lewy, para ver que g as outras doenças mostram.

**Leitura fixada agora.** Se algum g for compatível, o texto diz que a inflação pode vir de confundimento **ou** de herdabilidade concentrada em LD baixo, e que o sumário não separa as duas. "Confundimento demonstrado" não será escrito em nenhum caso: T1 foi negativo e não há dado individual.

## Emenda 3 (28/12/2026, revisão): condições do veredito e o LDSC dos próprios autores

**O que já tinha sido visto ao escrever isto:** o relatório inteiro; uma segunda análise da mesma pergunta, feita em paralelo (`test/ultrathinkb-com-skill`); que com 10 anos de ensaio o caso mais favorável cai para cerca de 97 mil; e a tabela S6 de Hummerich 2024 (DOI 10.1371/journal.pone.0304528, arquivo `s020`, SHA-256 `0c50f7d9…c7cbc`), que dá h² = 0,18 por LDSC para o GWAS caso-controle, sem informar o intercepto. O relatório citava o artigo e não tinha aberto essa tabela. Tudo abaixo é, portanto, **posterior aos dados** (`scripts/revisao.py`).

1. **Condições de D2.** O plano fixou 5 anos, 1% do topo e HR 0,5. Recalcular com 5 e 10 anos, 1% e 0,1%, HR 0,5 e 0,7. A regra D2 disparou e continua registrada como disparou; se alguma dessas condições inverter o veredito, a frase do relatório passa a trazer as condições.
2. **O 0,18.** Calcular que intercepto fixo daria h² = 0,18 nas nossas somas por bloco, com N total e com N efetivo, e a quantos erros-padrão ele está do estimado. Não repetimos a configuração deles, que não é informada.
3. **Incerteza dos 80%.** IC95% da parte da inflação no intercepto, com o χ² médio fixo.
4. **Da análise paralela** entram só a conversão dos três loci para a escala de suscetibilidade e a curva do teto contra a variância explicada. A conclusão dela ("não é estrutural") não entra: partia de não haver h² publicada, o que é falso.

## Emenda 4 (29/12/2026): leitura do apêndice de Jones 2020

**O que já tinha sido visto ao escrever isto:** tudo. A regra D1 do plano declarou "escala observada" e continua cumprida. O apêndice (p. 30) diz que o SumHer recebeu prevalência de 0,0002 e proporção de casos de 0,232, que é a entrada da conversão à suscetibilidade. As duas coisas não combinam. Refiz a conta com esses valores (`../inflacao_gwas/scripts/apendice.py`): a leitura de suscetibilidade exigiria χ² médio de 1,20 a 1,22, e o arquivo tem 1,08. O relatório passa a chamar a escala de inferência. Nenhum número muda.
