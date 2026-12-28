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
