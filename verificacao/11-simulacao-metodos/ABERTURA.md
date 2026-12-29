# Mensagem de abertura da conferência cega (Claude Science)

Escrita em 29/12/2026, antes de rodar. Vai colada antes do texto de `PROMPTS.md`, com o arquivo de LD anexado. Não contém resultado nem critério nosso.

---

Preciso de uma re-implementação independente de uma simulação de métodos estatísticos (colocalização genética). Os dados são 100% sintéticos. A única entrada real é o arquivo anexado `ld_1000g_eur_stx6.tsv.gz`, de genótipos públicos do 1000 Genomes.

Regras:

1. Escreva o seu próprio código. Não procure o repositório dcj-study, os textos dele nem resultados anteriores desta simulação, na internet ou em arquivos e conversas antigas. Se já viu algum, diga antes de começar.
2. Confira o sha256 do arquivo antes de usar. Se não bater, pare e avise.
3. Pode usar os pacotes R `coloc` e `susieR` ou implementar por conta própria. Diga qual rota usou e as versões.
4. Fixe e informe as sementes. Diga o número de repetições de cada célula. Se precisar reduzir, avise; não extrapole.
5. Responda os cinco prompts abaixo, em ordem. Se algo estiver ambíguo, escolha, escreva a escolha e siga.
6. Relate o que sair, mesmo que pareça estranho. Não ajuste nada para chegar a um valor esperado. Separe o que calculou do que é opinião.

Entregue estes arquivos, com proporções entre 0 e 1 e IC 95% exato (Clopper-Pearson) onde for proporção:

- `p1_abf.csv`: p12, lambda1, lambda2, caso (H3 ou H4), faixa_r2, n, freq_08, ic_inf_08, ic_sup_08, freq_09, ic_inf_09, ic_sup_09
- `p2_susie.csv`: lambda1, lambda2, caso, faixa_r2, n, susie_08, susie_09, abf_08, abf_09, conjunto_nos_dois, dif_08, dif_ic_inf, dif_ic_sup
- `p3_calibracao.csv`: p12_mistura, p12_calculo, faixa, n, pp_h4_medio, fracao_h4, ic_inf, ic_sup
- `p4_erros.csv`: erro (a, b, c, d, e), caso, n, delta_mediana, fracao_acima_001
- `p4_verificacoes.md`: as verificações propostas, quantas regiões cada uma precisa e o menor conjunto que pega os cinco erros
- `RESPOSTA.md`: resumo de uma página, a crítica do prompt 5, sementes, versões, escolhas feitas e o que não conseguiu fazer
- o notebook ou script completo, com as saídas
