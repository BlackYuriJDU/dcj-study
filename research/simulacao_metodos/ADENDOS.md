# Adendos ao plano

O `PLANO.md` não é editado. O que muda ou se esclarece depois do congelamento entra aqui, com data e motivo.

## 28/12/2026, antes de rodar qualquer bloco

Esclarecimentos de implementação; nenhum critério muda.

1. **V3 e os mutantes b e c.** O SuSiE calcula o próprio fator de Bayes, então um erro em `log_abf` ou em W não chega ao coloc.susie. Em V3 o log-fator de Bayes de entrada é sempre o certo.
   V3 não recebe crédito por pegar b ou c. O mutante a chega ao coloc.susie, porque `coloc_susie` usa o mesmo `combinar`.
2. **Mutante e.** Cada variante do QTL troca REF e ALT com probabilidade 107/295, independente das outras. As duas versões recebem a mesma troca.
3. **Erro-padrão zero** numa verificação: reprova se a diferença passar de 10⁻⁹ em módulo.
4. **Mutante que não toca a verificação** (por exemplo d em V1): o resultado é o da versão certa, por construção, e aparece assim na tabela.
5. **Processos.** A máquina tem 4 núcleos, não 2. O resultado não depende disso.

## 28/12/2026, depois de rodar a fase 1

Nenhum critério, semente ou número de repetições mudou. O que se acrescentou depois de ver resultados:

1. **Extra descritivo, fora do plano:** a suíte `tests/` rodada contra cada erro plantado (`scripts/extra_suite.py`, `resultados/extra_suite_atual.tsv`).
2. **Confirmação da menor bateria:** 1 alarme falso em 100. O critério de alarme falso fica como não confirmado; nenhuma bateria extra foi rodada para tentar cumpri-lo.
   O plano diz que verificação com alarme falso acima de 5% não entra na proposta. A taxa observada é 1%; é o IC (até 5,4%) que passa. A bateria entrou na proposta com semente fixa e esta ressalva.
3. **Proposta de testes:** usa sementes próprias (bloco 10) e W próprio no gerador. A primeira versão lia W da biblioteca testada e não pegava o erro c.
4. `scripts/comum.py` passou a se chamar `sim_comum.py`, porque já havia um módulo `comum` em `research/onda2_stx6/nota/`. O conteúdo é o mesmo.
5. `tests/test_reprodutibilidade.py` ganhou a pasta de scripts desta simulação na lista de módulos locais.

## 28/12/2026, revisão dos scripts da fase 1, antes da fase 2

Uma revisão automática da PR apontou falhas nos scripts. As confirmadas foram corrigidas; nenhum resultado, critério ou conclusão mudou.

1. **Retomada.** Uma queda no meio da escrita podia deixar uma tarefa de várias linhas pela metade e tratá-la como pronta. Agora só conta a tarefa inteira. As tabelas publicadas têm todas as linhas (conferido).
2. **Conjuntos do atalho em NumPy.** A conferência comparava a quantidade de conjuntos e se continham a causal, não os conjuntos. Refeita variante a variante: 62 de 62 iguais.
3. **BLAS com 1 thread.** Em quatro scripts o limite entrava depois do NumPy e não valia. Refeita com 1 thread, a grade do coloc.abf muda em um valor de 966 linhas, por 10⁻⁸; nenhuma contagem muda. Fica a tabela original.
4. **Célula incompleta** agora aparece no `resumo.json` e deixa o critério sem julgamento. Não há nenhuma.
5. **Proposta de testes.** V6 usava as mesmas regiões H4 de V3 (8.000 no total). Passou a ter estrato próprio, como na bateria escolhida (9.600). A versão certa passa e os cinco erros reprovam, como antes.
6. Número de repetições diferente do plano só roda em modo de teste (`SIM_FUMACA`).
