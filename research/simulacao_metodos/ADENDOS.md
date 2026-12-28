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
