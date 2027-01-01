# Congelamento do pré-registro

O `PRE_REGISTRO.md` desta pasta foi congelado **antes** de qualquer valor de desfecho ser lido. O que
tinha sido lido até aqui é só estrutura, e está em `resultados/estrutura.json`: abas, cabeçalho,
rodapé, contagem de linhas por comparação, o selo do conjunto de ensaios de cada comparação, e as
colunas de identificação dos 797 ensaios.

```
sha256  f296bec9d3b62574d43183550911238c086e3c0de2c1dc7595c1a6d342aba194  PRE_REGISTRO.md
```

Qualquer desvio posterior vai para `EMENDAS.md`, datado, dizendo o que eu já sabia na hora.

A ordem dos commits é a prova, não a disciplina: as ferramentas e o INV entraram primeiro (`5c42c73`),
o plano em seguida (`5c5d2a8`), e só depois de ele estar na `main` a tabela pode ser lida.

## Esta é a segunda redação

A primeira (sha256 `7ad9c29e85012cdb07ae41c48a153b10f3c80525d4fdab097fa9de10e1eaee52`) foi congelada,
empurrada e revisada **antes do merge**. A revisão achou seis problemas, dois deles afirmações do
próprio plano que o código não sustentava: a garantia de cegueira e o erro-padrão do modelo ajustado.
Todos estão corrigidos e registrados em [`../../CORRECOES.md`](../../CORRECOES.md).

Nenhum valor de desfecho tinha sido lido quando a correção foi feita, e nenhum foi lido para fazê-la —
o que muda são as contas de desenho e as declarações, não nada que dependa da tabela. Por isso a
correção entra como nova redação congelada, e não como emenda: o plano ainda não estava na `main`.
