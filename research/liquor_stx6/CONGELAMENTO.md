# Congelamento do pré-registro

O `PRE_REGISTRO.md` desta pasta foi congelado **antes** de qualquer valor de desfecho ser lido. O que
tinha sido lido até aqui é só estrutura, e está em `resultados/estrutura.json`: abas, cabeçalho,
rodapé, contagem de linhas por comparação, o selo do conjunto de ensaios de cada comparação, e as
colunas de identificação dos 797 ensaios.

```
sha256  4e24deece68bcdd09f1aca7cba0dd6c91670e9ff2317163e351dc10ebff635a3  PRE_REGISTRO.md
```

Qualquer desvio posterior vai para `EMENDAS.md`, datado, dizendo o que eu já sabia na hora.

A ordem dos commits é a prova, não a disciplina: as ferramentas e o INV entraram primeiro (`5c42c73`),
o plano em seguida (`5c5d2a8`), e só depois de ele estar na `main` a tabela pode ser lida.

## Esta é a quarta redação

O plano foi congelado, empurrado e **revisado por dois revisores automáticos independentes antes do
merge**. Cada redação anterior caiu por achado de revisão, e nenhuma por leitura de dado:

| Redação | sha256 | Por que caiu |
|---|---|---|
| 1ª | `7ad9c29e85012cdb07ae41c48a153b10f3c80525d4fdab097fa9de10e1eaee52` | seis problemas, dois deles afirmações do plano que o código não sustentava: a garantia de cegueira e o erro-padrão do modelo ajustado |
| 2ª | `f296bec9d3b62574d43183550911238c086e3c0de2c1dc7595c1a6d342aba194` | a margem de equivalência estava declarada fixa em 0,445 DP **e** descrita como invariante ao fator desconhecido; as duas só coincidem em `R2g = 0` |
| 3ª | `bce8ab359c67d148f8a7d87dabdf3a6ed94e3029a23f462c0ca509f70c202c4a` | a regra de equivalência só tinha a cauda **superior** do TOST; um efeito grande na direção oposta passaria como "nulo forte". Mais: o §10 ainda prometia "menor que 0,445 DP", resíduo da correção da 2ª; o §2 não declarava a leitura da lista dos 80 candidatos mais promissores, que é informação derivada dos resultados |
| 4ª | a de cima | — |

Tudo está registrado em [`../../CORRECOES.md`](../../CORRECOES.md).

Nenhum valor de desfecho tinha sido lido quando cada correção foi feita, e nenhum foi lido para
fazê-la — o que muda são as contas de desenho e as declarações, não nada que dependa da tabela. Por
isso cada correção entra como nova redação congelada, e não como emenda: o plano ainda não está na
`main`. O `EMENDAS.md` passa a valer no instante em que estiver.

Que o portão tenha disparado nas quatro vezes é o resultado esperado: `test_o_plano_esta_congelado_por_sha256`
falha a cada edição do plano, e é essa falha que obriga a decidir entre redação e emenda em vez de
deixar a mudança passar.
