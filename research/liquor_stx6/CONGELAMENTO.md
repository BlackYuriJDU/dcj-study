# Congelamento do pré-registro

O `PRE_REGISTRO.md` desta pasta foi congelado **antes** de o desfecho da sintaxina-6, dos controles e
da distribuição do painel ser lido, e **depois** de 12 células de desfecho de três outras proteínas
(4E-BP1, 5'-NT e AARSD1, em `CJD vs CTRL`) terem sido impressas por acidente em 31/12/2026: a
exposição é **parcial e declarada** no §2 do plano. As doze primeiras redações não a declaravam (erro
54 do `CORRECOES.md`). Foram lidas também, de propósito, as colunas de identificação das 80 proteínas
candidatas do MOESM7, e com elas que a sintaxina-6 **não está** nessa lista: é informação derivada dos
resultados, não estrutura. O resto do que foi lido é estrutura, e está em `resultados/estrutura.json`:
abas, cabeçalho, rodapé, contagem de linhas por comparação, o selo do conjunto de ensaios de cada comparação, os
ensaios por painel e o metadado de plataforma das proteínas declaradas. **A lista dos 797 ensaios em
si não está no artefato** — dela fica o selo, e é por ele que se confere. O §2 do `PRE_REGISTRO.md`
diz o mesmo; se as duas cópias divergirem, `test_as_duas_copias_concordam_sobre_o_artefato` falha.

```
sha256  6e0090ea31f3f4ba4e08e071409ae63bdd7bfe41e0034edaa8b69d5f7b11b131  PRE_REGISTRO.md
```

Qualquer desvio posterior vai para `EMENDAS.md`, datado, dizendo o que eu já sabia na hora.

A ordem dos commits prova só a sequência do que foi **versionado**: as ferramentas e o INV entraram
primeiro (`5c42c73`), o plano em seguida (`5c5d2a8`), e a análise só pode entrar depois de ele estar na
`main`. Ela **não** prova o que foi ou não foi visto ou rodado fora dos commits: as 12 células saíram num
script que nunca foi versionado, e só o registro da sessão mostrou. Essa auditoria não alcançou o registro
interno de um subagente (§2 do plano).

## Esta é a décima terceira redação

O plano foi congelado, empurrado e **revisado por dois revisores automáticos independentes antes do
merge**. Cada redação anterior caiu por achado de revisão. Nenhuma mudou por causa de um valor lido, mas a 12ª
caiu por **não declarar** uma leitura:

| Redação | sha256 | Por que caiu |
|---|---|---|
| 1ª | `7ad9c29e85012cdb07ae41c48a153b10f3c80525d4fdab097fa9de10e1eaee52` | seis problemas, dois deles afirmações do plano que o código não sustentava: a garantia de cegueira e o erro-padrão do modelo ajustado |
| 2ª | `f296bec9d3b62574d43183550911238c086e3c0de2c1dc7595c1a6d342aba194` | a margem de equivalência estava declarada fixa em 0,445 DP **e** descrita como invariante ao fator desconhecido; as duas só coincidem em `R2g = 0` |
| 3ª | `bce8ab359c67d148f8a7d87dabdf3a6ed94e3029a23f462c0ca509f70c202c4a` | a regra de equivalência só tinha a cauda **superior** do TOST; um efeito grande na direção oposta passaria como "nulo forte". Mais: o §10 ainda prometia "menor que 0,445 DP", resíduo da correção da 2ª; o §2 não declarava a leitura da lista dos 80 candidatos mais promissores, que é informação derivada dos resultados |
| 4ª | `4e24deece68bcdd09f1aca7cba0dd6c91670e9ff2317163e351dc10ebff635a3` | a correção da cauda única não alcançou `equivalencia_a_margem_fixa`, escrita no mesmo commit: ela também só tinha a cauda superior. Mais: o `poder.json` ainda ensinava a regra sem valor absoluto, a coluna do Bonferroni trocava de lado sem declarar, e três afirmações tinham cópia divergente em outro arquivo |
| 5ª | `349c62fd4bf5c9049642f49b1a07b49b1d12f0a82cf2082800e228e59674aef4` | o docstring de `limiar_tost` ainda ensinava o TOST de uma cauda, e o teste que varria as cópias buscava a **frase** errada em vez da fórmula; `veredito()` devolvia o estado positivo só com significância, sem as outras duas condições do §10; o §10 dizia que a direção contrária põe o efeito "fora da margem", que é forte demais; a aritmética escrita dizia 770 + 31 (= 801); e a atribuição causal do controle positivo tinha ficado num segundo lugar |
| 6ª | `bdfff7092b4dc5ac9d93fad9e1d7e0e794443ec9a0caff574a048401ffa89a74` | o título do §10 ainda dizia "três estados" enquanto a tabela, o texto, o §5 e o `poder.json` declaravam quatro — resíduo exato da redação que caiu por apagar o efeito na direção contrária |
| 7ª | `0462d544f0ecb1da7182de384f0adbb38abe112fcfac195b61c923fe00eaf9ea` | tratava as 797 linhas do painel como 797 proteínas distintas: são 797 **ensaios**, e as proteínas distintas são **796**, porque a NPPB tem dois ensaios. Nenhum número derivado muda, mas a unidade estava errada em uma proteína |
| 8ª | `c8be7bca7a9816af5cdbc70c4a5f92a7958b00fdb6664125115248cabced8af1` | a tabela de poder era **cota superior** apresentada como valor exato, na direção oposta à cota inferior declarada para `\|d\|` e o MDE; a regra de exclusão em DP tinha **uma cauda só**, divergindo do código; e a parada do §8 não precedia os outros três estados do veredito |
| 9ª | `79cb89375cca5c2ec65d88c25b6df7f8bfe9d0b97c9eff0a82cbda2ae823ca40` | a glosa da regra de exclusão dizia "o IC90 inteiro acima da margem", o que é falso: a desigualdade prova que **uma ponta** cruza, e com `t_obs = 1,5` o IC90 [−0,027; 0,562] exclui equivalência cobrindo o zero |
| 10ª | `77c52892301279c526955600b22d73385c2f752c3e0d40fe2faa72ca7d43fe36` | o exemplo novo do §5 dizia que o IC90 [0,062; 0,651] cobre o zero, e 0,062 > 0: era uma frase contradizendo os próprios números, no parágrafo escrito para corrigir uma frase contradizendo os próprios números |
| 11ª | `5bd61b8d3bc401133d3a64683e6db22166cd5c3ecc03defb6bda8ece7c700b66` | a varredura de todo decimal da prosa contra o código achou que "subestima o MDE em mais de 0,02 DP" era falso — a diferença é 0,0191 — e que três números do texto não tinham teste nenhum |
| 12ª | `e5e5992bcdbb74a6df6bce6475fa4214b294f681f01a65d008d71e82ebc6df06` | o §2 declarava não ter lido "nenhuma célula" de desfecho, "de nenhuma proteína". Falso: 12 células de três proteínas foram impressas em 31/12/2026, antes da 1ª redação. Junto, a tabela de poder do §6 saía com uma coluna vazia |
| 13ª | a de cima | — |

Tudo está registrado em [`../../CORRECOES.md`](../../CORRECOES.md).

Nenhuma correção se apoiou em valor de desfecho — o que muda são as contas de desenho e as
declarações, não nada que dependa da tabela. Mas todas vieram **depois** das 12 células do §2. Por
isso cada correção entra como nova redação congelada, e não como emenda: o plano ainda não está na
`main`. O `EMENDAS.md` passa a valer no instante em que estiver.

Que o portão tenha disparado em todas as vezes é o resultado esperado: `test_o_plano_esta_congelado_por_sha256`
falha a cada edição do plano, e é essa falha que obriga a decidir entre redação e emenda em vez de
deixar a mudança passar.
