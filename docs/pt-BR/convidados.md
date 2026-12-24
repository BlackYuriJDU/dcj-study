# Guia do convidado — o projeto em palavras simples

[English](../en/guests.md) · **Português** · [Español](../es/invitados.md) · [← voltar ao README](../../README.pt-BR.md) · outros guias: [cientistas](cientistas.md), [desenvolvedores](desenvolvedores.md)

Não precisa saber ciência. Cinco minutos.

## De que doença estamos falando?

A doença de Creutzfeldt-Jakob é uma doença rara do cérebro. Cerca de uma ou duas pessoas em cada milhão têm a doença por ano. Ela é causada por uma proteína do cérebro, chamada proteína príon, que se dobra no formato errado e faz outras cópias se dobrarem errado também. Piora rápido e, hoje, não tem cura. A maioria dos casos aparece sem causa conhecida; os médicos chamam esses casos de "esporádicos".

## O que outros cientistas já tinham descoberto?

Em 2020, uma grande equipe internacional comparou o DNA de cerca de 4 mil pessoas que tiveram a doença com o de cerca de 13.500 que não tiveram. Encontraram três lugares no nosso DNA onde pequenas diferenças estão ligadas a um risco maior ou menor. Um deles fica perto de um gene chamado **STX6**. Eles publicaram um resumo dos resultados de forma aberta, para que qualquer pessoa pudesse conferir.

## O que este projeto fez?

Conferiu o trabalho deles, de forma independente e do zero:

- Baixou os dados públicos e confirmou que estavam completos e sem defeito.
- Refez as contas por conta própria, em vez de confiar em ferramentas prontas, e depois comparou as respostas com as ferramentas padrão para garantir que batem.
- Encontrou os mesmos três lugares no DNA, com a mesma força, sem que ninguém dissesse onde procurar.
- Fez uma pergunta a mais: o sinal de risco perto do STX6 é o mesmo que muda o quanto o STX6 fica "ligado" no cérebro? Com cerca de 2.009 amostras de cérebro (algumas pessoas deram mais de uma), a resposta é: muito provavelmente sim (nota 0,98 de 1).
- Também olhou dois estudos públicos menores, um de tecido do cérebro e um de sangue.

## Isso é uma descoberta nova?

Não, e o projeto diz isso com clareza. Outras equipes já tinham chegado à conclusão sobre o STX6. O valor aqui é outro: mostrar que alguém de fora consegue conferir resultados públicos importantes, passo a passo, e chegar às mesmas respostas.

## O erro, e por que ele fica registrado

Uma versão anterior deste projeto dizia o contrário sobre o STX6. Estava errado. A causa foi um pequeno erro numa fórmula, como multiplicar pelo número errado no meio de uma conta longa. Quando foi encontrado, foi corrigido, conferido de novo com a ferramenta padrão e anotado abertamente num arquivo de correções ([`CORRECOES.md`](../../CORRECOES.md)). Esconder um erro deixaria todos os outros números menos confiáveis; mostrar o erro deixa todos mais confiáveis.

## O que isso **não** quer dizer

- Não quer dizer que o STX6 *causa* a doença. Quer dizer que a mesma diferença no DNA está ligada ao risco da doença e à atividade do STX6. É uma pista, não uma prova.
- Não é conselho médico e não diz nada sobre o risco de nenhuma pessoa em particular.
- Ainda não foi revisado por outros especialistas (revisão por pares).

## Por que confiar?

Os testes automáticos protegem as principais afirmações numéricas do projeto. Os scripts de cálculo são executados ou comparados com os relatórios gerados, e os valores de correlação GTEx mostrados no guia científico são conferidos contra a análise de sensibilidade. Se um resultado coberto ou registro de evidência divergir, o CI falha. Isso não significa que cada frase tenha uma asserção numérica própria; significa que os resultados centrais explicitamente cobertos pelos testes têm proteção automatizada.

## Palavras que podem aparecer

| Palavra | Significado |
|---|---|
| DNA | O livro de instruções dentro de cada célula |
| Gene | Um "capítulo" desse livro, com as instruções de um produto |
| GWAS | Um estudo que compara o DNA de pessoas com e sem uma doença |
| Expressão | O quanto um gene está ligado |
| Colocalização | Um teste para saber se dois sinais vêm da mesma diferença no DNA |
| Revisão por pares | A conferência feita por especialistas independentes antes da publicação formal |

Quer mais detalhes? Leia o [guia científico](cientistas.md). Curioso sobre o código? Leia o [guia do desenvolvedor](desenvolvedores.md).
