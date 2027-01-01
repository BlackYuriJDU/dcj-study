# Revisão independente da 13ª redação do plano

> **Há refutações materiais abertas (erros 108 a 115). A 13ª redação não deve ser fundida como está.**

Feita em 01/01/2027, por revisores que não escreveram o plano nem os consertos. Cada
achado foi conferido no código antes de virar mudança.

| Revisor | Commit revisado | O que cobriu | Achados |
|---|---|---|---|
| CodeRabbit | `9bf3199` | a 12ª redação, antes dos consertos | 8 (E1 a E8), todos procediam |
| CodeRabbit | `aba4012` | o que mudou desde `9bf3199` | 5, todos procediam |
| `analisar` (OpenCode Go) | `d9415a3` | os arquivos mudados desde `e917dc4` | 8, todos procediam, e 1 ressalva no resumo |
| `analisar` (OpenCode Go) | `07d5995` | os arquivos mudados desde `d9415a3` | 10: 8 procediam, 2 não |
| `analisar` (OpenCode Go) | `1475487` | os arquivos mudados desde `07d5995` | 3, todos procediam |
| `analisar` (OpenCode Go) | `983a0a7` | os arquivos mudados desde `1475487` | 3, todos procediam |
| `analisar` (OpenCode Go) | `c182d0a` | os arquivos mudados desde `983a0a7` | 6, todos procediam |
| revisor sem contexto ([relatório](REVISAO_SEM_CONTEXTO.md)) | `54d26f8` | o plano inteiro, os scripts e os testes | 9 materiais, 6 menores e 1 cosmético, todos procediam |

O `analisar` é a revisão por dois modelos com conferência cruzada. Nas cinco vezes ele rodou inteiro (42, 35, 25,
21 e 12 minutos; quando a cota bloqueia, sai em segundos, como em
`54d26f8`, que por isso foi ao revisor sem contexto). Nas duas primeiras `glm-5.3` não respondeu e os achados são de
`kimi-k3.1-pro` e `qwen4-max`; nas outras, de `kimi-k3.1-pro` e `glm-5.3`.

## O que foi refutado, e o destino

| Achado | Gravidade dada | `CORRECOES.md` |
|---|---|---|
| os oito erros E1 a E8, descritos no §10 da [`ESCADA.md`](../programa/ESCADA.md) | várias | 55 a 58 e 74 a 77 |
| duas caudas do TOST ligadas por "ou" passavam pelo guarda | menor | 78 |
| o resumo do congelamento omitia a lista do MOESM7 | menor | 79 |
| "a ordem dos commits prova que o plano é anterior à análise" | menor | 79 |
| linhas mensuráveis marcadas "não se aplica" na tabela de mutações | menor | 80 |
| coluna "antes" casada pela posição | menor | 80 |
| `PROGRAMA.md` com MDE e poder pela normal, diferentes dos do plano | **alta** | 81 |
| "797 proteínas" no artefato do programa | média | 82 |
| "797 proteínas" no texto do programa | média | 82 |
| o guarda da exposição liberava "P = 0,05" | média | 83 |
| anexo ausente virava confirmação | média | 84 |
| dois limiares confundidos numa entrada do `CORRECOES.md` | média | 85 |
| no `PROGRAMA.md`, "nenhum valor dela foi lido" não dizia de quem, e lia-se como cegueira total | média | 87 |
| "quatro rotas" e cinco na lista | baixa | 86 |
| a suíte antiga não era conferida sem erro plantado (resumo) | sem nota | 88 |
| o varredor do TOST pulava `\|t_obs\| < 2,4968`, sem `t_crit` | **alta** | 89 |
| o varredor pulava a barra dupla e o `t` isolado | baixa | 89 |
| o sha256 dos anexos era conferido por `assert` | média | 90 |
| a primeira coluna era projetada sem passar pela lista | baixa | 90 |
| a `ARTE_PREVIA.md` omitia a lista do MOESM7 como exposição | média | 91 |
| a tabela de mutações escondia um espaço duplicado | baixa | 92 |
| a introdução do bloco no `CORRECOES.md` trocava quem achou o quê | baixa | 93 |
| a linha do erro 87, acima, era ambígua | média | 93 |
| o varredor do TOST pulava fórmula com `×` ou com `max(…, 0)` | **alta** | 94 |
| "continua cego" passava pelo guarda da exposição | média | 95 |
| "o log2FC cai" passava pelo guarda da exposição | média | 95 |
| o guarda da atribuição causal só lia o plano | média | 97 |
| "nenhuma célula foi extraída" passava pela lista aprovada | média | 98 |
| a coluna "antes" aceitava qualquer pasta | baixa | 99 |
| o varredor do TOST jogava fora os argumentos do limiar | **alta** | 100 |
| a atribuição causal era procurada por seis conectivos | média | 101 |
| o selo da exposição não alcançava o `CHANGELOG.md` | média | 102 |
| inteiro e decimal com ponto entravam na prosa sem conferência | baixa | 103 |
| comando com caminho inexistente na `ESCADA.md` | baixa | 104 |
| este arquivo omitia a rodada do CodeRabbit em `9bf3199` | baixa | 105 |
| a parada do controle positivo não parava com booleano do numpy | **material** | 106 |
| cinco contas erradas passavam pelos testes do veredito | **material** | 107 |
| "equivalência excluída, com certeza" | **material** | 108, aberto |
| as 12 células informam a distribuição do painel, e o §2 não diz | **material** | 109, aberto |
| a regra dos 30% não tem estado no veredito | **material** | 110, aberto |
| o percentil só filtra a direção prevista | **material** | 111, aberto |
| o controle da sintaxina-16 não define "subir" | **material** | 112, aberto |
| ordem, parada e percentil do controle positivo | **material** | 113, aberto |
| a frase obrigatória pode sair falsa, e o intervalo não tem regra | **material** | 114 e 115, abertos |
| seis menores e um cosmético no texto do plano | menor | 116 a 122, abertos |

## O que não procede, e por quê

- **"797 IDs distintos" seriam 796.** O artefato conta 797 identificadores distintos nos 797 ensaios: os dois
  ensaios da NPPB têm IDs diferentes. 796 é a contagem de **proteínas**. As duas frases estão certas.
- ~~**"excluída" afirmaria que o efeito está fora da margem.**~~ Foi recusado aqui em `07d5995`, porque o §5 define o
  termo. O revisor sem contexto mostrou que a recusa estava errada: virou o erro 108.

Nenhum conserto mudou ainda o texto do plano. Os abertos mudam, e os 110 a 113 tocam nas regras de decisão. O que o
revisor sem contexto **não** refutou: a regra do TOST, o limiar 2,4968, e todos os números das tabelas do §5 e do §6.

## O que esta revisão não prova

- O CodeRabbit e o `analisar` leem diferenças e texto. Só o revisor sem contexto refez a estatística numa rota
  própria; fora ele, isso é feito pelos testes (t não central do scipy, simulação e `statsmodels`).
- Revisor que não achou erro num ponto não atesta que o ponto está certo.
- Nenhum deles é especialista humano em proteômica de líquor ou em sCJD.
- Os consertos dos erros 106 e 107 são posteriores ao último commit listado acima.
- Alguns guardas do texto do plano procuram frases proibidas (o número da redação, por exemplo). Guarda assim sempre deixa passar uma redação em que ninguém pensou. A garantia
  fechada é o sha256, do plano e das outras quatro cópias: nenhuma frase muda nelas sem quebrar o selo.
