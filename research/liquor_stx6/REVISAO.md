# Revisão independente da 13ª redação do plano

Feita em 01/01/2027, depois dos consertos, por revisores que não escreveram o plano nem os consertos. Cada
achado foi conferido no código antes de virar mudança.

| Revisor | Commit revisado | O que cobriu | Achados |
|---|---|---|---|
| CodeRabbit | `aba4012` | o que mudou desde `9bf3199` | 5, todos procediam |
| `analisar` (OpenCode Go) | `d9415a3` | os arquivos mudados desde `e917dc4` | 8, todos procediam, e 1 ressalva no resumo |
| `analisar` (OpenCode Go) | `07d5995` | os arquivos mudados desde `d9415a3` | 10: 8 procediam, 2 não |

O `analisar` é a revisão por dois modelos com conferência cruzada. Nas duas vezes ele rodou inteiro (42 e 35
minutos; quando a cota bloqueia, sai em segundos). Um dos modelos, `glm-5.3`, não respondeu em nenhuma delas:
os achados são de `kimi-k3.1-pro` e `qwen4-max`.

## O que foi refutado, e o destino

| Achado | Gravidade dada | `CORRECOES.md` |
|---|---|---|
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

## O que não procede, e por quê

- **"797 IDs distintos" seriam 796.** O artefato conta 797 identificadores distintos nos 797 ensaios: os dois
  ensaios da NPPB têm IDs diferentes. 796 é a contagem de **proteínas**. As duas frases estão certas.
- **"excluída" afirmaria que o efeito está fora da margem.** O §5 do plano define o termo no lugar em que o usa:
  a desigualdade prova que uma ponta do IC90 cruza a margem, e "o que a desigualdade **não** diz é que o
  intervalo inteiro está fora". Excluída é a **equivalência a 0,445 DP**, para qualquer `R2g`; nada se afirma
  sobre o efeito. O docstring de `equivalencia_a_margem_fixa` agora diz isso também.

Nenhum achado mudou o texto do plano, o desfecho, a margem, a regra de equivalência ou um limiar.

## O que esta revisão não prova

- Os dois revisores leem diferenças e texto. Nenhum refez a estatística numa rota própria: isso é feito
  pelos testes (t não central do scipy, simulação e `statsmodels`).
- Revisor que não achou erro num ponto não atesta que o ponto está certo.
- Nenhum deles é especialista humano em proteômica de líquor ou em sCJD.
- Os consertos dos erros 89 a 93 são posteriores ao último commit listado acima.
