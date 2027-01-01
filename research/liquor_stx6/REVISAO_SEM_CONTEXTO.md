> **O que é.** Relatório literal de um revisor automático sem o contexto do trabalho, em 01/01/2027, sobre o commit
> `54d26f8`. Recebeu só o plano, os scripts, os testes e os dois artefatos JSON, com a tarefa de refutar. Não abriu
> anexo nem usou rede, conferido nos comandos que rodou. O destino de cada achado está em [`REVISAO.md`](REVISAO.md).

# Revisão independente do pré-registro `research/liquor_stx6/PRE_REGISTRO.md`

**Resultado.** A aritmética resiste: todos os números das tabelas do §5 e do §6 saem por rota independente, e a regra do TOST está certa. Não resistem a declaração de exposição do §2, a palavra "excluída" do §5, as regras de decisão dos §8, §10 e §11 (várias exigem decisão nova) e parte dos testes.

**Método.** Usei `scipy.stats.nct` com raiz própria, OLS simulado com idade e sexo, e `poder.py` mutado em cópia. Nenhum anexo foi aberto e não usei rede. Abreviações: PR = `PRE_REGISTRO.md`, P = `scripts/poder.py`, T = `tests/test_liquor_stx6.py`.

## Os 8 pontos

**1. TOST e estados: PARCIAL.**
- **Regra e limiar: não refutados.** Com gl 164, t_crit = 1,654198 e limiar = 2,496795 (publicado 2,4968, PR:179). A regra equivale a |t| < 0,84260, ou P bilateral > 0,4007. O fator é positivo e cancela nas duas caudas.
- **Tamanho do teste.** O erro tipo I exato na margem, com s estimado, é 0,0487 (nominal 0,05).
- **Texto contra código.** Comparei o §10 com `veredito()` em 24.005 valores de t, 4 percentis e controle True/False. Só houve diferença nas fronteiras exatas, por ponto flutuante ou pelo arredondamento de 2,4968. Com entrada bem formada, os estados são exaustivos e exclusivos.
- **Refutado:** a parada falha quando o controle não é o literal `False` (P:221, achado M1).

**2. Unidade da margem: NÃO REFUTADO.**
- A margem vale 0,4449 DP com R2g = 0 e 0,4974 com R2g = 0,20. O que um "passa" autoriza (PR:289-291) está correto.
- A justificativa de PR:195-197 é imprecisa (achado m1).

**3. Direção das tabelas: NÃO REFUTADO.** MDE e |d| são cota inferior; o poder a efeito fixo é cota superior.

| Tabela | Recalculado |
|---|---|
| MDE primário | 0,4449 / 0,8524 / 0,8847 |
| MDE 42+42, gl 80 | 0,5472 / 1,0698 / 1,1128 |
| MDE por R2g 0 / 0,05 / 0,10 / 0,20 | 0,4449 / 0,4564 / 0,4689 / 0,4974 |
| Inflação | 1 / 1,0260 / 1,0541 / 1,1180 |
| Poder 0,2 a 0,6 DP | 29,9 / 51,3 / 72,3 / 87,5 / 95,6% |
| Poder 0,3 / 0,4 / 0,445 com R2g = 0,20 | 44,2 / 63,9 / 71,9% |
| \|d\| mínimo | 0,3518 / 0,4643 / 0,5970 / 0,8123 |
| Normal contra t | 0,8333 contra 0,8524 (diferença 0,0191) |

O OLS simulado confirma: d = 0,3 com R2g = 0,252 dá poder 0,4224, e a nct dá 0,4229.

**4. Desigualdade de exclusão: PARCIAL.**
- **A conta está certa.** Os IC90 publicados batem: [−0,027; 0,562], [−0,651; −0,062] e [−2,08; −1,49]. A não passagem do TOST contra 0,445 DP vale para todo R2g.
- **A palavra está errada.** PR:213 chama isso de equivalência "excluída — com certeza" (achado M2).
- A faixa começa em 0,84336, não em 0,843 (achado c1).

**5. Cegueira: REFUTADO em parte.**
- A admissão das 12 células é honesta, e o que se diz de `estrutura.py` confere com o código.
- O §2 subestima o que três pares (P, Q) revelam (achado M3) e tem contradições internas (achado m2).

**6. Conversões: NÃO REFUTADO**, com premissas não declaradas (achado m3). Estão certos: P/2 por cauda, sinal vindo do beta, gl = 168 − 4, e Bonferroni com 0,05/797 por cauda ou dividido por 2.

**7. Executabilidade: REFUTADO.** Achados M4 a M8.

**8. Testes: REFUTADO em parte.** Quatro mutações estatísticas passam por todos os testes que pude rodar (achado M9).

## Achados MATERIAIS

**M1. A parada do controle positivo é ignorada com booleano do numpy** (P:221, `if controle_positivo is False`).
- Entrada: `veredito(-2.0, 126, 42, percentil=95, controle_positivo=np.bool_(False))`. Saída: "efeito na direcao contraria". Com t = 0, a saída é "limite estreito".
- `0` e `None` dão o mesmo. `np.bool_` é justamente o que `(beta > 0).all()` devolve.
- Com `None` (controle não conferido) a função também lê o desfecho, contra o §8, e T exige esse comportamento (`veredito(0.0, …) == "limite estreito"` sem controle).
- Conserto: `if controle_positivo is None: raise` e `if not bool(controle_positivo): parado`, com teste para `np.False_`, `0` e `None`.

**M2. "Equivalência excluída, com certeza" é falso como leitura** (PR:195-213, P:241-261).
- Com efeito verdadeiro zero, a regra devolve "excluida" em 40,0% das vezes. Com 0,15 DP, em 54,6%.
- Exemplo: t = 0,85 dá ponto 0,151 DP e IC90 [−0,143; 0,446], e o plano manda escrever "excluída".
- Contradiz o próprio §10 (PR:357): "ausência de demonstração, não demonstração de ausência". Excluir equivalência exigiria o IC inteiro fora da margem.
- Conserto: trocar por "o TOST contra 0,445 DP não passa para nenhum R2g; equivalência **não demonstrável**". Renomear o estado `excluida`.

**M3. Os pares (P, Q) já vistos informam a distribuição do painel** (PR:3-5, 52, 59-66).
- Se Q é BH dentro da comparação, 797·P/Q limita o posto da proteína. Com Q < 0,05, a fração significativa é ≥ P/Q; com Q ≥ 0,05, é < P/Q.
- Exemplo inventado: P = 0,03 e Q = 0,05 revelam cerca de 478 de 797 (60%) com P ≤ 0,03.
- Em 8.000 simulações, três pares ao acaso sempre deram limites corretos. Eles decidiram sozinhos a regra dos 30% em 10% a 60% delas, conforme o cenário.
- O limiar de 30% foi escolhido depois dessa exposição, e o §2 não diz que ela alcança a distribuição.
- Conserto: declarar isso no §2 sem transcrever valor. Tirar da regra dos 30% o poder de decidir, ou relatar as duas leituras sempre.

**M4. Regra dos 30% contra o veredito do §10** (PR:329-332 contra 350-365).
- Acima de 30%, o primário é lido "só pelo percentil". Não há estado para isso, e `veredito()` não recebe a fração.
- Exemplo: t = 0,5 (P = 0,62), percentil 92, 40% com q < 0,05. O §10 e o código dizem "limite estreito"; o §8 manda ler só o percentil, que passa do corte.
- Conserto: dizer se a regra muda o estado ou só acrescenta ressalva, e codificar.

**M5. O percentil só filtra uma direção, e "indeterminado" engole diferença demonstrada** (PR:329-331, 355-358).
- t = 5 (P = 1,5·10⁻⁶) com percentil 89 dá "indeterminado". t = −2 com percentil 60 dá "efeito na direção contrária".
- Se o painel inteiro cair, uma queda comum vira achado, que é o que o §8 chama de "ruído com p bonito". No sentido previsto, uma diferença demonstrada some do veredito, embora a pergunta primária seja "difere?".
- Conserto: estado próprio "diferença demonstrada, não distinta do painel" e filtro simétrico (percentil ≤ 10) na direção contrária.

**M6. "Subir" não está definido no controle da sintaxina-16, e a inferência é inválida** (PR:315-318).
- t₆ = 1,70 (p unilateral 0,046) e t₁₆ = 1,60 (0,056) seriam "especificidade" com diferença desprezível.
- Com o mesmo efeito verdadeiro de 0,3 DP nas duas e independência, "6 sobe e 16 não" ocorre em 25% das vezes.
- O teste da diferença precisa da covariância entre as duas, que beta e P não dão.
- Conserto: definir "subir" e proibir "especificidade" como conclusão. Relatar os dois betas com intervalo.

**M7. Controle positivo: ordem impossível, parada ambígua e percentil sem definição.**
- **Ordem** (PR:373): o controle vem antes da distribuição dos 797, mas o critério exige o decil superior dos 797 betas (PR:310). Calcular esse corte já usa STX6 e STX16.
- **Parada**: "o braço para e vira nota" (PR:297) e "mata a ideia" (PR:364) contra "até investigar" (PR:300). Não se diz se o braço volta quando a causa for poder ou detectabilidade.
- **Percentil**: no posto 80 do topo dá 90,09 contando ≤ e 89,96 contando <; o p empírico é 0,1004. Nesse posto, a definição decide se o controle passa e o estado da STX6.
- Conserto: fixar "posto ≤ 79" (ou 80). Calcular o controle por código, sem exibir STX6 nem STX16. Dizer quando a parada é definitiva.

**M8. A frase obrigatória pode sair falsa, e o intervalo primário não tem regra.**
- PR:258-261 obriga, "qualquer que seja o resultado", que um nulo "não exclui" 0,2 ou 0,3 DP. Com t = −1 (P = 0,319) a ponta superior do IC90 é 0,117 DP, ou 0,130 com R2g = 0,20. Os dois efeitos ficam fora na direção prevista; para 0,2 caber, R2g teria de passar de 0,66.
- O §1 promete "de quanto, com intervalo", mas nenhuma seção fixa nível, unidade ou fórmula do IC do beta.
- Conserto: condicionar a frase ao IC observado. Declarar IC = beta ± t·|beta|/t_obs em NPX e o nível.

**M9. Erros estatísticos que passam nos testes.** Mutei `poder.py`, regerei o JSON e rodei a suíte, comparando com a base. Nenhuma falha nova em:

| Mutação | Entrada | Certo | Mutado |
|---|---|---|---|
| Estado positivo com t **bilateral** | t = 1,8, percentil 95, controle ok | direção prevista | indeterminado |
| Estado contrário com t bilateral | t = −1,8 | direção contrária | indeterminado |
| Margem fixa com IC95 em vez de IC90 | t = 0,7 | indeterminada | excluida |
| Margem fixa com IC80 | t = 1,0 | excluida | indeterminada |
| `d_de_p` com inflação ao quadrado | P = 0,01, R2g = 0,20 | 0,519 | 0,580 |

- Causa: os testes usam t = ±2, ±3, ±10 e 1,2, longe de 1,654 e de 0,843, e exigem de `d_de_p` só "maior que a base".
- Também não há função, nem teste, para (beta, P) → t com sinal, percentil, critério do controle ou fração de 30%, que são as entradas do veredito. Com percentil em fração (0,95), sai "indeterminado" sem erro.
- Conserto: testar em t_crit ± 0,001 e 0,8434 ± 0,001, conferir `d_de_p` por igualdade e congelar essas quatro funções com dados sintéticos.

## Achados MENORES

- **m1** (PR:195-197). O erro-padrão em NPX é derivável: |beta|/t_obs. Exemplo: beta 0,20 e P 0,10 dão 0,121. O que falta é s ou R2g. Se o artigo trouxer média e DP de idade e proporção de sexo por grupo, R2g pode ser aproximado, e o plano não diz se trazem.
- **m2** (§2). "Nenhum número do plano vem dela" (PR:59) contradiz "não dá para provar" para 90 e 30% (PR:61-62). PR:60 diz que a comparação vem da tabela abaixo, mas nenhuma linha trata de `CJD vs CTRL`. O §2 só conta a ausência da STX6 no MOESM7, não se STX16, NEFL, MAPT e ENO2 estavam nas 80 lidas, e o §8 se intitula "declarados antes de olhar". Conserto: declarar isso e o que se leu dos controles no texto do artigo.
- **m3** (§4, §5). Premissas não declaradas:
  - O rodapé liga os betas ao modelo ajustado; não diz que o P é desse modelo nem que é bilateral.
  - O gl 164 supõe um modelo por comparação. Com modelo único de 4 grupos (gl 162) o primário não muda, mas o MDE de subtipo vai de 0,547 a 0,545, e os de Bonferroni de 1,070 e 1,113 a 1,044 e 1,084.
  - Variância igual com 126 contra 42: se o DP dos controles for o dobro, o α real é 11,3%; se for o dos casos, 1,2%.
- **m4** (PR:358). "Indeterminado é o desfecho mais provável" não tem conta. Com efeito zero e controle aprovado, "limite estreito" tem 59,9%, contra no máximo 35% de "indeterminado". A frase só vale acima de cerca de 0,12 DP, e depende do percentil.
- **m5** (§9, PR:338). Os casos são 42 por subtipo por desenho. O primário é a média de uma mistura artificial, não da população com sCJD, e isso não está declarado.
- **m6** (§4). O log2FC bruto é "secundário" sem regra para sinal discordante do beta. As outras 6 comparações não têm papel nem correção declarados.

## Achado COSMÉTICO

- **c1** (PR:211). "Em todo t_obs entre 0,843 e 1,654": em 0,843 a desigualdade ainda não vale, pois o corte é 0,84336. Escrever 0,844.

## O que não pude verificar

- Os dados e o artigo: modelo do P, arredondamento, definição de Q, existência de dados demográficos por grupo, medianas do §9 e "49 de 92".
- Os 15 testes que já falham na cópia intacta, 14 deles por arquivo ausente (o do sha256 trocado não diagnostiquei). Li esses testes e nenhum avalia as funções mutadas em M9, mas não os executei por completo.
- O sha256 do congelamento, a cronologia do §2 e o que as 12 células diziam. M3 mostra o que pares (P, Q) permitem inferir, não que alguém inferiu.
