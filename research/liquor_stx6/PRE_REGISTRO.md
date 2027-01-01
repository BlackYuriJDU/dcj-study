# Pré-registro: a sintaxina-6 no líquor de quem tem sCJD

Escrito a partir de 31/12/2026, **antes** de ler o desfecho da sintaxina-6, dos controles ou a
distribuição do painel, mas **depois** de ver por acidente 12 células de desfecho de outras três
proteínas: a cegueira é **parcial**, e o §2 diz exatamente o que foi visto. Congelado por sha256 em
`CONGELAMENTO.md` e publicado na `main` antes de a tabela ser analisada.

> **Qual redação é esta está em [`CONGELAMENTO.md`](CONGELAMENTO.md), não aqui.** Este documento não
> declara o próprio número de redação, de propósito: cada correção mudava o número num arquivo e
> deixava o outro para trás, e o portão do sha256 não pega isso, porque o sha muda de qualquer jeito.
> A tabela de redações, com o sha256 e o motivo de cada uma ter caído, é a única cópia. A primeira
> redação foi congelada e revisada antes do merge, e a revisão achou
> seis problemas — dois deles afirmações deste documento que o código não sustentava (§2 e §5).
> Estão todos corrigidos aqui e registrados em [`../../CORRECOES.md`](../../CORRECOES.md). Nenhuma
> correção se apoiou em valor de desfecho, mas todas vieram depois da exposição declarada no §2.

Rótulo: **extensão**. Nada aqui é causalidade nem clínica. Se houver diferença, ela tanto pode ser
causa quanto consequência da doença, e o produto deste braço é dizer isso com número — não achar sinal.

## 1. A pergunta

Este repositório já mostrou que *o alelo de risco* move a sintaxina-6 no líquor de doadores **sem**
príon: +0,1214 DP por alelo (IC +0,0759 a +0,1668), PP.H4 0,9795
([`../proteina_gal3st1/RELATORIO.md`](../proteina_gal3st1/RELATORIO.md)). Ninguém perguntou se *a
doença* a move.

> **Pergunta primária.** O nível de sintaxina-6 no líquor de pessoas com sCJD definida difere do de
> controles sem doença neurodegenerativa, e de quanto, com intervalo?

## 2. O que eu já vi, antes de congelar (declaração de cegueira)

**Li, e está em `resultados/estrutura.json`, impresso por `scripts/estrutura.py`:** nome das abas,
dimensões, cabeçalho, as três linhas de rodapé, a contagem de linhas por comparação, o **selo do
conjunto de ensaios** de cada comparação e o metadado de plataforma da sintaxina-6 e dos controles.

**Li, mas não está no artefato:** a lista dos 797 ensaios com UniProt, gene e painel. Dela o artefato
guarda o **selo** (`sha256` da lista ordenada de identificadores), e é por ele que um auditor confere:
recalcula o selo a partir do anexo e compara. A lista em si não é versionada, pela mesma regra que
mantém os anexos fora do repositório.

**Li, e é exposição que precisa ser superdeclarada:** o MOESM7 se intitula *"…of most promising
biomarker candidates"*, e eu li dessa lista as colunas de identificação das 80 proteínas — o bastante
para saber que **a sintaxina-6 não está nela**. Essa ausência não é estrutura: é informação **derivada
dos resultados do artigo**, em baixa resolução, e **enviesa contra a direção prevista**, porque se os
autores tivessem visto a sintaxina-6 subir ela provavelmente estaria entre os candidatos. Fica
declarado aqui porque a função desta seção é superdeclarar e porque §3 usa esse conteúdo. Não muda
nenhum número do plano; muda a honestidade do rótulo, e é contra mim, não a favor.

**Li por acidente, e não devia: 12 células de desfecho.** Em 31/12/2026, às 06:02 UTC, cerca de onze
horas antes do commit da primeira redação, um script de rascunho que nunca foi versionado
(`inv_estrutura.py`) imprimiu as seis primeiras linhas do MOESM4. Três delas são de dado: **4E-BP1,
5'-NT e AARSD1**, na comparação `CJD vs CTRL`, que é a primária, com log2FC, beta, P e Q. São as três
primeiras linhas da planilha, não três escolhidas pelo resultado. Os valores não são transcritos aqui,
de propósito. As doze redações anteriores declaravam não ter lido "nenhuma célula", "de nenhuma
proteína": **era falso**, e só foi percebido na auditoria de 01/01/2027 (erro 54 do
[`../../CORRECOES.md`](../../CORRECOES.md)), que leu o registro da sessão com os decimais mascarados,
mas com os sinais de log2FC e beta dessas três proteínas ainda visíveis.

**O que essa exposição pode ter afetado, e o que não pôde.** Nenhum número do plano vem dela:
`poder.py` só recebe tamanhos de grupo, e a proteína, a comparação e a direção vêm das fontes da tabela
abaixo. O que não dá para provar é influência sobre os limiares escolhidos por juízo **depois** dela
(percentil 90, decil superior, 30% com q < 0,05). Por isso este pré-registro não se apresenta como
cego, e sim como de **exposição parcial declarada**, e o relatório tem de repetir isso.

**Não li, até onde a auditoria alcança:** nenhum valor de desfecho da sintaxina-6, da sintaxina-16, de
NEFL, MAPT ou ENO2; nenhum de qualquer outro ensaio em `CJD vs CTRL`; e nenhum, de nenhuma proteína,
nas outras 6 comparações. A auditoria cobriu o registro da sessão que baixou os anexos, do primeiro
download ao último commit dela; não alcança o registro interno de um subagente que aquela sessão usou
para revisar outro PR.

**O que o código garante, exatamente.** Depois de achar o cabeçalho, `estrutura.py` projeta cada linha
de dado só para as colunas de identificação: uma `Linha` contém apenas essas colunas, e **pedir uma
coluna de desfecho pelo nome levanta `CegueiraViolada`**. Então nenhum desfecho pode ser impresso,
somado ou gravado sem acrescentar uma leitura nova — que apareceria no diff. Um teste comportamental
(`test_nenhum_valor_de_desfecho_sai_na_estrutura`) roda a rotina sobre uma planilha com a mesma forma
e sentinelas nas quatro colunas de valor, e falha se o sentinela aparecer na saída.

**O que o código não garante, e fica dito:** nada impede alguém de editar o próprio script. A garantia
é sobre o que estes dados contêm, não sobre o futuro do arquivo. A primeira redação deste documento
dizia que "a cegueira é propriedade do código, não da minha disciplina" enquanto o script lia a
planilha inteira para memória e usava a lista de recusa só para *relatar* quais colunas de desfecho
existiam. Era falso. E a garantia também não cobre o que rodou **fora** do script: foi um rascunho, e
não o `estrutura.py`, que imprimiu as 12 células acima.

**Exposição prévia que precisa ser dita, porque enviesa a direção prevista:**

| O que eu já sabia | De onde | Por que importa |
|---|---|---|
| O alelo de risco anda com **mais** sintaxina-6 no líquor (+0,121 DP) | nosso `../proteina_gal3st1/` | a direção prevista abaixo é a mesma; não é uma previsão independente |
| Randomização mendeliana prioriza STX6 para sCJD a partir de proteoma de líquor | Puerta e col. 2026, preprint [doi:10.64898/2026.02.12.26345733](https://doi.org/10.64898/2026.02.12.26345733), **só o resumo** | é instrumento genético, não estado de doença: outra pergunta, mesma direção |
| Perder o gene no camundongo reduz o risco de instalar a doença | Hill e col. 2025, [doi:10.1007/s00401-025-02946-8](https://doi.org/10.1007/s00401-025-02946-8) | "mais sintaxina-6, mais doença" é a leitura do campo |
| O artigo-fonte **não** reporta a sintaxina-6 | busca literal por `STX6`, `Syntaxin`, `syntaxin` no texto completo: 0 ocorrências | é o que faz deste braço extensão e não reprodução |

## 3. Dado, fixado agora

Bentivenga GM, Mammana A, Gogishvili D e col., **Acta Neuropathol Commun 2026;14(1):14**
([doi:10.1186/s40478-025-02168-9](https://doi.org/10.1186/s40478-025-02168-9), online 15/12/2025,
CC-BY; autoria conferida no Crossref). Olink PEA, 9 painéis Target 96 (828 ensaios, 27 proteínas
repetidas → **797 linhas de ensaio**), normalização por amostras-ponte com `OlinkAnalyze` 4.2.0,
imputação KNN (k = 3), **NPX em log2**. Atenção à unidade: as 797 linhas são **ensaios**, e o universo
de testes é 797; as **proteínas distintas são 796**, porque a NPPB tem dois ensaios no painel
(`identificadores_distintos == linhas_de_dado == 797` prova que o identificador é do ensaio, não do
gene). Nenhum número derivado muda — Bonferroni, percentil e as 5.579 linhas contam ensaios. Grupos: 42 MM(V)1 + 42 VV2 + 42 MV2K = **126 casos** e **42 controles**
não neurodegenerativos.

| Anexo | Papel | sha256 (em `dados/FONTES.tsv`) |
|---|---|---|
| MOESM3 — *Supplementary Table 1* | lista dos 797 ensaios, sem valor nenhum | `07c7d8db…` |
| MOESM4 — *Supplementary Table 3* | **o dado**: 797 × 7 = 5.579 linhas, log2FC, beta, P, Q | `6ef62887…` |
| MOESM7 — *Supplementary Table 6* | anotação de 80 proteínas; a sintaxina-6 **não** está nela | `e01fa7ae…` |

Nada disso é versionado: `scripts/obter_anexos.py` baixa e confere o sha256 de todos os bytes.

**Nada é filtrado, e isso foi conferido por conjunto e não por contagem.** As 7 comparações têm o
mesmo selo sha256 da lista ordenada de identificadores, e esse selo é igual ao do anexo do painel. Uma
comparação com um ensaio ausente e outro duplicado manteria a contagem em 797 e passaria numa
conferência de contagem; o selo pega a troca.

## 4. Desfecho primário: um só

- **Proteína:** sintaxina-6 (`STX6`, UniProt **O43752**, painel *Cell Regulation*).
- **Comparação:** `CJD vs CTRL` — **126 contra 42**.
- **Estimativa:** o **beta ajustado**, que o rodapé do próprio anexo declara: *"Beta coefficients from
  the linear model including age, sex, and diagnostic group as covariates are shown"*. O log2FC bruto
  entra como secundário, nunca como primário.
- **Teste:** unilateral, α = 0,05, **sem correção pelas 797**, porque a proteína e a direção estão
  declaradas aqui, antes do dado.
- **Direção prevista:** **maior nos doentes**. Vem da exposição prévia de §2, não de um raciocínio
  independente, e isso fica dito.
- **Réplica de painel:** não há ambiguidade para esta proteína. A sintaxina-6 está em **um** painel só;
  a única proteína do painel com **duas linhas** é a NPPB (`resultados/estrutura.json`). Isso não
  contradiz as 27 repetidas do §3: as 27 têm **uma** linha cada, cujo campo de painel lista mais de um
  painel, e a aritmética fecha em dois passos: **770 linhas de painel único + 27 linhas multi-painel =
  797 linhas**, e **797 linhas + 31 fatias extras = 828 ensaios**, que é o número dos métodos. (A
  redação anterior escrevia "770 + 31", que dá 801 — o texto errado ao lado do teste certo, de novo.)
  Conferido em
  `test_a_aritmetica_dos_828_ensaios_fecha`, que é uma reprodução independente dos métodos do artigo.

## 5. Escala e unidade, declaradas antes — e o fator que não é publicado

NPX é **log2**, e a tabela publica beta e P, **não** o erro-padrão. A conversão para desvio-padrão é,
então, um passo explícito. A primeira redação escreveu `SE = s · sqrt(1/n1 + 1/n2)`, que é o
erro-padrão do contraste **sem ajuste**. O beta primário vem de um modelo **com** idade e sexo, e aí o
erro-padrão do coeficiente de grupo é outro:

```
SE(beta_grupo) = s · sqrt([(XᵀX)⁻¹]gg) = s · sqrt( (1/n1 + 1/n2) / (1 - R2g) )

⟹  |d| = |beta| / s = t_obs · sqrt( (1/n1 + 1/n2) / (1 - R2g) ),
      com t_obs = t⁻¹(1 − P/2) nos graus de liberdade do modelo e o sinal vindo do beta
```

`R2g` é o R² de regredir o indicador de grupo sobre idade e sexo: mede o quanto casos e controles
diferem nessas covariáveis. **O artigo não publica `R2g`.** Como `1/sqrt(1 − R2g) ≥ 1`, todo valor em
desvios-padrão calculado aqui é uma **cota inferior** de `|d|`, não uma igualdade — e o mesmo vale
para o MDE, que é uma cota inferior do efeito que o desenho realmente precisa. Ordem de grandeza:

| Se `R2g` for | Inflação do erro-padrão | MDE do primário |
|---|---|---|
| 0 (grupo ortogonal a idade e sexo) | 1,000 | 0,445 DP |
| 0,05 | 1,026 | 0,456 DP |
| 0,10 | 1,054 | 0,469 DP |
| 0,20 | 1,118 | 0,497 DP |

O `s` desta conta é o **desvio-padrão residual do modelo ajustado** por idade, sexo e grupo — não o
desvio-padrão bruto da amostra. Quem comparar este `d` com um `d` de outra plataforma tem de comparar
com o mesmo `s` **e** carregar esta cota. É esta a exposição da ponte de escala da Subida 1.

**O que o fator desconhecido não estraga, e o que ele estraga.** O veredito de equivalência é
executável sem conhecer `R2g`. Equivalência exige que o IC90 inteiro caiba dentro de (−margem,
+margem), o que são **duas** condições, uma por cauda:

```
superior:  (t_obs + t_crit) · fator  <   limiar · fator
inferior:  (t_obs - t_crit) · fator  >  -limiar · fator
```

O `fator` cancela nas duas, e juntas elas viram **`|t_obs| + t_crit < limiar`**, que depende só de
graus de liberdade, alfa e poder. No primário esse limiar é **2,4968**. A conta está em `limiar_tost`,
o cancelamento é testado em `test_o_veredito_de_equivalencia_e_invariante_ao_fator_desconhecido` e a
cauda inferior em `test_a_regra_de_equivalencia_tem_as_duas_caudas`.

**O valor absoluto é o TOST inteiro, não um detalhe.** Só a condição superior, que é como esta regra
esteve congelada até a 3ª redação, aceitaria efeito grande na direção **oposta** como equivalência:
`t_obs = −10` dá `−8,35 < 2,50` para um IC90 de [−2,08; −1,49] DP, inteiramente fora da margem. Como a
hipótese primária é direcional (mais sintaxina-6 em doentes), a queda é justamente o desfecho contrário
interessante, e a regra sem valor absoluto a apagaria como "nulo forte". É por isso que §10 tem quatro
estados, e não três.

O que ele estraga é a **unidade da margem**. O que cancela é `limiar · fator`, e esse produto cresce
com `R2g`: é 0,445 DP só quando `R2g = 0`, e 0,497 DP quando `R2g = 0,20`. Ou seja, passar no teste
invariante demonstra que o efeito é menor que **o que este desenho detecta a 80% de poder**, e esse
número é ≥ 0,445 DP, não = 0,445 DP.

**Consequência, declarada antes do dado:** equivalência contra uma margem **fixa em DP** não é
executável a partir do beta e do P publicados, porque exigiria `fator(R2g)`, e nem `R2g` nem o
erro-padrão do coeficiente são publicados. Como `fator(R2g) ≥ fator(0)`, o que se pode afirmar em DP é
só num sentido — mas nas **duas caudas**: se

```
(t_obs + t_crit) · fator(0) ≥ +0,445     (a ponta SUPERIOR do IC90 alcança +0,445)
  OU
(t_obs − t_crit) · fator(0) ≤ −0,445     (a ponta INFERIOR do IC90 alcança −0,445)
```

Cada desigualdade diz que **uma ponta** do IC90 cruza a margem, e é só disso que se precisa: o TOST
exige o intervalo inteiro *dentro* de (−0,445, +0,445), então uma ponta fora já o derruba. O que a
desigualdade **não** diz é que o intervalo inteiro está fora. Com `t_obs = 1,5` o IC90 é
[−0,027; 0,562] DP: a ponta superior passa de 0,445, logo equivalência está **excluída**, e mesmo
assim o intervalo **cobre o zero**, logo o efeito não está demonstrado. Excluir equivalência não é
demonstrar efeito: as duas coisas convivem em todo `t_obs` entre 0,843 e 1,654.

então equivalência a 0,445 DP está **excluída** — com certeza, para qualquer `R2g`. O inverso não
vale. Com só a cauda alta, `t_obs = −10` daria IC90 de [−2,08; −1,49] DP, fora da margem por qualquer
`R2g`, e o plano mandaria escrever "equivalência não excluída": era a mesma regra de uma cauda que já
tinha derrubado duas redações, aqui no operador `≥` em vez do `<`, onde o varredor do TOST não olhava. Essa assimetria é o motivo de a
margem do §7 ser declarada em unidades do desenho, e não em DP.

Exemplos no primário, com `R2g = 0` — ou seja, o menor `|d|` compatível com cada P. Em tabela, e não
em prosa, porque em prosa os rótulos podem trocar de lugar sem que nada quebre:

| P bilateral | `\|d\|` mínimo |
|---|---|
| p = 0,05 | 0,352 DP |
| p = 0,01 | 0,464 DP |
| p = 0,001 | 0,597 DP |
| p = 0,00001 | 0,812 DP |

## 6. Efeito mínimo detectável e poder, antes do resultado

Impressos por `scripts/poder.py` (saída em `resultados/poder.json`), poder-alvo 0,80, com quantis da
**t** e poder pela **t não central** nos graus de liberdade do modelo — não pela normal, que na cauda
de Bonferroni subestima o MDE em 0,019 DP no unilateral (0,833 contra 0,852):

| Comparação | n | gl | MDE unilateral α 0,05 | Bonferroni 797 **unilateral** | Bonferroni 797 **bilateral** |
|---|---|---|---|---|---|
| **sCJD vs CTRL (primário)** | 126 + 42 | 164 | **0,445 DP** | 0,852 DP | 0,885 DP |
| cada subtipo vs CTRL | 42 + 42 | 80 | 0,547 DP | 1,070 DP | 1,113 DP |
| subtipo vs subtipo | 42 + 42 | 80 | 0,547 DP | 1,070 DP | 1,113 DP |

**O lado do Bonferroni está declarado porque ele muda o número.** Como §4 declara o primário
**unilateral**, o Bonferroni comparável é o unilateral (0,852 DP). O bilateral (0,885 DP) fica na
tabela porque uma varredura das 797 convencionalmente o usaria, e porque uma coluna só, rotulada
"Bonferroni 797", trocava de lado sem dizer — quem reproduzisse com α = 0,05/797 numa cauda obteria
0,852 e acharia que errou. Nenhum dos dois é o teste primário: o primário não é corrigido pelas 797,
e a razão está no §4.

Poder no primário por tamanho de efeito, com `R2g = 0` (ou seja, o **teto**):

| efeito verdadeiro → poder |
|---|
| 0,2 DP → **30%** |
| 0,3 DP → **51%** |
| 0,4 DP → **72%** |
| 0,5 DP → **88%** |
| 0,6 DP → **96%** |

> **Frase obrigatória no relatório, qualquer que seja o resultado:** um nulo aqui **não exclui** um
> efeito de 0,2 ou 0,3 DP. Com 126 contra 42, o desenho vê um efeito de 0,3 DP
> **cerca de metade das vezes (51%)**, e isso no melhor caso, com `R2g = 0`.
> O número de referência é 0,445 DP, não zero.

**A tabela de poder acima é cota SUPERIOR, e isto vai na direção oposta do resto.** O MDE e o `|d|`
calculados com `R2g = 0` são cota **inferior** — o desenho real é pior. Mas o poder em um efeito
*verdadeiro* fixo tem não-centralidade `d / (fator(0) · inflação(R2g))`, que **cai** com `R2g`: quem
estender a frase "cota inferior" a esta tabela conclui o oposto do verdadeiro. Com `R2g = 0,20`:

| efeito verdadeiro | poder com R2g = 0 | poder com R2g = 0,20 |
|---|---|---|
| 0,3 DP | 51,3% | **44,2%** |
| 0,4 DP | 72,3% | **63,9%** |
| 0,445 DP | 80,0% | **71,9%** |

Ou seja: **com covariável desbalanceada o desenho nem vê 0,445 DP a 80%.** Os 0,445 DP são o MDE do
melhor caso, e isso entra no relatório junto com o resultado, não depois.

*(A primeira redação afirmava aqui um poder abaixo de 50%, com 51% impresso duas linhas acima:
contradição dentro do próprio documento, corrigida em `CORRECOES.md`.)*

## 7. Equivalência, com a margem declarada agora

- **Δ = o MDE do próprio desenho a 80% de poder**, que em DP vale `0,445 · inflação(R2g)`:
  **0,445 DP se `R2g = 0`, e mais que isso se `R2g > 0`** (0,497 DP a `R2g = 0,20`). A margem é
  declarada nesta forma, e não como o número fixo 0,445 DP, porque o número fixo não é testável com o
  que o artigo publica — ver o fim do §5.
- **Procedimento:** TOST, dois testes unilaterais a 0,05, equivalente a checar se o IC90 inteiro cabe
  em (−Δ, +Δ). Na forma executável: **`|t_obs| + t_crit < 2,4968`**. As duas são a mesma regra, porque
  `Δ` carrega o mesmo fator que o IC, e ambas exigem as duas caudas — ver o fim do §5.
- **O que um "passa" autoriza dizer, e o que não autoriza:** autoriza "o efeito é menor que o que este
  desenho detecta a 80% de poder". **Não** autoriza "o efeito é menor que 0,445 DP", que exigiria
  `R2g`. A frase do relatório tem de ser a primeira.
- **Regra dura:** sem este teste, a expressão **"nulo forte" não pode aparecer no relatório**. Um p
  grande sem TOST é "indeterminado", e só.

## 8. Controles, declarados antes de olhar

**Controle positivo — se falhar, o braço para e vira nota.** A parada é conservadora de propósito,
mas o critério **não** diz onde está o erro: um NEFL com beta positivo, q < 0,05 e percentil 89 falha
sem que extração, sinal ou biologia estejam errados, porque q e percentil também dependem de poder,
detectabilidade e da distribuição das outras 796. Se falhar, nada mais é interpretado até investigar
extração, sinal do beta, detectabilidade e poder — nesta ordem, e sem presumir a causa. Três proteínas do painel são marcadores
estabelecidos de sCJD no líquor e **têm** de aparecer aumentadas em `CJD vs CTRL`:

| Proteína | UniProt | Painel |
|---|---|---|
| NEFL (neurofilamento leve) | P07196 | Neuro Exploratory |
| MAPT (tau) | P10636 | Neurology |
| ENO2 (enolase gama, a NSE) | P09104 | Metabolism |

Critério: as três com beta > 0 e **q < 0,05**, e as três no **decil superior** dos 797 betas. Se isso
não acontecer, **nada mais é interpretado** — e o critério, sozinho, não diz por quê: segue-se o
procedimento de investigação declarado no começo desta seção (extração, sinal do beta, detectabilidade,
poder), sem presumir a causa.

**Controle negativo de especificidade — a peça que só existe porque a tabela não é filtrada.** A
**sintaxina-16** (`STX16`, O14662) está **no mesmo painel** *Cell Regulation*, é da mesma família
SNARE, e **não** tem sinal de GWAS na sCJD. Declarado antes: se a sintaxina-6 subir e a 16 não, isso é
especificidade; se as duas subirem junto, é efeito de compartimento ou de painel, e a leitura muda.

**Calibração contra o painel inteiro — e é esta a interpretação primária.** No líquor de uma doença
neurodegenerativa rapidamente fatal, muita proteína sobe. Um p pequeno sozinho não distingue
"sintaxina-6 importa" de "tudo sobe". Então, declarado agora:

1. a **distribuição dos 797 betas** em `CJD vs CTRL`;
2. o **percentil** da sintaxina-6 nessa distribuição;
3. a **fração dos 797 com q < 0,05**, que mede o quanto o sinal do painel é inespecífico;
4. um **p empírico**: a fração dos 797 com beta ≥ beta(STX6).

> **Hierarquia de interpretação, fixada antes:** o teste primário diz se há diferença; o **percentil**
> diz se ela significa alguma coisa. Uma sintaxina-6 no percentil 55 é ruído com p bonito. Se mais de
> 30% dos 797 saírem com q < 0,05, o primário passa a ser lido **só** pelo percentil, e isso fica
> escrito no relatório.

## 9. Confundidores e limites de plataforma, declarados

- **O atraso entre início e punção difere por subtipo** — mediana 1,1 mês no MM(V)1 contra 8,0 no MV2K.
  Qualquer proteína que acompanhe progressão vai parecer específica de subtipo. Isso **não** afeta o
  primário (sCJD vs CTRL), mas invalida leitura causal de qualquer diferença entre subtipos.
- **Idade e sexo** já estão no modelo do artigo; o beta primário é o ajustado. O quanto eles inflam o
  erro-padrão é o `R2g` de §5, e não é publicado.
- **Limite de detecção.** No mesmo painel *Cell Regulation*, Mravinacová 2020
  ([doi:10.3390/ijms21249425](https://doi.org/10.3390/ijms21249425)) detecta cerca de **49 das 92**
  proteínas no líquor total. Não é o mesmo lote nem o mesmo estudo, mas dá tamanho ao problema: se a
  sintaxina-6 estiver perto do limite de detecção, o beta é atenuado e o nulo é ainda menos
  informativo. O relatório tem de dizer se o artigo reporta a fração abaixo do limite para essa
  proteína e, se não reportar, que não dá para saber.
- **Imputação KNN (k = 3)** sobre os ausentes: declarada, não corrigível por fora.
- **Uma réplica mantida** quando a proteína está em mais de um painel: não se aplica à sintaxina-6.

## 10. Veredito em quatro estados, mais a parada do §8, e o que mata a ideia

| Estado | Condição |
|---|---|
| **parado pelo controle positivo** | o controle positivo do §8 **não** passou. Precede a tabela inteira: nenhum dos quatro estados abaixo é devolvido, porque a parada do §8 diz que *nada mais é interpretado*. Não é "indeterminado", que seria uma leitura do dado — aqui leitura nenhuma acontece |
| **efeito na direção prevista** | p unilateral < 0,05 **e** percentil ≥ 90 entre os 797 **e** controle positivo passou |
| **limite estreito** | `\|t_obs\| + t_crit < 2,4968`: o efeito é menor que **o que este desenho detecta a 80% de poder** — 0,445 DP se `R2g = 0`, e mais que isso se `R2g > 0`. **Não** autoriza escrever "menor que 0,445 DP" |
| **efeito na direção contrária** | `−t_obs > t_crit` e o TOST não passa: sintaxina-6 **menor** nos doentes, e **equivalência não demonstrada**. Note que isto *não* diz que o efeito está fora da margem — com `t_obs = −2` o IC90 é [−0,651; −0,062] DP, que ainda cruza a margem. TOST que não passa é ausência de demonstração, não demonstração de ausência. Estado próprio porque a hipótese é direcional, e "indeterminado" o subdeclararia |
| **indeterminado** | nenhum dos três — e é o desfecho mais provável, dito desde já |

Os quatro estados, mais a parada do §8, são impressos por `veredito()` em `scripts/poder.py`, que
recebe `percentil` e `controle_positivo` e devolve a parada antes de qualquer outro estado. Três não bastam: com três, um
efeito grande no sentido contrário cairia em "indeterminado".

**O que mata a ideia:** controle positivo falhando. **O que a enfraquece sem matar:** sintaxina-6 e
sintaxina-16 subindo igual; ou mais de 30% do painel com q < 0,05.

## 11. Regra de leitura e ordem de execução

1. Baixar os três anexos e conferir o sha256 (`scripts/obter_anexos.py`).
2. Rodar `scripts/estrutura.py` e conferir que a estrutura e os selos batem com
   `resultados/estrutura.json`.
3. **Só então** ler a tabela, e nesta ordem: primeiro os três controles positivos, depois a
   distribuição dos 797, depois a sintaxina-16, e **por último** a linha da sintaxina-6.
4. Qualquer desvio deste plano vai para `EMENDAS.md`, datado, dizendo o que eu já sabia na hora.

## 12. O que este braço não é

Não é mediação, não é causalidade, não é diagnóstico e não é biomarcador. Colocalização não é mediação,
e diferença de nível em doente não é mecanismo. O produto é um número com intervalo onde hoje não há
número nenhum.
