# Programa de pesquisa — o que vem depois da camada de proteína

*Escrito em 2026-12-31, depois do merge do PR #109. Revisão prevista a cada braço concluído.*

> **Isto não é um pré-registro.** É a ordem de trabalho e o porquê de cada braço. Nenhuma análise
> abaixo começa sem o seu próprio plano congelado por sha256 e **publicado na `main` antes** de o
> dado ser lido. O braço anterior falhou exatamente nisso — plano commitado antes dos dados, mas
> publicado junto com os resultados — e a falha está em [`CORRECOES.md`](../../CORRECOES.md),
> terceira leva de dezembro.

Os números de viabilidade deste arquivo saem de [`scripts/poder.py`](scripts/poder.py) e estão
protegidos por `tests/test_programa.py`. Nenhum resultado novo sobre a sCJD é afirmado aqui.

O portão de arte prévia exigido abaixo **já foi rodado** e está em
[`ARTE_PREVIA.md`](ARTE_PREVIA.md), com o que foi buscado, em que índice, o que foi lido em texto
completo e o estado de cegueira de cada braço. Ele corrigiu três afirmações deste arquivo antes do
merge; a versão anterior está em [`CORRECOES.md`](../../CORRECOES.md).

---

## 1. Onde o projeto está, sem autoindulgência

O repositório tem 33 achados, 10 conferências cegas e um registro público de erros. O método está
maduro. A ambição, não. Vale separar quatro níveis:

| Nível | O que produz | Quem percebe |
|---|---|---|
| 1 | Aperta uma afirmação nossa | Ninguém de fora |
| 2 | Um resultado que o campo cita | Quem estuda príon |
| 3 | Um **recurso** que o campo usa (dado, modelo, ferramenta) | Quem analisa dados de príon |
| 4 | Muda o que alguém **faz**: um alvo priorizado ou descartado, um ensaio desenhado diferente | Quem financia e quem trata |

As três camadas da Parte I são nível 1 e 2. Somadas, **não mudam o que ninguém faz**. Elas valem
porque fecham perguntas que o próprio projeto declarou em aberto, e porque são baratas. Não valem
como horizonte. A Parte II é a tentativa de chegar ao nível 4.

---

## 2. Parte I — quatro camadas imediatas

### Camada A — a sintaxina-6 no líquor de quem tem a doença

**Pergunta.** O nosso resultado mostra que *o alelo de risco* move a sintaxina-6 no líquor de
pessoas sem príon (+0,121 DP; PP.H4 0,980). Nunca se perguntou se *a doença* a move.

**Dado.** Mammana 2025 — citação convencional Bentivenga 2026, com três primeiros autores de
contribuição igual —, [doi:10.1186/s40478-025-02168-9](https://doi.org/10.1186/s40478-025-02168-9):
797 ensaios (796 proteínas distintas) por Olink no líquor de 42 MM(V)1, 42 VV2, 42 MV2K e 42 controles. Sete comparações na
tabela suplementar 3, pública. **A sintaxina-6 está no painel** (Cell Regulation), com uma linha em
cada comparação, e nenhum valor da sintaxina-6 foi lido. De três outras proteínas,
12 células de desfecho foram vistas por acidente, e isso está declarado no plano (`CORRECOES.md`, erro 54).
Também foi lida, de propósito, a identificação das 80 proteínas candidatas do MOESM7: a sintaxina-6 **não está**
nessa lista, o que é informação derivada dos resultados e enviesa contra a direção prevista.

**O INV foi rodado antes de congelar o plano** (`ARTE_PREVIA.md` §5.1): a tabela suplementar 3 traz
**797 × 7 = 5.579 linhas, nenhuma filtrada por FDR**, com log2FC bruto e beta ajustado por idade e
sexo lado a lado. O risco que matava esta camada não se realizou.

A presença no painel foi confirmada por **fonte independente que não mede sCJD** (Mravinacová 2020,
[doi:10.3390/ijms21249425](https://doi.org/10.3390/ijms21249425), que lista "STX6 and STX16" no painel
Cell Regulation), e a busca literal por `STX6`, `Syntaxin` e `syntaxin` no texto completo de Mammana
2025 não retorna nenhuma ocorrência — por isso o braço é extensão, com **exposição parcial declarada**. Dois detalhes da
plataforma entram declarados no plano: os ausentes são imputados por KNN (k = 3) e **NPX é log2**, de
modo que a conversão para desvio-padrão é um passo explícito. O caveat da réplica de painel, por outro
lado, **não se aplica à sintaxina-6**: o INV mostrou que ela está em um painel só, e a única proteína
do painel inteiro com dois ensaios é a NPPB. E o mesmo arquivo traz a **sintaxina-16** (`STX16`), da
mesma família SNARE, no mesmo painel e sem sinal de GWAS na sCJD — controle de especificidade
pré-declarado que só existe porque a tabela não é filtrada.

**Arte prévia adjacente.** Um preprint de 2026 (Puerta e col.,
[doi:10.64898/2026.02.12.26345733](https://doi.org/10.64898/2026.02.12.26345733), **só o resumo
aberto**) reporta randomização mendeliana priorizando STX6 para a sCJD a partir de proteoma de líquor.
É a mesma direção do nosso +0,121 DP e **não é esta pergunta**: lá o instrumento é genético, aqui o
desfecho é o nível em quem tem a doença.

**Por que não é a mesma pergunta de antes.** Efeito de genótipo e efeito de estado da doença são
coisas diferentes. Se houver diferença, ela tanto pode ser causa quanto consequência. O produto desta
camada é dizer isso com número, não encontrar um sinal.

**Regra, a congelar antes.** Uma proteína declarada de antemão, direção prevista (mais sintaxina-6
em doentes), α = 0,05 unilateral, sem correção por 797 testes. O contraste primário é sCJD contra
controles; os subtipos são secundários e declarados como tal.

**O que o desenho enxerga** (os números são os do plano congelado,
[`../liquor_stx6/PRE_REGISTRO.md`](../liquor_stx6/PRE_REGISTRO.md) §6; poder de 80%). Os MDE são **cota
inferior**, porque o artigo não publica o quanto idade e sexo diferem entre os grupos:

| Comparação | n | MDE, unilateral 0,05 | Bonferroni 797 unilateral | Bonferroni 797 bilateral |
|---|---|---|---|---|
| sCJD vs controles | 126 + 42 | **0,445 DP** | 0,852 DP | 0,885 DP |
| Um subtipo vs controles | 42 + 42 | **0,547 DP** | 1,070 DP | 1,113 DP |
| Subtipo vs subtipo | 42 + 42 | **0,547 DP** | 1,070 DP | 1,113 DP |

Poder para efeitos menores, no contraste primário, no melhor caso: 30% para 0,2 DP; **51% para 0,3 DP**;
72% para 0,4 DP; 88% para 0,5 DP. **Um nulo aqui não exclui nada**, e isso entra no plano antes do resultado.

**O confundidor que pode anular a leitura de subtipo.** O tempo entre o início dos sintomas e a
punção difere muito entre os grupos (mediana 1,1 mês no MM(V)1 contra 8,0 no MV2K). Qualquer proteína
que acompanhe a progressão vai parecer específica de subtipo. Declarado antes.

**O que mata a camada.** Se Mammana 2025 ou outro trabalho já reportar a sintaxina-6 nesse contraste,
vira reprodução, não extensão. Portão de arte prévia obrigatório antes do plano.

**Custo.** Horas. **Nível 2.**

### Camada B — replicar o pQTL em amostras maiores

Hoje o resultado está em 3.506 pessoas e num aptâmero só.

| Fonte | n | Tecnologia | O que resolve | Bloqueio |
|---|---|---|---|---|
| Fenland (Synapse, pasta syn51824537) | 10.708 | SomaScan | Poder | Conta gratuita e aceite do próprio usuário: a restrição é de autoassinatura, sem certificação nem perfil validado |
| deCODE (Ferkingstad 2021) | 35.559 | SomaScan | Poder | Aceite de termos na própria página do deCODE; o servidor de download está em manutenção anunciada até 2027-01-04 |
| UK Biobank PPP (syn51471422, sintaxina-6) | ~33.000 | **Olink** | **Aptâmero contra outra tecnologia** | Nenhuma restrição de acesso no arquivo nem na pasta; basta a conta |

Os três bloqueios acima foram conferidos na fonte em 2026-12-31 (API pública do Synapse e página de
dados do deCODE), não supostos.

O UK Biobank é o mais valioso: é a única rota pública que separa "a proteína não muda" de "o
aptâmero não enxerga esta proteína", que é a dúvida central do GAL3ST1.

**Custo.** Semanas, e parado enquanto as contas não existirem. **Nível 2.**

### Camada C — a discordância célula–animal, e o que ela vale

Reli o estudo funcional do MRC Prion Unit (Hill 2025,
[doi:10.1007/s00401-025-02946-8](https://doi.org/10.1007/s00401-025-02946-8)). A contradição não é
entre nós e eles: está **dentro do mesmo artigo**.

- **Em célula:** menos sintaxina-6 → **mais** infectividade associada à célula. Contraria a genética humana.
- **Em camundongo:** os sem o gene adoecem **menos**. Concorda com a genética humana.

Refiz a tabela 1 deles ([`dados/hill2025_tabela1.tsv`](dados/hill2025_tabela1.tsv), transcrita e
reconferida na tabela publicada), por oito rotas estatísticas bilaterais em vez de uma. Agregando as quatro
diluições, **27/51 contra 19/56**; razão de chances de Mantel-Haenszel **3,0**, estratificada por
dose. Mas o teste de Mantel-Haenszel dá **p = 0,085**, contra o **p = 0,050** que o artigo reporta
pela regressão logística. A direção é a mesma; a força da evidência depende do método, e ela já estava
na fronteira.

**De quanto depende, com número.** O p do genótipo vai de **0,042 a 0,085** conforme a rota, e a
direção não muda em nenhuma delas:

| Rota | p |
|---|---|
| logística genótipo + dose como fator, razão de verossimilhanças | 0,042 |
| qui-quadrado na tabela colapsada, sem correção | 0,047 |
| logística genótipo + dose como fator, Wald | 0,049 |
| logística com a dose linear em log10, Wald | 0,050 |
| Fisher exato na tabela colapsada | 0,053 |
| qui-quadrado na tabela colapsada, com correção | 0,074 |
| exato condicional estratificado por dose | 0,083 |
| Mantel-Haenszel com correção de continuidade | 0,085 |

Todos os oito são **bilaterais**. O exato condicional também devolve o unilateral, 0,0415, que por
construção fica abaixo do piso: a faixa acima é só dos bilaterais, e `resultados/poder.json` guarda o
unilateral em campo separado para que ninguém o leia como nona rota.

**Duas coisas que a tabela publicada mostra sem dizer.** A razão de chances da linha "Combined",
**2,19 (1,01–4,56)**, é a **bruta**: sai de 27·37 ÷ 24·19 e ignora a dose, enquanto o P = 0,0500 vem,
pelos próprios métodos do artigo, de uma logística "with genotype and dose as factors". Ajustar por
dose **afasta** a estimativa do nulo — 3,01 pela logística com a dose como fator, 3,0 por
Mantel-Haenszel. O que o intervalo da estimativa ajustada faz depende da rota, e isso tem de ser dito
na mesma frase: **contém o 1 por Mantel-Haenszel/Robins-Breslow-Greenland (0,996–9,009) e exclui o 1
pela logística com a dose como fator (1,003–9,050)**. E o intervalo publicado não se reproduz por nenhuma das três rotas
tentadas na tabela bruta: Wald 1,004–4,779, perfil de verossimilhança 1,011–4,839, exato condicional
0,937–5,149. O limite inferior coincide com o do perfil; o superior, com nenhum. O artigo não declara
o método do intervalo, então isso fica como **não reproduzido**, não como erro. O limite inferior 1,01
sai do perfil, e também do escore e do teste-baseado; o superior 4,56 não sai de nenhuma, e o ponto
médio em log do intervalo publicado não cai sobre 2,19, então ele não é log-simétrico em torno da
estimativa sob erro-padrão nenhum.

**E o vão de 2,19 para 3,0 não é confundimento escondido: é não-colapsabilidade.** A razão de chances
não é colapsável, então mesmo que o efeito fosse idêntico em todas as diluições, a estimativa
agrupada ficaria mais perto de 1 do que a de cada estrato. `scripts/poder.py` mede isso: uma OR
condicional constante de 3,0 nestas margens produz uma colapsada de **2,13**, sem nenhum
confundimento por dose. Dizer "a tabela mostra sem dizer" sugeriria ocultação, e não é o caso — é a
aritmética do estimador.

**A direção não depende da célula com zero.** Sem a diluição mais alta (a que tem 1/11 contra 0/15), a
OR de Mantel-Haenszel cai de 2,996 para **2,694**; só com as duas diluições menores, **2,332**. Fica
acima de 1 nas três leituras.

**Isso importa muito.** Essa é a única evidência *in vivo* que sustenta a direção que concorda com a
genética humana, e ela é frágil por três lados ao mesmo tempo: o intervalo publicado encosta em 1
(1,01–4,56), o intervalo da estimativa ajustada por dose contém 1 por uma das duas rotas
(0,996–9,009 por Mantel-Haenszel), e o p atravessa 0,05 conforme o método. Dizer isso
em público, com a conta aberta, já é uma contribuição.

**A dose letal mediana, resolvida como ambiguidade do artigo.** A frase publicada é: *"reduced in
Stx6−/− mice by a log order of magnitude relative to Stx6+/+ mice (10^5.82 LD50/mL and 10^6.61
LD50/mL, respectively)"*. Há dois antecedentes possíveis para o "respectively": o par mais próximo
(*"reduced in Stx6−/− … relative to Stx6+/+"*) dá 5,82 ao Stx6−/−, e o par mais distante
(*"Stx6+/+ and Stx6−/− mice"*) daria 5,82 ao Stx6+/+ e contradiria a própria oração. Pelo antecedente
mais próximo, que é a leitura normal, há **uma** leitura consistente: **5,82 no Stx6−/− e 6,61 no
Stx6+/+**, que é também a coerente com a direção da taxa de ataque. Fica declarada como leitura, e o
artigo **não** é acusado de se contradizer: é uma frase ambígua com uma saída. A diferença também depende do método: 0,79 log10 por Spearman-Kärber, cerca de
0,5 log por Reed e Muench.

**O lado animal da predição da Subida 1 já está publicado, com número.** No mesmo artigo o tempo de
incubação não muda: mediana 139 dias (IC95% 134–141) no Stx6−/− contra 140,5 (139–144) no Stx6+/+, sem
diferença em cinética de propagação, PrPSc, NfL sérico, neurotoxicidade ou regulação compensatória de
outras sintaxinas. Em príon, o camundongo diz "age na instalação, não no curso" **com estimativa**; o
humano diz o mesmo **sem estimativa nenhuma**. É exatamente aí que a Subida 1 entra.

**Mas a frase tem escopo, e o escopo é príon.** O mesmo grupo publicou um segundo camundongo, agora em
tauopatia (Hill e col. 2026, Acta Neuropathol 151:44,
[doi:10.1007/s00401-026-03009-2](https://doi.org/10.1007/s00401-026-03009-2)): nele a deleção da
sintaxina-6 **muda** desfecho de curso — resgate parcial do déficit motor dos meses 1 a 4, proteção da
marcha aos 5,5 meses, efeito sobre peso e fragilidade, menos neurodegeneração cortical aos 3 meses,
mais cobertura sináptica aos 5, e *aumento* localizado de patologia tau no mesmo animal. Os próprios
autores reafirmam o contraste: *"syntaxin-6 did not affect prion propagation kinetics or toxicity
during established disease"*. Quer dizer: a mesma perda que não mexe no curso do príon mexe no curso da
tauopatia. Isso não enfraquece a Subida 1 — reforça a pergunta de que ninguém mediu o lado **humano**
da duração, e acrescenta uma coluna ao dossiê (`ARTE_PREVIA.md` §5.2).

**Declaração de cegueira.** Eu **já li** essa tabela. Esta camada não pode ser cega: a parte de
refazer a conta publicada é reprodução; qualquer leitura adicional é declarada como pensada depois de
ver o dado.

**Custo.** Dias. **Nível 2**, isolada. Dentro da Subida 1, nível 4.

---

### Camada D — o limite do "não replicou" no Leste Asiático

**Pergunta.** Saiu o primeiro GWAS de sCJD em população chinesa (A R e col. 2026, Alzheimers Dement
e71999, [doi:10.1002/alz.71999](https://doi.org/10.1002/alz.71999); 143 casos, 301 controles de
ascendência chinesa do 1000 Genomas). Ele examina os três loci europeus e reporta **p = 0,58 em STX6 e
em GAL3ST1**, observando que a frequência do alelo líder é parecida com a europeia. Um leitor
apressado conclui que os nossos dois loci não replicam fora da Europa. **Quanto dessa conclusão o
desenho sustenta?**

**O que já está calculado** (`scripts/poder.py`, saída em `resultados/poder.json`):

| Locus | OR europeia conferida no arquivo | p na coorte chinesa | OR detectável a 80% de poder (α 0,05) | Poder para a OR europeia |
|---|---|---|---|---|
| STX6 (rs3747957) | 1,16 | 0,58 | **1,50** | **18%** |
| GAL3ST1 (rs2267161) | 1,18 | 0,58 | **1,54** | **19%** |

**Controle positivo.** O artigo declara o próprio poder, mas no limiar de **descoberta**:
*"≥80% power only for variants with OR ≥ 2.40 at MAF = 0.50"*. A mesma rotina reproduz 2,469 contra os
2,40 publicados (erro de 2,9%; o método do artigo não é declarado). Reproduzido o número deles, a
extensão é só trocar o limiar: um locus declarado de antemão testa-se a α 0,05, não a 5×10⁻⁸.

**Conclusão.** `p = 0,58` nos dois loci **não é falha de replicação**: é o resultado esperado de um
teste com 18% de poder. O artigo é cuidadoso onde importa — λ_GC 0,976 e intercepto do LDSC 0,987
(EP 0,007), sem sinal de inflação apesar dos controles do 1000 Genomas. A única lacuna é que o poder
publicado é o da descoberta e o parágrafo da replicação não traz o dele.

**Rótulos.** **reprodução** (o MDE de descoberta do próprio artigo) + **descritivo** (o limite do teste
de replicação). Nada aqui diz que os loci replicam no Leste Asiático: diz que esse estudo não tinha
como saber. **Declaração de cegueira:** não cego, p e λ já lidos; só há conta sobre número publicado.

**Custo.** Horas, e a conta já está feita. Falta o relatório próprio e a linha de `FINDINGS.md`.

---

## 3. Parte II — três subidas

### Subida 1 — Dossiê de alvo: a sintaxina-6 serve, ou não serve?

**O problema real do campo.** Hill e Mead escrevem, numa revisão de 2025
([doi:10.1007/978-3-031-97055-9_10](https://doi.org/10.1007/978-3-031-97055-9_10)), que sair da
associação genética para a intervenção é justamente o que não se sabe fazer com STX6 e GAL3ST1.
Ninguém juntou as evidências numa decisão.

**A peça nova, e o que ela não é.** Existe GWAS público de **duração da doença** e de **idade de
início**, só entre casos de sCJD (Hummerich 2024; depositados como GCST90435377 e GCST90435378). O
projeto usou esses arquivos apenas para calibrar a análise de inflação, no agregado do genoma: os
nossos loci nunca foram olhados neles **por nós**. Mas a literatura já olhou, e disse que não há nada.
O próprio Hummerich 2024 escreve, nos resultados, que *"there was no evidence that the sCJD genetic
susceptibility genes, STX6 or GAL3ST1 ... modify clinical phenotypes"*, e na discussão que *"The only
locus common to both GWAS studies is PRNP, with no evidence that SNPs at the STX6 or GAL3ST1 loci have
any effect on clinical phenotypes in lead SNP association, gene-based or pathway analyses."*

Então o braço não descobre um buraco: ele **mede** um. O que está publicado é um negativo narrativo —
sem estimativa, sem intervalo, sem efeito mínimo detectável e sem teste de equivalência. Pelas regras
deste repositório, "sem evidência" não vira "sem efeito" enquanto não houver margem declarada antes e
teste de equivalência. O produto é o **limite**: de quanto o alelo de risco poderia mover a duração
sem que este GWAS percebesse.

O experimento em camundongo afirma a mesma coisa pelo lado animal, e com estimativa (tempos de
incubação na Camada C): a sintaxina-6 age no **começo** — em pegar a doença — e não na velocidade
depois de instalada. Logo:

> **Predição, reescrita:** o alelo de risco do STX6 tem efeito sobre o **risco** e um efeito sobre a
> **duração** contido numa margem declarada antes de abrir o arquivo. O códon 129, que se sabe afetar
> o curso, é o controle positivo embutido: tem de aparecer, e o artigo mostra que aparece — se não
> aparecer na nossa conta, o erro é nosso e o braço para.

Dois detalhes técnicos decidem se a conta sai certa. Primeiro: nesses dois arquivos **o beta se refere
ao alelo menor, qualquer que seja o `effect_allele`**; o repositório já mostrou isso
([`../inflacao_gwas_rota2/`](../inflacao_gwas_rota2/RELATORIO.md)) e quem consultar a direção sem
corrigir publica o sinal trocado. Segundo: a duração foi modelada depois de uma transformação Box-Cox,
então converter desvio-padrão em meses é aproximação, declarada como tal.

Se o limite sair estreito, a genética humana e o animal passam a contar a mesma história com número, e
a célula vira a peça fora do lugar. Se sair largo, o que se publica é o tamanho do que esse GWAS não
consegue ver **nos nossos loci**. Isso ainda não existe publicado: a S11 Fig de Hummerich 2024 traz
uma grade de poder × tamanho de efeito × MAF a n = 3.773, mas ela é aplicada ao rs1799990 e aos três
líderes sugestivos (HDHD5, FHIT, EREG), **nunca a STX6 nem a GAL3ST1** (`ARTE_PREVIA.md` §5.5). A
máquina existe; o número para os nossos loci, não. É esse número que falta, e dizê-lo assim é mais
honesto do que dizer que nada existe.

**Segunda peça: pedir poder emprestado à doença grande.** A sintaxina-6 está implicada em paralisia
supranuclear progressiva e em Alzheimer, que têm GWAS dezenas de vezes maiores que o da sCJD. Se o
mecanismo é o mesmo tráfego vesicular, as perguntas que a amostra da sCJD não aguenta responder podem
ser respondidas na amostra grande, e trazidas de volta. O projeto já mostrou que a direção do STX6
concorda entre sCJD e PSP.

**O que o dossiê entrega.** Não um número: uma **decisão falsificável**. O que precisaria ser verdade
para que baixar a sintaxina-6 ajude; qual evidência sustenta cada elo; onde está a contradição; e
**qual é o único experimento que resolve**. Mais a ponte de escala, e ela só funciona com a unidade de
cada número escrita antes da comparação:

| Elo | Número | Unidade, por extenso | Referência |
|---|---|---|---|
| Camundongo | OR 3,0 | chance de adoecer de **quem tem** o gene contra quem não tem, em dose limitante | ter Stx6 ÷ não ter |
| Camundongo, invertido | OR **0,33** | o que **apagar** o gene faz com a chance de adoecer | 1 ÷ 3,0 |
| Risco humano | OR ≈ 1,16 | por **alelo** de risco, no risco de sCJD ao longo da vida | alelo G ÷ alelo A |
| Proteína | +0,121 DP | por **alelo** de risco, no nível de sintaxina-6 no líquor | alelo de risco |

Escrito assim, a pergunta fica em pé: apagar o gene inteiro no camundongo multiplica a chance de
adoecer por **0,33**, enquanto um alelo comum move o risco humano por cerca de 1,16 e a proteína por
0,121 DP. O passo que falta não é comparar 3,0 com 1,16 — é saber quanto de proteína um knockout total
tira em relação a um alelo, e esse fator de conversão ainda não existe em lugar nenhum. É isso que o
dossiê tem de imprimir, etapa por etapa, com a unidade em cada uma.

**Custo.** 1 a 2 meses. **Nível 4:** direciona dinheiro de bancada de outras pessoas.

### Subida 2 — Julgamento do eixo sulfatídeo: atacar a nossa própria maior alegação

A afirmação mais vistosa do projeto é que o sinal de risco no GAL3ST1 é o mesmo que levanta o
sulfatídeo no sangue (PP.H4 0,999), e que, fora do locus, mais sulfatídeo acompanha mais risco. Essa
segunda parte já está rotulada como exploratória e frágil: sete instrumentos, e cai para p = 0,34 ao
tirar dois.

**A subida é tentar derrubá-la com tudo**: instrumentos de GWAS lipidômicos maiores, MR bidirecional,
colocalização em cada instrumento, controles negativos, e a pergunta de mediação pela substância
branca tratada com o método certo (e com o aviso de que colocalização não é mediação).

Dois desfechos, ambos bons. Se cair, o projeto derruba em público a sua própria manchete — e esse é o
ato de maior integridade disponível. Se resistir, aponta um fator **modificável** numa doença sem
nenhuma prevenção, que é o maior teto de recompensa do programa inteiro.

**Custo.** 2 a 4 meses, e depende de aparecer GWAS de sulfatídeo maior que o atual. **Nível 3 a 4**,
com a menor probabilidade de sucesso das três.

### Subida 3 — Atlas aberto da história natural da sCJD, e simulador de ensaio

**O gargalo que ninguém resolve.** Há pelo menos quatro ensaios correndo ou abrindo (ION717,
PrP-siRNA do Broad, ALN-6457 da Regeneron, efavirenz em Pequim) numa doença com sobrevida mediana de
2,8 a 15 meses conforme o subtipo, sem braço placebo eticamente sustentável daqui para frente, e com
dezenas de participantes cada. Os desfechos estão sendo escolhidos **agora**.

**O que construir, só com dado público:**

1. **Sobrevida individual reconstruída** a partir das curvas de Kaplan-Meier publicadas de todas as
   coortes de sCJD, pelo método de Guyot, com o erro da digitalização medido e declarado.
2. **Incidência** por idade, sexo, ano e país, extraída dos relatórios públicos de vigilância.
3. **Trajetórias de biomarcadores** (NfL, tau, RT-QuIC) onde publicadas.
4. **Simulador aberto de ensaio**: dado um desfecho, um subtipo e um efeito, qual é o n necessário; e
   se uma coorte histórica pode servir de controle externo, com qual viés.

O projeto já tem as peças de partida: `teto_prevencao/`, `poder_preclinico/` e o cálculo de efeito
mínimo detectável da inclinação do NfL.

**Por que é o mais alto.** É um recurso durável que não existe aberto, que a indústria não vai
publicar e que a academia não é paga para fazer. Qualquer patrocinador teria de usá-lo ou discordar
dele em público. **Nível 4**, e o de efeito mais duradouro.

**Custo.** 4 a 8 meses. **Risco principal:** erro de digitalização e heterogeneidade entre épocas e
países — mede-se e declara-se, à maneira do repositório. **Limite rígido:** viabilidade de desenho é
metodologia, não clínica. Nenhuma recomendação de tratamento sai daqui.

---

## 4. Ordem, portões e o que depende de fora

1. **Camada A** agora: horas, fecha uma pergunta aberta. Portão: arte prévia antes do plano congelado.
2. **Subida 1** em seguida, absorvendo a Camada C: é a continuação natural e é onde está o salto de nível.
3. **Camada B** quando as contas existirem; ela é insumo da Subida 1 e do GAL3ST1.
3b. **Camada D** a qualquer momento: a conta está feita, não depende de dado novo e protege o programa
   de uma leitura errada que já está publicada.
4. **Subida 3** como projeto de fundo, começando pela reconstrução de sobrevida de duas coortes como piloto.
5. **Subida 2** quando houver GWAS de sulfatídeo maior.

**Portão que não depende de análise:** a inflação do GWAS continua indeterminada e só se resolve com
o intercepto do LDSC que os autores originais usaram. Isso é contato externo, e não acontece sem
pedido explícito do usuário.

**Depende do usuário, não de mim** (conferido na fonte em 2026-12-31): conta gratuita no Synapse,
com um aceite de autoassinatura para o Fenland e nenhuma restrição no arquivo do UK Biobank PPP; o
aceite de termos na página do deCODE, cujo servidor de download volta em 2027-01-04; o segredo
`OPENCODE_API_KEY` para o revisor automático já mergeado; e o segredo `VERCEL_DEPLOY_HOOK` para o site
se atualizar sozinho.

## 5. Regras que valem para todo braço

- Plano congelado por sha256 e **publicado na `main`** antes de o dado ser lido. Desvio vira emenda datada.
- Todo número em texto sai de código que rodou e é protegido por teste.
- Rótulos: reprodução, extensão, hipótese, descritivo. Colocalização não é mediação. Nada de clínica.
- Resultado nulo é contribuição completa, desde que o poder esteja declarado antes.
- Erro achado fica em `CORRECOES.md`. Nada some em silêncio.

## 6. Reprodução

```sh
python3 -I research/programa/scripts/poder.py
python3 -m pytest tests/test_programa.py -q
```
