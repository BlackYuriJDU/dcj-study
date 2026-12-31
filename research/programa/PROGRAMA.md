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

## 2. Parte I — três camadas imediatas

### Camada A — a sintaxina-6 no líquor de quem tem a doença

**Pergunta.** O nosso resultado mostra que *o alelo de risco* move a sintaxina-6 no líquor de
pessoas sem príon (+0,121 DP; PP.H4 0,980). Nunca se perguntou se *a doença* a move.

**Dado.** Mammana 2025 — citação convencional Bentivenga 2026, com três primeiros autores de
contribuição igual —, [doi:10.1186/s40478-025-02168-9](https://doi.org/10.1186/s40478-025-02168-9):
797 proteínas por Olink no líquor de 42 MM(V)1, 42 VV2, 42 MV2K e 42 controles. Sete comparações na
tabela suplementar 3, pública. **A sintaxina-6 está no painel** (Cell Regulation), com uma linha em
cada comparação. Conferi só isso; nenhum valor dela foi lido.

A presença no painel foi confirmada por **fonte independente que não mede sCJD** (Mravinacová 2020,
[doi:10.3390/ijms21249425](https://doi.org/10.3390/ijms21249425), que lista "STX6 and STX16" no painel
Cell Regulation), e a busca literal por `STX6`, `Syntaxin` e `syntaxin` no texto completo de Mammana
2025 não retorna nenhuma ocorrência — por isso o braço é extensão e **continua cego**. Dois detalhes da
plataforma entram declarados no plano: 27 proteínas são medidas em mais de um painel e **só uma
réplica é mantida**, os ausentes são imputados por KNN (k = 3), e **NPX é log2**, de modo que a
conversão para desvio-padrão é um passo explícito.

**Por que não é a mesma pergunta de antes.** Efeito de genótipo e efeito de estado da doença são
coisas diferentes. Se houver diferença, ela tanto pode ser causa quanto consequência. O produto desta
camada é dizer isso com número, não encontrar um sinal.

**Regra, a congelar antes.** Uma proteína declarada de antemão, direção prevista (mais sintaxina-6
em doentes), α = 0,05 unilateral, sem correção por 797 testes. O contraste primário é sCJD contra
controles; os subtipos são secundários e declarados como tal.

**O que o desenho enxerga** (`poder.py`, poder de 80%):

| Comparação | n | MDE, unilateral 0,05 | MDE se exigirem Bonferroni 797 |
|---|---|---|---|
| sCJD vs controles | 126 + 42 | **0,44 DP** | 0,86 DP |
| Um subtipo vs controles | 42 + 42 | **0,54 DP** | 1,06 DP |
| Subtipo vs subtipo | 42 + 42 | **0,54 DP** | 1,06 DP |

Poder para efeitos menores, no contraste primário: 0,30 para 0,2 DP; **0,52 para 0,3 DP**; 0,73 para
0,4 DP; 0,88 para 0,5 DP. **Um nulo aqui não exclui nada**, e isso entra no plano antes do resultado.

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
reconferida na tabela publicada), por seis rotas estatísticas em vez de uma. Agregando as quatro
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

**Duas coisas que a tabela publicada mostra sem dizer.** A razão de chances da linha "Combined",
**2,19 (1,01–4,56)**, é a **bruta**: sai de 27·37 ÷ 24·19 e ignora a dose, enquanto o P = 0,0500 vem,
pelos próprios métodos do artigo, de uma logística "with genotype and dose as factors". Ajustar por
dose **afasta** a estimativa do nulo — 3,01 pela logística com a dose como fator, 3,0 por
Mantel-Haenszel — e ao mesmo tempo alarga o intervalo até incluir o 1 (0,996 a 9,009 por
Robins-Breslow-Greenland). E o intervalo publicado não se reproduz por nenhuma das três rotas
tentadas na tabela bruta: Wald 1,004–4,779, perfil de verossimilhança 1,011–4,839, exato condicional
0,937–5,149. O limite inferior coincide com o do perfil; o superior, com nenhum. O artigo não declara
o método do intervalo, então isso fica como **não reproduzido**, não como erro.

**Isso importa muito.** Essa é a única evidência *in vivo* que sustenta a direção que concorda com a
genética humana, e ela é frágil por três lados ao mesmo tempo: o intervalo publicado encosta em 1, o
intervalo da estimativa ajustada por dose contém 1, e o p atravessa 0,05 conforme o método. Dizer isso
em público, com a conta aberta, já é uma contribuição.

**A dose letal mediana, resolvida como ambiguidade do artigo.** A frase publicada é: *"reduced in
Stx6−/− mice by a log order of magnitude relative to Stx6+/+ mice (10^5.82 LD50/mL and 10^6.61
LD50/mL, respectively)"*. O "respectively" atribui 5,82 ao Stx6+/+; a oração anterior, ao dizer que a
dose efetiva **caiu** no Stx6−/−, exige o contrário. As duas leituras não cabem na mesma frase. A
leitura coerente com a direção da taxa de ataque é **5,82 no Stx6−/− e 6,61 no Stx6+/+**, e fica
declarada como leitura. A diferença também depende do método: 0,79 log10 por Spearman-Kärber, cerca de
0,5 log por Reed e Muench.

**O lado animal da predição da Subida 1 já está publicado, com número.** No mesmo artigo o tempo de
incubação não muda: mediana 139 dias (IC95% 134–141) no Stx6−/− contra 140,5 (139–144) no Stx6+/+, sem
diferença em cinética de propagação, PrPSc, NfL sérico, neurotoxicidade ou regulação compensatória de
outras sintaxinas. O camundongo diz "age na instalação, não no curso" **com estimativa**; o humano diz
o mesmo **sem estimativa nenhuma**. É exatamente aí que a Subida 1 entra.

**Declaração de cegueira.** Eu **já li** essa tabela. Esta camada não pode ser cega: a parte de
refazer a conta publicada é reprodução; qualquer leitura adicional é declarada como pensada depois de
ver o dado.

**Custo.** Dias. **Nível 2**, isolada. Dentro da Subida 1, nível 4.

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
consegue ver — que também não existe em lugar nenhum.

**Segunda peça: pedir poder emprestado à doença grande.** A sintaxina-6 está implicada em paralisia
supranuclear progressiva e em Alzheimer, que têm GWAS dezenas de vezes maiores que o da sCJD. Se o
mecanismo é o mesmo tráfego vesicular, as perguntas que a amostra da sCJD não aguenta responder podem
ser respondidas na amostra grande, e trazidas de volta. O projeto já mostrou que a direção do STX6
concorda entre sCJD e PSP.

**O que o dossiê entrega.** Não um número: uma **decisão falsificável**. O que precisaria ser verdade
para que baixar a sintaxina-6 ajude; qual evidência sustenta cada elo; onde está a contradição; e
**qual é o único experimento que resolve**. Mais a ponte de escala: apagar o gene inteiro no
camundongo dá razão de chances 3,0; o alelo humano move a proteína 0,12 DP e o risco cerca de 1,16
por alelo. Essas duas magnitudes são compatíveis? Se um knockout total rende tão pouco quanto um
alelo comum, alguma das leituras está errada.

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
