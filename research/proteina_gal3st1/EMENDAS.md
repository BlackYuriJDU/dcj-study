# Emendas ao pré-registro da camada de proteína

Cada item diz a data, o que eu já tinha visto quando decidi e o que mudou. O plano original está em
[`PRE_REGISTRO.md`](PRE_REGISTRO.md), congelado por sha256 em [`CONGELAMENTO.md`](CONGELAMENTO.md).

## 1. Orientação pelo alelo de risco (29/12/2026) — correção de código

**O que eu tinha visto:** a primeira saída completa dos sete arquivos, com posteriores e sinais.

A primeira versão de `retrato()` em `scripts/analise.py` rotulava o efeito da proteína como "por
alelo de risco" mas usava o alelo de efeito do arquivo da sCJD. Nos três líderes, esse alelo é o
**protetor** (o z da sCJD é negativo), então todos os sinais da tabela de direção saíam invertidos.
Achei isso relendo a saída contra o arquivo de pares, antes de escrever o relatório.

Corrigido: a orientação passou a ser por variante, pelo sinal do beta da sCJD naquela variante, e o
JSON agora grava também `alelo_de_efeito_do_arquivo_scjd` para a conferência ser possível de fora.
Com a correção, o efeito da sintaxina-6 no líquor passou de −0,121 para **+0,121 por alelo de
risco**, e o do sulfatídeo no GAL3ST1 de −0,21 para +0,21. Nenhuma posterior muda: o coloc não
depende da orientação, só a leitura de direção (P4) dependia. Nada do que está no relatório foi
calculado com a versão errada.

## 2. O arquivo afro-americano chegou tarde (29/12/2026)

**O que eu tinha visto:** os sete outros arquivos, já analisados, e uma primeira versão deste
relatório escrita sem o oitavo.

O arquivo de GAL3ST1 no plasma de 466 afro-americanos (AASK, GCST90238999) tem 457 MB e a conexão
caiu em cinco tentativas, com `Connection reset by peer` e `EOFError: Compressed file ended before
the end-of-stream marker was reached`. O script não grava recorte de fluxo incompleto, por
construção, então nada chegou a ser gravado errado. Numa tentativa posterior ele baixou inteiro:
14.535.092 linhas lidas, md5 `6e378e74f766a4b1edaf041034e73d63` conferido contra o publicado, 2.462
variantes na janela e 883 pares. A primeira versão deste relatório, escrita antes disso, dizia que
P5 ficaria sem a parte que dependia desse arquivo; ela foi reescrita com o resultado, que é o que o
plano previa: PP.H4 0,098, sem sinal cis, e SNP.PP.H4 0,512 contra 0,488 entre as duas candidatas.
Nada foi omitido nem substituído: o que mudou foi que a análise pré-registrada ficou completa.

## 3. Acréscimos pós-hoc, declarados como tais (29/12/2026)

**O que eu tinha visto:** os resultados dos sete arquivos.

- **Sensibilidade ao tamanho da janela.** PP.H4 recalculado em ±100 kb e ±50 kb, além dos ±250 kb
  pré-registrados. Não estava no plano. Nenhum posterior se move (STX6 no líquor fica em 0,9795 nas
  três janelas).
- **Poder a \|z\| = 4 para efeitos de referência** (0,05, 0,10 e 0,1214 desvio-padrão). O plano
  pedia só o MDE (P6). O valor 0,1214 é o efeito que apareceu na sintaxina-6 do líquor, escolhido
  depois de vê-lo; serve para dar escala aos nulos, não é um limiar.
- **`coloc.susie` no par do líquor de STX6.** O plano já previa isto como pós-hoc, no item 6:
  "para a proteína, se houver sinal, declaro a mesma checagem como pós-hoc se ela não couber aqui".
  Rodado com o painel de LD de 503 europeus do 1000 Genomas já versionado no repositório.

## 4. Leitura da regra de calibração com o arquivo de Shetland (29/12/2026)

**O que eu tinha visto:** que o arquivo VIKING (n = 200) tem uma variante com \|z\| 4,23.

A regra de P3 fala dos **seis** arquivos de líquor e soro das duas coortes principais; VIKING e AASK
entraram no plano como "só direção". Mantive a regra como escrita: o VIKING não conta para a
calibração, mesmo passando o limiar numérico. A razão está no relatório — a variante fica a 70 kb do
líder, tem efeito de 0,70 desvio-padrão com frequência 0,93 em 200 pessoas e nenhum efeito de risco.
Registro aqui porque a decisão foi tomada depois de ver o número, e porque ela não muda o veredito de
nenhuma hipótese: o painel já não era cego pelo líquor de STX6.

## 5. O deslocamento de build não é constante dentro da janela (29/12/2026)

**O que eu tinha visto:** os resultados dos oito arquivos e o relatório já escrito, antes da revisão
independente descrita no item 6.

O `PRE_REGISTRO.md` pedia conferir o deslocamento b38 − b37 "em pelo menos três rsID por janela". A
primeira rodada usou **duas** por janela, as duas na vizinhança do líder, a 7,4 kb uma da outra numa
janela de 500 kb: conferiam 1,5% da largura. Isso é desvio do plano, e é o desvio que escondeu o
problema abaixo.

Ao acrescentar duas âncoras de borda por janela, conferidas no Ensembl REST nas duas builds, duas
delas discordaram: `rs4823089` (chr22) por 2 pb e `rs6076676` (chr20) por 1 pb. O deslocamento
liftover é constante por blocos, e `obter_pqtl.py` usa **um** deslocamento por janela, então o
`pos37` que ele reconstrói erra nos blocos que não são o do líder. Como `junta` pareava por posição
exata, essas variantes simplesmente não pareavam: 235 a 295 nos quatro arquivos do GAL3ST1 (19,8% a
21,4% dos pares) e 131 e 146 nos dois do PRNP (10,6% e 11,3%). Cinco delas foram conferidas uma a uma no Ensembl GRCh37 (`rs35289401`,
`rs59731356`, `rs78278646`, `rs1382038`, `rs6116369`): em todas, a posição verdadeira é a do arquivo
da sCJD, ou seja, era a mesma variante com a coordenada reconstruída errada, não uma vizinha.

**O que mudou.** Quatro âncoras por janela (duas no centro, duas nas bordas), a conferência passa a
exigir `pos38` (a coluna que o arquivo harmonizado traz como verdade) e a abortar se alguma âncora
faltar, e o pareamento aceita desvio de até 2 pb, do menor para o maior, com os alelos casando e sem
segunda candidata na tolerância (as ambíguas são descartadas e contadas).

**Efeito nos vereditos: nenhum.** PP.H4 do GAL3ST1 no líquor passou de 0,0280 para 0,0276 e no soro
de 0,0238 para 0,0235. Na janela do STX6, a do resultado positivo, as quatro âncoras e as 735
variantes pareadas ficam todas no desvio zero: ali o deslocamento é exato de ponta a ponta, e o
PP.H4 não mudou (0,9795).

## 6. Revisão independente e o que ela mudou (29/12/2026)

Depois do relatório pronto, um revisor sem acesso ao meu raciocínio recebeu só a manchete, o plano,
os scripts e os dados, com a tarefa de refutá-la. A orientação de alelo, a build, o pareamento, as
posteriores e a aritmética do poder aguentaram. O que ele achou, e que entrou aqui:

- dois erros factuais meus no relatório, corrigidos e registrados em `CORRECOES.md`;
- o desvio das âncoras, que virou o item 5 acima;
- a conferência por `coloc.susie` rodava em 307 dos 735 pares, não na janela toda, porque o painel de
  LD versionado cobre 199 kb — o relatório passa a dizer isso;
- o maior \|z\| cis era medido só entre os pares, enquanto a regra de P3 fala da janela inteira; as
  duas medidas passam a entrar no resumo, e o veredito de calibração não muda;
- o limiar \|z\| ≥ 4 do plano é frouxo perto dos 5×10⁻⁸ que o próprio Western 2024 usa para chamar
  pQTL cis, o que faz do controle positivo um sinal abaixo do limiar de descoberta da fonte. Isso
  entrou no relatório e no artigo como a ressalva mais forte contra o resultado positivo;
- o poder era declarado só a \|z\| ≥ 4 e só na variante líder; o resumo passa a trazer também o poder
  a 5×10⁻⁸ e na variante mediana da janela.

## 7. Coordenada exata no lugar da tolerância, e releitura do próprio texto (29/12/2026)

**O que eu tinha visto:** tudo, inclusive a revisão do item 6. Esta releitura foi minha, antes de
pedir uma segunda revisão a outra sessão.

A tolerância de 2 pb do item 5 era um remendo ruim. Comparada com a cadeia oficial GRCh38 → GRCh37 do
Ensembl (`GRCh38_to_GRCh37.chain.gz`, sha256
`6bee5bfdd6defc0fb2bd388ef51819c32bbfae1d3e7a3345aa5ebbdc3dd492b1`), ela perdia pares bons ao
descartar como ambíguas variantes que não eram, e aceitava alguns pares errados:

| Arquivo | pares certos | com a tolerância | perdidos | errados |
|---|---|---|---|---|
| GAL3ST1 no líquor | 1.212 | 1.193 | 21 | 2 |
| GAL3ST1 no soro | 1.379 | 1.361 | 19 | 1 |
| Sintaxina-6 no líquor | 744 | 735 | 9 | 0 |
| STX6 no soro | 906 | 900 | 6 | 0 |
| Proteína priônica no líquor | 1.176 | 1.157 | 20 | 1 |
| PRNP no soro | 1.390 | 1.373 | 17 | 0 |
| GAL3ST1 no plasma, afro-americanos | 1.114 | 1.098 | 23 | 7 |
| GAL3ST1 no soro, Shetland | 1.513 | 1.491 | 23 | 1 |

Na janela do STX6 a primeira versão, de posição exata, já tinha os 744 certos: foi a tolerância que
tirou 9 deles, e o relatório não dizia. Agora `analise.py` recalcula o `pos37` de cada variante pelos
blocos da cadeia (`dados/liftover_b38_b37.tsv`; a cadeia da UCSC dá a mesma posição em todas as
variantes) e o par exige posição exata. **Nenhum veredito muda**: STX6 no líquor segue em 0,9795
(0,9598 e 0,8268 nos outros priores), GAL3ST1 no líquor em 0,0276, no soro de 0,0235 para 0,0234.

A mesma releitura achou erros de texto e uma conclusão que não se sustenta, a do aptâmero do GAL3ST1.
Estão em `CORRECOES.md`. Entraram também três conferências que antes eram número copiado: a região de
±1 Mb do TSS do STX6 (`scripts/recorte_por_indice.py`), as associações do catálogo
(`scripts/consulta_catalogo.py`) e o ABF nas mesmas variantes do `coloc.susie` (`coloc_R.R`).

## 8. Segunda revisão: uma regra que não foi seguida e uma ordem que não é pública (29/12/2026)

**O que eu tinha visto:** tudo. Outra sessão, só com leitura, recebeu o commit `c63d93f` e a tarefa de
refutá-lo. Os números aguentaram; o texto, em vários pontos, não. O que é erro está em `CORRECOES.md`. O
que é desvio do plano está aqui.

- **A regra de exclusão da janela.** A seção 3 do plano diz: "se a conferência falhar, a janela sai da
  análise". A conferência falhou em duas janelas (item 5: rs4823089 no GAL3ST1, rs6076676 no PRNP). Pela
  letra, sairiam as duas, e com o GAL3ST1 sairia a pergunta **primária**. Eu troquei a regra por "corrige a
  coordenada e segue", e o item 5 contou a correção sem dizer que ela contrariava a regra. A troca foi
  feita depois de ver os resultados dos oito arquivos. Defendo a troca, porque o erro era da minha
  reconstrução e a coordenada certa existe na cadeia oficial, mas ela é minha e não do plano. P1, P2 e as
  partes de GAL3ST1 e PRNP de P3, P4 e P6 passam a ser descritas como resultado por **regra emendada**. A
  janela do STX6 passou na conferência como escrita. Nenhum veredito difere entre as três versões do
  pareamento.
- **A ordem plano, depois dados, só está no meu registro.** O download dos oito arquivos começou às
  16:22:34 UTC, o plano foi commitado às 16:24:31 (`63d0590`) e o primeiro recorte de janela foi gravado
  a partir de 16:26:10. O download só escrevia em disco, e o que ele imprimia era nome e tamanho de
  arquivo. Mas o primeiro push da branch foi às 18:31:35, já com os resultados: ninguém de fora consegue
  conferir a ordem por carimbo público. Nos dois planos anteriores do artigo, o push do plano veio antes do
  push dos resultados. Daqui em diante o plano é publicado antes de baixar qualquer arquivo.
- **O plano tem um fato errado.** A seção 2 diz que Pietzner 2021 (Fenland) "não deposita sumário
  completo". O GWAS Catalog não tem, mas o Synapse tem (syn51824537). O plano está congelado e não foi
  mexido; o erro está em `CORRECOES.md`.
- **P4 estava incompleto.** Faltavam no relatório rs2267161 e a líder conjunta do soro de STX6, e a
  conferência do desvio-padrão só estava no JSON. Entraram as linhas que faltavam. Nenhuma sobrevive a
  Holm no GAL3ST1.
- **Acréscimos pós-hoc:** a sensibilidade ao prior de efeito 0,2² e a conta do que a tabela do deCODE
  deixa ver.
